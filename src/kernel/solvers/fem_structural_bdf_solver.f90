! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_structural_bdf_solver
    !! Linear solver specialized for the structural BDF iteration matrix.
    !!
    !! INTEGRATE_BDF_DYNAMICS advances displacement q and velocity v together,
    !! so each Newton step solves a system with twice as many unknowns as the
    !! model has free coordinates:
    !!
    !!     [ c0*I     -I      ] [dq]   [r1]
    !!     [  K    c0*M + C   ] [dv] = [r2]
    !!
    !! The first row gives dv = c0*dq-r1 exactly. Substituting it leaves one
    !! system in displacement alone:
    !!
    !!     (K + c0*D) dq = r2 + D*r1,    D = c0*M + C
    !!
    !! The condensed matrix has half the unknowns and the sparsity of the
    !! structural matrices. It is normally symmetric positive definite, which
    !! permits a sparse Cholesky factorization.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix, size, &
        create_empty_csr_matrix, transpose, matmul, operator(+)
    use linalg_errors, only : LA_NO_ERROR, LA_MATRIX_FORMAT_ERROR
    use fem_sparse_factors, only : sparse_factors
    use diffeq, only : bdf, sparse_linear_solver, DIFFEQ_SPARSE_SUCCESS, &
        DIFFEQ_SPARSE_NONCONVERGENCE, DIFFEQ_SPARSE_FAILURE
    implicit none
    private
    public :: structural_bdf_solver
    public :: use_structural_bdf_solver

    real(real64), parameter :: symmetry_tolerance = 1d-12
        !! Largest mismatch, relative to the diagonal, treated as roundoff.
    integer, parameter :: max_refinements = 3
        !! Largest number of residual corrections per solve.

    type, extends(sparse_linear_solver) :: structural_bdf_solver
        !! Direct solver that condenses velocity out of each BDF system.
        !!
        !! Cholesky is used when the condensed matrix is symmetric positive
        !! definite, and pivoted LU otherwise. While the sparsity pattern is
        !! unchanged, the symbolic analysis and all entry positions are kept,
        !! so a new matrix needs only value updates and a factorization.
        private
        type(csr_matrix) :: stiffness
            !! Lower-left block K of the prepared matrix.
        type(csr_matrix) :: velocity_block
            !! Lower-right block D = c0*M+C of the prepared matrix.
        type(csr_matrix) :: condensed
            !! Displacement matrix K+c0*D on a symmetric sparsity pattern.
        integer, allocatable :: row_indices(:)
            !! Row pointers of the full pattern used to build the maps.
        integer, allocatable :: column_indices(:)
            !! Column indices of the full pattern used to build the maps.
        integer, allocatable :: block_position(:)
            !! Position of each structural entry in its own block: positive
            !! for STIFFNESS and negative for VELOCITY_BLOCK.
        integer, allocatable :: condensed_position(:)
            !! Position of each structural entry in CONDENSED.
        integer, allocatable :: mirror(:)
            !! Position of the transposed partner of each CONDENSED entry.
        real(real64) :: c0 = 0d0
            !! Leading BDF coefficient, including the step size.
        type(sparse_factors) :: cholesky
            !! Factors for symmetric positive definite matrices.
        type(sparse_factors) :: lu
            !! Factors for all other matrices.
        logical :: use_cholesky = .false.
            !! True when CHOLESKY holds the current factors.
        logical :: ready = .false.
            !! True when factors of the prepared matrix are available.
    contains
        procedure :: prepare => prepare_structural
        procedure :: solve => solve_structural
        procedure, private :: solve_condensed
        procedure, private :: has_pattern
        procedure, private :: map_pattern
        procedure, private :: update_values
    end type
contains
! ------------------------------------------------------------------------------
    subroutine use_structural_bdf_solver(integrator)
        !! Make an integrator use the condensed structural solver.
        !!
        !! Call this before INTEGRATE_BDF_DYNAMICS. It replaces any earlier
        !! linear solver choice; clear_custom_sparse_solver restores DIFFEQ's
        !! built-in selection. Do not use it for other kinds of equations.
        class(bdf), intent(inout) :: integrator
            !! BDF integrator to configure; it owns the installed solver.
        class(sparse_linear_solver), allocatable :: linear

        allocate(structural_bdf_solver :: linear)
        call integrator%set_custom_sparse_solver(linear)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine prepare_structural(this, a, allow_reuse, status, reused)
        !! Condense and factor a new BDF iteration matrix.
        class(structural_bdf_solver), intent(inout) :: this
            !! Solver to update.
        type(csr_matrix), intent(in) :: a
            !! Iteration matrix in the block form described by this module.
        logical, intent(in) :: allow_reuse
            !! Permission to keep old factors, unused because factors are
            !! always refreshed.
        integer, intent(out) :: status
            !! DIFFEQ status; failure means the matrix has another structure.
        logical, intent(out) :: reused
            !! Always false.
        real(real64), allocatable :: symmetric(:), original(:)
        logical :: valid, is_symmetric
        integer :: flag

        reused = .false.
        this%ready = .false.
        status = DIFFEQ_SPARSE_FAILURE
        call read_coefficient(a,this%c0,valid)
        if (.not. valid) return
        if (.not. this%has_pattern(a)) call this%map_pattern(a)
        call this%update_values(a)
        status = DIFFEQ_SPARSE_SUCCESS

        call symmetrize(this%condensed,this%mirror,symmetric,is_symmetric)
        flag = LA_MATRIX_FORMAT_ERROR
        if (is_symmetric) then
            original = this%condensed%values
            this%condensed%values = symmetric
            call this%cholesky%factor(this%condensed,.true.,flag)
            if (flag /= LA_NO_ERROR) this%condensed%values = original
        end if
        this%use_cholesky = flag == LA_NO_ERROR
        ! An unstable or follower-loaded structure can be indefinite or
        ! nonsymmetric, which only the pivoted LU factorization can handle.
        if (.not. this%use_cholesky) &
            call this%lu%factor(this%condensed,.false.,flag)
        if (flag /= LA_NO_ERROR) then
            status = DIFFEQ_SPARSE_NONCONVERGENCE
            return
        end if
        this%ready = .true.
    end subroutine
! ------------------------------------------------------------------------------
    subroutine solve_structural(this, b, x, rtol, status)
        !! Solve the full block system to a verified residual tolerance.
        class(structural_bdf_solver), intent(inout) :: this
            !! Prepared solver.
        real(real64), intent(in) :: b(:)
            !! Right-hand side [r1, r2].
        real(real64), intent(out) :: x(:)
            !! Solution [dq, dv], defined only on success.
        real(real64), intent(in) :: rtol
            !! Largest residual norm relative to the norm of B.
        integer, intent(out) :: status
            !! DIFFEQ status; nonconvergence means the tolerance was not met.
        real(real64), allocatable :: residual(:), correction(:)
        real(real64) :: limit
        integer :: n, i, flag

        status = DIFFEQ_SPARSE_FAILURE
        if (.not. this%ready) return
        n = size(this%stiffness,1)
        if (size(b) /= 2*n .or. size(x) /= 2*n) return
        limit = rtol*norm2(b)
        status = DIFFEQ_SPARSE_NONCONVERGENCE
        call this%solve_condensed(b,x,flag)
        if (flag /= LA_NO_ERROR) return
        allocate(residual(2*n),correction(2*n))
        do i = 0, max_refinements
            ! Measure the original block system, not the condensed one.
            residual(:n) = b(:n)-this%c0*x(:n)+x(n+1:)
            residual(n+1:) = b(n+1:)-matmul(this%stiffness,x(:n))
            residual(n+1:) = residual(n+1:)- &
                matmul(this%velocity_block,x(n+1:))
            if (.not. all(ieee_is_finite(residual))) return
            if (norm2(residual) <= limit) then
                status = DIFFEQ_SPARSE_SUCCESS
                return
            end if
            if (i == max_refinements) return
            call this%solve_condensed(residual,correction,flag)
            if (flag /= LA_NO_ERROR) return
            x = x+correction
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine solve_condensed(this, b, x, flag)
        !! Solve for displacement, then recover velocity from the first row.
        class(structural_bdf_solver), intent(in) :: this
            !! Prepared solver.
        real(real64), intent(in), dimension(:) :: b
            !! Right-hand side [r1, r2].
        real(real64), intent(out), dimension(:) :: x
            !! Approximate solution [dq, dv].
        integer, intent(out) :: flag
            !! LINALG status.
        real(real64), allocatable :: rhs(:), dq(:)
        integer :: n

        n = size(b)/2
        allocate(dq(n))
        rhs = matmul(this%velocity_block,b(:n))
        rhs = rhs+b(n+1:)
        if (this%use_cholesky) then
            call this%cholesky%solve(rhs,dq,flag)
        else
            call this%lu%solve(rhs,dq,flag)
        end if
        if (flag /= LA_NO_ERROR) return
        x(:n) = dq
        x(n+1:) = this%c0*dq-b(:n)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine read_coefficient(a, c0, valid)
        !! Verify the kinematic rows [c0*I, -I] and read their coefficient.
        type(csr_matrix), intent(in) :: a
            !! Complete iteration matrix.
        real(real64), intent(out) :: c0
            !! Common diagonal value of the upper-left block.
        logical, intent(out) :: valid
            !! False when the matrix has any other structure.
        integer :: n, i, p, column
        real(real64) :: diagonal, coupling

        valid = .false.
        c0 = 0d0
        n = size(a,1)/2
        if (n < 1 .or. size(a,1) /= 2*n .or. size(a,2) /= 2*n) return
        do i = 1, n
            diagonal = 0d0
            coupling = 0d0
            do p = a%row_indices(i), a%row_indices(i+1)-1
                column = a%column_indices(p)
                if (column == i) then
                    diagonal = a%values(p)
                else if (column == n+i) then
                    coupling = a%values(p)
                else if (a%values(p) /= 0d0) then
                    return
                end if
            end do
            if (i == 1) c0 = diagonal
            if (diagonal /= c0 .or. coupling /= -1d0) return
        end do
        valid = ieee_is_finite(c0) .and. c0 > 0d0
    end subroutine
! ------------------------------------------------------------------------------
    logical function has_pattern(this, a)
        !! Check whether the stored maps describe the pattern of a matrix.
        class(structural_bdf_solver), intent(in) :: this
            !! Solver with maps from an earlier matrix, if any.
        type(csr_matrix), intent(in) :: a
            !! Complete iteration matrix.

        has_pattern = .false.
        if (.not. allocated(this%row_indices)) return
        if (size(this%row_indices) /= size(a%row_indices) .or. &
            size(this%column_indices) /= size(a%column_indices)) return
        has_pattern = all(this%row_indices == a%row_indices)
        if (has_pattern) &
            has_pattern = all(this%column_indices == a%column_indices)
    end function
! ------------------------------------------------------------------------------
    subroutine map_pattern(this, a)
        !! Build block and condensed patterns with their entry positions.
        class(structural_bdf_solver), intent(inout) :: this
            !! Solver receiving the patterns and maps.
        type(csr_matrix), intent(in) :: a
            !! Complete iteration matrix with verified kinematic rows.
        type(csr_matrix) :: mirrored
        integer, allocatable :: position(:)
        integer :: n, i, p, column, left, right, first, last

        n = size(a,1)/2
        first = a%row_indices(n+1)
        last = a%row_indices(2*n+1)-1
        this%row_indices = a%row_indices
        this%column_indices = a%column_indices
        if (allocated(this%block_position)) deallocate( &
            this%block_position,this%condensed_position)
        allocate(this%block_position(first:last), &
            this%condensed_position(first:last))

        left = count(a%column_indices(first:last) <= n)
        right = last-first+1-left
        this%stiffness = create_empty_csr_matrix(n,n,left)
        this%velocity_block = create_empty_csr_matrix(n,n,right)
        left = 0
        right = 0
        this%stiffness%row_indices(1) = 1
        this%velocity_block%row_indices(1) = 1
        do i = 1, n
            do p = a%row_indices(n+i), a%row_indices(n+i+1)-1
                column = a%column_indices(p)
                if (column <= n) then
                    left = left+1
                    this%stiffness%column_indices(left) = column
                    this%block_position(p) = left
                else
                    right = right+1
                    this%velocity_block%column_indices(right) = column-n
                    this%block_position(p) = -right
                end if
            end do
            this%stiffness%row_indices(i+1) = left+1
            this%velocity_block%row_indices(i+1) = right+1
        end do

        ! Unit values cannot cancel, so these sums give the union of the
        ! block patterns and their transposes.
        this%stiffness%values = 1d0
        this%velocity_block%values = 1d0
        this%condensed = this%stiffness+this%velocity_block
        mirrored = transpose(this%condensed)
        this%condensed = this%condensed+mirrored

        ! Transposing a matrix of positions tells where each partner is.
        this%condensed%values = [(real(p,real64), &
            p=1,size(this%condensed%values))]
        mirrored = transpose(this%condensed)
        if (allocated(this%mirror)) deallocate(this%mirror)
        allocate(this%mirror(size(this%condensed%values)),position(n))
        do i = 1, n
            do p = this%condensed%row_indices(i), &
                this%condensed%row_indices(i+1)-1
                position(this%condensed%column_indices(p)) = p
            end do
            do p = mirrored%row_indices(i), mirrored%row_indices(i+1)-1
                this%mirror(position(mirrored%column_indices(p))) = &
                    nint(mirrored%values(p))
            end do
            do p = a%row_indices(n+i), a%row_indices(n+i+1)-1
                column = a%column_indices(p)
                if (column > n) column = column-n
                this%condensed_position(p) = position(column)
            end do
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine update_values(this, a)
        !! Copy new block values and form K+c0*D on the mapped pattern.
        class(structural_bdf_solver), intent(inout) :: this
            !! Solver whose maps match the pattern of A.
        type(csr_matrix), intent(in) :: a
            !! Complete iteration matrix.
        integer :: p, k

        this%condensed%values = 0d0
        do p = lbound(this%block_position,1), ubound(this%block_position,1)
            k = this%condensed_position(p)
            if (this%block_position(p) > 0) then
                this%stiffness%values(this%block_position(p)) = a%values(p)
                this%condensed%values(k) = this%condensed%values(k)+a%values(p)
            else
                this%velocity_block%values(-this%block_position(p)) = &
                    a%values(p)
                this%condensed%values(k) = this%condensed%values(k)+ &
                    this%c0*a%values(p)
            end if
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine symmetrize(matrix, mirror, symmetric, is_symmetric)
        !! Average mirrored entries when they differ only by roundoff.
        type(csr_matrix), intent(in) :: matrix
            !! Square matrix with a symmetric sparsity pattern.
        integer, intent(in) :: mirror(:)
            !! Position of the transposed partner of each entry.
        real(real64), allocatable, intent(out) :: symmetric(:)
            !! Exactly symmetric values, defined only when IS_SYMMETRIC.
        logical, intent(out) :: is_symmetric
            !! True for a positive diagonal and roundoff-level asymmetry.
        real(real64), allocatable :: scale(:)
        integer :: i, p

        is_symmetric = .false.
        scale = matrix%extract_diagonal()
        if (.not. all(scale > 0d0)) return
        scale = sqrt(scale)
        allocate(symmetric(size(mirror)))
        do i = 1, size(matrix,1)
            do p = matrix%row_indices(i), matrix%row_indices(i+1)-1
                if (abs(matrix%values(p)-matrix%values(mirror(p))) > &
                    symmetry_tolerance*scale(i)* &
                    scale(matrix%column_indices(p))) return
                symmetric(p) = 0.5d0*(matrix%values(p)+ &
                    matrix%values(mirror(p)))
            end do
        end do
        is_symmetric = .true.
    end subroutine
end module
