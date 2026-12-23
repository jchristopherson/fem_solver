! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_iteration_factors
    !! Factors for the matrices of an implicit time integrator.
    !!
    !! An integrator factors many matrices that share one sparsity pattern.
    !! ITERATION_FACTORS keeps everything that depends only on the pattern, so
    !! a new matrix needs only value updates and a numeric factorization. It
    !! is shared by the custom linear solvers of the kernel.
    use iso_fortran_env, only : real64
    use linalg_sparse, only : csr_matrix, size, transpose, operator(+)
    use linalg_errors, only : LA_NO_ERROR, LA_MATRIX_FORMAT_ERROR
    use fem_sparse_factors, only : sparse_factors
    implicit none
    private
    public :: iteration_factors
    public :: same_pattern

    real(real64), parameter :: symmetry_tolerance = 1d-12
        !! Largest mismatch, relative to the diagonal, treated as roundoff.

    type :: iteration_factors
        !! A matrix on a symmetric sparsity pattern, together with its factors.
        !!
        !! Call SET_PATTERN once per pattern, assign MATRIX%VALUES for each new
        !! matrix, then call FACTOR before SOLVE.
        type(csr_matrix) :: matrix
            !! Matrix to factor. Change only its values after SET_PATTERN.
        integer, allocatable, private :: mirror(:)
            !! Position of the transposed partner of each entry.
        type(sparse_factors), private :: cholesky
            !! Factors for symmetric positive definite matrices.
        type(sparse_factors), private :: lu
            !! Factors for all other matrices.
        logical, private :: use_cholesky = .false.
            !! True when CHOLESKY holds the current factors.
    contains
        procedure :: set_pattern
        procedure :: locate
        procedure :: factor
        procedure :: solve
    end type
contains
! ------------------------------------------------------------------------------
    logical function same_pattern(a, b)
        !! Check whether two matrices store entries at the same positions.
        type(csr_matrix), intent(in) :: a
            !! First matrix, which may be uninitialized.
        type(csr_matrix), intent(in) :: b
            !! Second, initialized matrix.

        same_pattern = .false.
        if (.not. allocated(a%row_indices)) return
        if (size(a,2) /= size(b,2)) return
        if (size(a%row_indices) /= size(b%row_indices) .or. &
            size(a%column_indices) /= size(b%column_indices)) return
        same_pattern = all(a%row_indices == b%row_indices)
        if (same_pattern) &
            same_pattern = all(a%column_indices == b%column_indices)
    end function
! ------------------------------------------------------------------------------
    subroutine set_pattern(this, a)
        !! Prepare for matrices whose entries lie on the pattern of A or its
        !! transpose.
        class(iteration_factors), intent(inout) :: this
            !! Factors to prepare.
        type(csr_matrix), intent(in) :: a
            !! Square matrix supplying the pattern; its values are ignored.
        type(csr_matrix) :: mirrored
        integer, allocatable :: position(:)
        integer :: i, p

        ! Unit values cannot cancel, so the sum gives the union of patterns.
        this%matrix = a
        this%matrix%values = 1d0
        mirrored = transpose(this%matrix)
        this%matrix = this%matrix+mirrored

        ! Transposing a matrix of positions tells where each partner is.
        this%matrix%values = [(real(p,real64),p=1,size(this%matrix%values))]
        mirrored = transpose(this%matrix)
        if (allocated(this%mirror)) deallocate(this%mirror)
        allocate(this%mirror(size(this%matrix%values)), &
            position(size(a,1)))
        do i = 1, size(a,1)
            do p = this%matrix%row_indices(i), this%matrix%row_indices(i+1)-1
                position(this%matrix%column_indices(p)) = p
            end do
            do p = mirrored%row_indices(i), mirrored%row_indices(i+1)-1
                this%mirror(position(mirrored%column_indices(p))) = &
                    nint(mirrored%values(p))
            end do
        end do
    end subroutine
! ------------------------------------------------------------------------------
    function locate(this, a) result(positions)
        !! Find where each entry of a matrix belongs in MATRIX%VALUES.
        class(iteration_factors), intent(in) :: this
            !! Factors with a pattern.
        type(csr_matrix), intent(in) :: a
            !! Matrix whose entries all lie on that pattern.
        integer, allocatable :: positions(:)
            !! One position per stored entry of A.
        integer, allocatable :: position(:)
        integer :: i, p

        allocate(positions(size(a%column_indices)),position(size(a,2)))
        do i = 1, size(a,1)
            do p = this%matrix%row_indices(i), this%matrix%row_indices(i+1)-1
                position(this%matrix%column_indices(p)) = p
            end do
            do p = a%row_indices(i), a%row_indices(i+1)-1
                positions(p) = position(a%column_indices(p))
            end do
        end do
    end function
! ------------------------------------------------------------------------------
    subroutine factor(this, flag)
        !! Factor the current matrix values.
        !!
        !! Cholesky is used when the matrix is symmetric positive definite,
        !! and pivoted LU otherwise.
        class(iteration_factors), intent(inout) :: this
            !! Factors to replace.
        integer, intent(out) :: flag
            !! LINALG status; nonzero when the matrix cannot be factored.
        real(real64), allocatable :: symmetric(:), original(:)
        logical :: is_symmetric

        call symmetrize(this%matrix,this%mirror,symmetric,is_symmetric)
        flag = LA_MATRIX_FORMAT_ERROR
        if (is_symmetric) then
            original = this%matrix%values
            this%matrix%values = symmetric
            call this%cholesky%factor(this%matrix,.true.,flag)
            if (flag /= LA_NO_ERROR) this%matrix%values = original
        end if
        this%use_cholesky = flag == LA_NO_ERROR
        if (.not. this%use_cholesky) &
            call this%lu%factor(this%matrix,.false.,flag)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine solve(this, rhs, x, flag)
        !! Solve one system with the current factors.
        class(iteration_factors), intent(in) :: this
            !! Successfully factored matrix.
        real(real64), intent(in) :: rhs(:)
            !! Right-hand side.
        real(real64), intent(out) :: x(:)
            !! Solution; must not overlap RHS.
        integer, intent(out) :: flag
            !! LINALG status.

        if (this%use_cholesky) then
            call this%cholesky%solve(rhs,x,flag)
        else
            call this%lu%solve(rhs,x,flag)
        end if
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
