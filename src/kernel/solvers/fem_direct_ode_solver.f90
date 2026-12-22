! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_direct_ode_solver
    !! Sparse direct linear solver for implicit first-order equations.
    !!
    !! For M*dq/dt = f(t,q), each implicit step solves systems with the matrix
    !! c0*M - df/dq. In diffusion and heat transfer, df/dq is the negative of
    !! the conductivity matrix, so this is normally symmetric positive
    !! definite and permits a sparse Cholesky factorization. The solver makes
    !! no other assumption about the physics.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix, size, matmul
    use linalg_errors, only : LA_NO_ERROR
    use fem_iteration_factors, only : iteration_factors, same_pattern
    use diffeq, only : bdf, rosenbrock, sparse_linear_solver, &
        DIFFEQ_SPARSE_SUCCESS, DIFFEQ_SPARSE_NONCONVERGENCE, &
        DIFFEQ_SPARSE_FAILURE
    implicit none
    private
    public :: direct_ode_solver
    public :: use_direct_ode_solver

    interface use_direct_ode_solver
        !! Make an integrator solve its linear systems by factorization.
        !!
        !! Call this before the time integration. It replaces any earlier
        !! linear solver choice; clear_custom_sparse_solver restores DIFFEQ's
        !! built-in selection.
        module procedure :: use_direct_bdf
        module procedure :: use_direct_rosenbrock
    end interface

    integer, parameter :: max_refinements = 3
        !! Largest number of residual corrections per solve.

    type, extends(sparse_linear_solver) :: direct_ode_solver
        !! Direct solver for the iteration matrix of an implicit integrator.
        !!
        !! Cholesky is used when the matrix is symmetric positive definite,
        !! and pivoted LU otherwise. The symbolic analysis is kept while the
        !! sparsity pattern is unchanged.
        private
        type(csr_matrix) :: matrix
            !! Copy of the prepared matrix, used to check each solution.
        type(iteration_factors) :: factors
            !! Factors of the prepared matrix.
        integer, allocatable :: position(:)
            !! Position of each MATRIX entry in the factored matrix.
        logical :: ready = .false.
            !! True when factors of the prepared matrix are available.
    contains
        procedure :: prepare => prepare_direct
        procedure :: solve => solve_direct
    end type
contains
! ------------------------------------------------------------------------------
    subroutine use_direct_bdf(integrator)
        !! Install the direct solver in a BDF integrator.
        class(bdf), intent(inout) :: integrator
            !! BDF integrator to configure; it owns the installed solver.
        class(sparse_linear_solver), allocatable :: linear

        allocate(direct_ode_solver :: linear)
        call integrator%set_custom_sparse_solver(linear)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine use_direct_rosenbrock(integrator)
        !! Install the direct solver in a Rosenbrock integrator.
        class(rosenbrock), intent(inout) :: integrator
            !! Integrator to configure; it owns the installed solver.
        class(sparse_linear_solver), allocatable :: linear

        allocate(direct_ode_solver :: linear)
        call integrator%set_custom_sparse_solver(linear)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine prepare_direct(this, a, allow_reuse, status, reused)
        !! Factor a new iteration matrix.
        class(direct_ode_solver), intent(inout) :: this
            !! Solver to update.
        type(csr_matrix), intent(in) :: a
            !! Square iteration matrix.
        logical, intent(in) :: allow_reuse
            !! Permission to keep old factors, unused because factors are
            !! always refreshed.
        integer, intent(out) :: status
            !! DIFFEQ status; nonconvergence means the matrix is singular.
        logical, intent(out) :: reused
            !! Always false.
        integer :: p, flag

        reused = .false.
        this%ready = .false.
        status = DIFFEQ_SPARSE_FAILURE
        if (size(a,1) < 1 .or. size(a,1) /= size(a,2)) return
        if (same_pattern(this%matrix,a)) then
            this%matrix%values = a%values
        else
            this%matrix = a
            call this%factors%set_pattern(a)
            this%position = this%factors%locate(a)
        end if
        this%factors%matrix%values = 0d0
        do p = 1, size(this%position)
            this%factors%matrix%values(this%position(p)) = a%values(p)
        end do
        call this%factors%factor(flag)
        this%ready = flag == LA_NO_ERROR
        status = merge(DIFFEQ_SPARSE_SUCCESS,DIFFEQ_SPARSE_NONCONVERGENCE, &
            this%ready)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine solve_direct(this, b, x, rtol, status)
        !! Solve one system to a verified residual tolerance.
        class(direct_ode_solver), intent(inout) :: this
            !! Prepared solver.
        real(real64), intent(in) :: b(:)
            !! Right-hand side.
        real(real64), intent(out) :: x(:)
            !! Solution, defined only on success.
        real(real64), intent(in) :: rtol
            !! Largest residual norm relative to the norm of B.
        integer, intent(out) :: status
            !! DIFFEQ status; nonconvergence means the tolerance was not met.
        real(real64), allocatable :: residual(:), correction(:)
        real(real64) :: limit
        integer :: i, flag

        status = DIFFEQ_SPARSE_FAILURE
        if (.not. this%ready) return
        if (size(b) /= size(this%matrix,1) .or. size(x) /= size(b)) return
        limit = rtol*norm2(b)
        status = DIFFEQ_SPARSE_NONCONVERGENCE
        call this%factors%solve(b,x,flag)
        if (flag /= LA_NO_ERROR) return
        allocate(correction(size(b)))
        do i = 0, max_refinements
            residual = b-matmul(this%matrix,x)
            if (.not. all(ieee_is_finite(residual))) return
            if (norm2(residual) <= limit) then
                status = DIFFEQ_SPARSE_SUCCESS
                return
            end if
            if (i == max_refinements) return
            call this%factors%solve(residual,correction,flag)
            if (flag /= LA_NO_ERROR) return
            x = x+correction
        end do
    end subroutine
end module
