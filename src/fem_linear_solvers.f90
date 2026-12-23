! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_linear_solvers
    !! Physics-independent sparse linear system solvers.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix, msr_matrix, size, &
        validate_csr_storage, validate_msr_lu
    use linalg_lu, only : lu_factor
    use linalg_errors, only : LA_INVALID_INPUT_ERROR, LA_OUT_OF_MEMORY_ERROR, &
        LA_MATRIX_NOT_SQUARE_ERROR, LA_MATRIX_DIMENSION_ERROR
    use linalg_iterative_solvers, only : csr_operator, ilu_preconditioner, &
        gmres_solve, iterative_solver_info
    implicit none
    private
    public :: linear_system_solver
    public :: csr_gmres_solver
    public :: iterative_solver_info

    type, abstract :: linear_system_solver
        !! Interface for solving assembled sparse linear systems.
    contains
        procedure(solve_system), deferred :: solve
    end type

    type, extends(linear_system_solver) :: csr_gmres_solver
        !! Restarted GMRES, optionally with an ILUT preconditioner.
        real(real64) :: relative_tolerance = sqrt(epsilon(0d0))
            !! Relative true-residual tolerance in [0,1).
        real(real64) :: absolute_tolerance = 0d0
            !! Nonnegative absolute true-residual tolerance.
        integer :: restart = 0
            !! Zero selects the linalg default.
        integer :: max_matvecs = 300
            !! Maximum backend-requested matrix products.
        logical :: use_ilut = .false.
            !! Enable right preconditioning; factorization can fail.
        real(real64) :: drop_tolerance = sqrt(epsilon(0d0))
            !! Nonnegative ILUT drop tolerance.
    contains
        procedure :: solve => solve_csr_gmres
    end type

    abstract interface
        subroutine solve_system(this, matrix, rhs, solution, info, error)
            !! Solve a square system, reporting failures without a solution.
            import :: linear_system_solver, csr_matrix, real64
            import :: iterative_solver_info
            class(linear_system_solver), intent(in) :: this
                !! Solver configuration.
            type(csr_matrix), intent(in) :: matrix
                !! Square sparse system matrix.
            real(real64), intent(in), dimension(:) :: rhs
                !! Right-hand-side vector.
            real(real64), allocatable, intent(out), dimension(:) :: solution
                !! Solution on success; unallocated on failure.
            type(iterative_solver_info), intent(out) :: info
                !! Linear solver diagnostics.
            character(:), allocatable, intent(out) :: error
                !! Empty on success, otherwise a diagnostic.
        end subroutine
    end interface
contains
! ------------------------------------------------------------------------------
    subroutine solve_csr_gmres(this, matrix, rhs, solution, info, error)
        !! Solve a nonempty square CSR system; inputs are preserved. Failure
        !! returns an unallocated solution and a nonempty error.
        class(csr_gmres_solver), intent(in) :: this
            !! Solver controls.
        type(csr_matrix), intent(in) :: matrix
            !! Finite square CSR matrix with unique columns per row.
        real(real64), intent(in), dimension(:) :: rhs
            !! Finite right-hand side.
        real(real64), allocatable, intent(out), dimension(:) :: solution
            !! Converged solution, unallocated on failure.
        type(iterative_solver_info), intent(out) :: info
            !! Linalg convergence status and diagnostics.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        type(csr_operator) :: operator
        type(ilu_preconditioner) :: preconditioner
        type(msr_matrix) :: factors
        integer, allocatable, dimension(:) :: upper
        real(real64), allocatable, dimension(:) :: x
        integer :: n, restart, flag, stat
        character(32) :: status_text
        character(512) :: message

        info = iterative_solver_info()
        error = ''
        flag = validate_csr_storage(matrix)
        if (flag /= 0) then
            info%status = flag
            error = 'Invalid CSR matrix'
            return
        end if
        n = size(matrix, 1)
        if (size(matrix, 2) /= n) then
            info%status = LA_MATRIX_NOT_SQUARE_ERROR
            error = 'Linear system matrix must be square'
            return
        end if
        if (size(rhs) /= n) then
            info%status = LA_MATRIX_DIMENSION_ERROR
            error = 'Linear system dimensions do not match'
            return
        end if
        if (.not. all(ieee_is_finite(rhs))) then
            info%status = LA_INVALID_INPUT_ERROR
            error = 'Linear system RHS must be finite'
            return
        end if
        restart = this%restart
        if (restart == 0) restart = max(2, min(n, 30))
        if (.not. ieee_is_finite(this%relative_tolerance) .or. &
            .not. ieee_is_finite(this%absolute_tolerance) .or. &
            .not. ieee_is_finite(this%drop_tolerance)) then
            info%status = LA_INVALID_INPUT_ERROR
            error = 'Solver tolerances must be finite'
            return
        end if
        if (this%relative_tolerance < 0d0 .or. &
            this%relative_tolerance >= 1d0 .or. &
            this%absolute_tolerance < 0d0 .or. &
            (this%relative_tolerance == 0d0 .and. &
            this%absolute_tolerance == 0d0) .or. &
            this%drop_tolerance < 0d0 .or. restart < 1 .or. &
            restart > max(2,n) .or. this%max_matvecs < 1) then
            info%status = LA_INVALID_INPUT_ERROR
            error = 'Invalid solver controls'
            return
        end if
        operator = csr_operator(matrix)
        if (this%use_ilut) then
            allocate(upper(n), stat=stat, errmsg=message)
            if (stat /= 0) then
                info%status = LA_OUT_OF_MEMORY_ERROR
                error = 'Cannot allocate ILUT workspace: ' // trim(message)
                return
            end if
            call lu_factor(matrix, factors, upper, &
                droptol=this%drop_tolerance, flag=flag)
            if (flag == 0) flag = validate_msr_lu(factors, upper)
            if (flag /= 0) then
                info%status = flag
                write(status_text, '(i0)') flag
                error = 'ILUT factorization failed (linalg status ' // &
                    trim(status_text) // ')'
                return
            end if
            preconditioner = ilu_preconditioner(factors, upper)
            call gmres_solve(operator, rhs, x, preconditioner=preconditioner, &
                tol=this%relative_tolerance, atol=this%absolute_tolerance, &
                im=restart, maxits=this%max_matvecs, flag=flag, info=info)
        else
            call gmres_solve(operator, rhs, x, &
                tol=this%relative_tolerance, atol=this%absolute_tolerance, &
                im=restart, maxits=this%max_matvecs, flag=flag, info=info)
        end if
        if (flag /= 0) then
            write(status_text, '(i0)') flag
            error = 'GMRES failed (linalg status ' // trim(status_text) // ')'
            return
        end if
        call move_alloc(x, solution)
    end subroutine
end module
