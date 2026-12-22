! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_direct_solver
    !! Direct solution of assembled sparse linear systems.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix, size, matmul, validate_csr_storage
    use linalg_errors, only : LA_NO_ERROR, LA_MATRIX_NOT_SQUARE_ERROR, &
        LA_MATRIX_DIMENSION_ERROR, LA_INVALID_INPUT_ERROR
    use fem_iteration_factors, only : iteration_factors
    use fem_linear_solvers, only : linear_system_solver, iterative_solver_info
    implicit none
    private
    public :: csr_direct_solver

    integer, parameter :: max_refinements = 3
        !! Largest number of residual corrections per solve.

    type, extends(linear_system_solver) :: csr_direct_solver
        !! Sparse Cholesky or LU solver.
        !!
        !! SOLVE factors its matrix on every call, so one instance can serve
        !! any system. For several right-hand sides with one matrix, call
        !! FACTOR once and then SOLVE_FACTORED for each of them.
        real(real64) :: relative_tolerance = 1d-10
            !! Largest accepted residual norm relative to the RHS norm,
            !! in (0,1).
        type(csr_matrix), private :: matrix
            !! Matrix given to FACTOR, kept for the residual check.
        type(iteration_factors), private :: factors
            !! Factors of MATRIX.
        logical, private :: ready = .false.
            !! True when FACTORS is current.
    contains
        procedure :: solve => solve_direct
        procedure :: factor => factor_direct
        procedure :: solve_factored
    end type
contains
! ------------------------------------------------------------------------------
    subroutine factor_direct(this, matrix, error)
        !! Factor a matrix for later calls to SOLVE_FACTORED.
        class(csr_direct_solver), intent(inout) :: this
            !! Solver that keeps the factors; earlier ones are replaced.
        type(csr_matrix), intent(in) :: matrix
            !! Finite, nonsingular, square CSR matrix.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        integer :: flag

        call factor_matrix(this,matrix,flag,error)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine solve_factored(this, rhs, solution, error)
        !! Solve one system with the matrix given to FACTOR.
        class(csr_direct_solver), intent(in) :: this
            !! Solver holding the factors.
        real(real64), intent(in) :: rhs(:)
            !! Finite right-hand side.
        real(real64), allocatable, intent(out) :: solution(:)
            !! Solution on success, unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        type(iterative_solver_info) :: info

        call solve_with_factors(this,rhs,solution,info,error)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine solve_direct(this, matrix, rhs, solution, info, error)
        !! Factor and solve one system. Factors held by THIS are not used.
        class(csr_direct_solver), intent(in) :: this
            !! Solver configuration.
        type(csr_matrix), intent(in) :: matrix
            !! Finite, nonsingular, square CSR matrix.
        real(real64), intent(in), dimension(:) :: rhs
            !! Finite right-hand side.
        real(real64), allocatable, intent(out), dimension(:) :: solution
            !! Solution on success, unallocated on failure.
        type(iterative_solver_info), intent(out) :: info
            !! Status and achieved residual.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        type(csr_direct_solver) :: work

        info = iterative_solver_info()
        work%relative_tolerance = this%relative_tolerance
        call factor_matrix(work,matrix,info%status,error)
        if (len(error) /= 0) return
        call solve_with_factors(work,rhs,solution,info,error)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine factor_matrix(solver, matrix, flag, error)
        !! Validate and factor a matrix.
        class(csr_direct_solver), intent(inout) :: solver
            !! Solver that receives the factors.
        type(csr_matrix), intent(in) :: matrix
            !! Matrix to factor.
        integer, intent(out) :: flag
            !! LINALG status.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        integer, allocatable :: position(:)
        character(32) :: text
        integer :: p

        error = ''
        solver%ready = .false.
        flag = validate_csr_storage(matrix)
        if (flag /= LA_NO_ERROR) then
            error = 'Invalid CSR matrix'
            return
        end if
        if (size(matrix,1) /= size(matrix,2)) then
            flag = LA_MATRIX_NOT_SQUARE_ERROR
            error = 'Linear system matrix must be square'
            return
        end if
        solver%matrix = matrix
        call solver%factors%set_pattern(matrix)
        position = solver%factors%locate(matrix)
        solver%factors%matrix%values = 0d0
        do p = 1, size(position)
            solver%factors%matrix%values(position(p)) = matrix%values(p)
        end do
        call solver%factors%factor(flag)
        if (flag /= LA_NO_ERROR) then
            write(text,'(i0)') flag
            error = 'Matrix is singular or cannot be factored '// &
                '(linalg status '//trim(text)//')'
            return
        end if
        solver%ready = .true.
    end subroutine
! ------------------------------------------------------------------------------
    subroutine solve_with_factors(solver, rhs, solution, info, error)
        !! Solve one system and correct it until its residual is acceptable.
        class(csr_direct_solver), intent(in) :: solver
            !! Solver holding the factors.
        real(real64), intent(in) :: rhs(:)
            !! Right-hand side.
        real(real64), allocatable, intent(out) :: solution(:)
            !! Solution on success, unallocated on failure.
        type(iterative_solver_info), intent(out) :: info
            !! Status and achieved residual.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        real(real64), allocatable :: x(:), correction(:), residual(:)
        integer :: i

        info = iterative_solver_info()
        error = ''
        info%status = LA_INVALID_INPUT_ERROR
        if (.not. solver%ready) then
            error = 'Factor a matrix before solving with it'
            return
        end if
        if (.not. (solver%relative_tolerance > 0d0 .and. &
            solver%relative_tolerance < 1d0)) then
            error = 'Direct solver tolerance must lie between zero and one'
            return
        end if
        if (size(rhs) /= size(solver%matrix,1)) then
            info%status = LA_MATRIX_DIMENSION_ERROR
            error = 'Linear system dimensions do not match'
            return
        end if
        if (.not. all(ieee_is_finite(rhs))) then
            error = 'Linear system RHS must be finite'
            return
        end if
        allocate(x(size(rhs)),source=0d0)
        allocate(correction(size(rhs)))
        residual = rhs
        info%target_residual = solver%relative_tolerance*norm2(rhs)
        do i = 0, max_refinements
            call solver%factors%solve(residual,correction,info%status)
            if (info%status /= LA_NO_ERROR) then
                error = 'Direct solution failed'
                return
            end if
            x = x+correction
            residual = rhs-matmul(solver%matrix,x)
            if (.not. all(ieee_is_finite(residual))) exit
            info%matvecs = i+1
            info%residual_norm = norm2(residual)
            if (info%residual_norm <= info%target_residual) then
                info%converged = .true.
                call move_alloc(x,solution)
                return
            end if
        end do
        info%status = LA_INVALID_INPUT_ERROR
        error = 'Direct solution does not meet the residual tolerance; '// &
            'the matrix may be singular'
    end subroutine
end module
