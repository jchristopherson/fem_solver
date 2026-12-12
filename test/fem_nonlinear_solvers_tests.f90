! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module nonlinear_test_problem
    !! Test problem with independently controlled trial and tangent failures.
    use iso_fortran_env, only : real64
    use linalg_sparse, only : csr_matrix, dense_to_csr
    use fem_kernel, only : nonlinear_problem, nonlinear_ok, nonlinear_retry, &
        nonlinear_error, linear_system_solver, iterative_solver_info
    implicit none
    type, extends(nonlinear_problem) :: quadratic_problem
        !! Two-DOF residual with a quadratic first component.
        real(real64) :: committed = 7d0
            !! Caller-owned material state, unchanged by evaluations.
        real(real64) :: second_residual = 10d0
            !! Constant residual used to test reaction and virtual work.
        logical :: restrict_domain = .false.
            !! Reject trials whose first DOF exceeds three.
        logical :: fail_tangent = .false.
            !! Force a fatal tangent error.
        logical :: fail_residual = .false.
            !! Force a fatal residual error.
        integer :: evaluations = 0
            !! Number of residual evaluations.
    contains
        procedure :: residual => quadratic_residual
        procedure :: tangent => quadratic_tangent
    end type
    type, extends(linear_system_solver) :: wrong_direction_solver
        !! Test double that returns a non-descent direction as if converged.
    contains
        procedure :: solve => solve_wrong_direction
    end type
contains
    subroutine quadratic_residual(this, x, residual, status, error)
        !! Evaluate the test residual without changing committed state.
        class(quadratic_problem), intent(inout) :: this
            !! Test problem and evaluation counter.
        real(real64), intent(in), dimension(:) :: x
            !! Full trial vector.
        real(real64), intent(out), dimension(:) :: residual
            !! Full residual on successful evaluation.
        integer, intent(out) :: status
            !! Success, recoverable domain rejection, or fatal failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        this%evaluations = this%evaluations+1
        error = ''
        status = nonlinear_ok
        residual = 0d0
        if (this%fail_residual) then
            status = nonlinear_error
            error = 'material failure'
        else if (this%restrict_domain .and. x(1) > 3d0) then
            status = nonlinear_retry
            error = 'outside material domain'
        else
            residual(1) = x(1)*x(1)-4d0
            residual(2) = this%second_residual
        end if
    end subroutine

    subroutine quadratic_tangent(this, x, tangent, error)
        !! Evaluate the full Jacobian of the test residual.
        class(quadratic_problem), intent(inout) :: this
            !! Test problem and failure control.
        real(real64), intent(in), dimension(:) :: x
            !! Full trial vector.
        type(csr_matrix), intent(out) :: tangent
            !! Sparse Jacobian on success.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64) :: matrix(2,2)
        error = ''
        if (this%fail_tangent) then
            error = 'material tangent failure'
            return
        end if
        matrix = 0d0
        matrix(1,1) = 2d0*x(1)
        tangent = dense_to_csr(matrix)
    end subroutine

    subroutine solve_wrong_direction(this, matrix, rhs, solution, info, error)
        !! Return a deliberately incorrect correction for slope validation.
        class(wrong_direction_solver), intent(in) :: this
            !! Test solver.
        type(csr_matrix), intent(in) :: matrix
            !! Reduced tangent.
        real(real64), intent(in), dimension(:) :: rhs
            !! Reduced Newton right-hand side.
        real(real64), allocatable, intent(out), dimension(:) :: solution
            !! Deliberately non-descent direction.
        type(iterative_solver_info), intent(out) :: info
            !! Claims convergence to exercise Newton's independent check.
        character(:), allocatable, intent(out) :: error
            !! Empty diagnostic.
        allocate(solution(size(rhs)), source=-1d0)
        info = iterative_solver_info()
        info%converged = .true.
        error = ''
    end subroutine
end module

program fem_nonlinear_solvers_tests
    !! Verify constrained Newton solves and failure propagation.
    use iso_fortran_env, only : real64
    use linalg_sparse, only : csr_matrix, dense_to_csr
    use fem_kernel, only : constraint_manager, csr_gmres_solver, &
        newton_solver, nonlinear_solver_info
    use nonlinear_test_problem, only : quadratic_problem, wrong_direction_solver
    implicit none
    type(constraint_manager) :: constraints, ties, equations, fixed
    type(csr_matrix) :: c
    type(csr_gmres_solver) :: linear
    type(wrong_direction_solver) :: wrong
    type(newton_solver) :: solver
    type(nonlinear_solver_info) :: info
    type(quadratic_problem) :: problem
    real(real64), allocatable, dimension(:) :: residual
    real(real64) :: x(2)
    character(:), allocatable :: error

    call constraints%initialize_relations(2, [2], [5d0], [1,1], &
        [integer ::], [real(real64) ::], error)
    call require(error == '', 'initialize prescribed constraint')
    x = [0.1d0,0d0]
    problem%restrict_domain = .true.
    call solver%solve(problem, linear, constraints, x, info, error, residual)
    call require(error == '', 'solve with recoverable trials: ' // error)
    call require(info%converged .and. abs(x(1)-2d0) < 1d-7 .and. &
        x(2) == 5d0, 'constrained equilibrium')
    call require(info%rejected_trials > 0, 'backtrack invalid trials')
    call require(info%residual_evaluations == problem%evaluations, &
        'count all residual evaluations')
    call require(info%tangent_evaluations == info%iterations, &
        'do not assemble tangents for trial points')
    call require(abs(residual(1)) < 1d-7 .and. residual(2) == 10d0, &
        'return full residual including reaction')
    call require(problem%committed == 7d0, 'leave committed state unchanged')
    call require(info%residual_norm <= info%target_residual, &
        'honor nonlinear residual tolerance')

    x = [2d0,0d0]
    problem%evaluations = 0
    call solver%solve(problem, linear, constraints, x, info, error)
    call require(error == '' .and. info%converged .and. &
        info%iterations == 0 .and. info%tangent_evaluations == 0, &
        'initial equilibrium avoids linearization')
    call require(x(2) == 5d0, 'project initial prescribed value')
    call fixed%initialize_relations(2, [1,2], [1d0,5d0], [1,1,1], &
        [integer ::], [real(real64) ::], error)
    call require(error == '', 'initialize fully constrained system')
    x = [0d0,0d0]
    call solver%solve(problem, linear, fixed, x, info, error, residual)
    call require(error == '' .and. info%converged .and. &
        info%tangent_evaluations == 0 .and. all(x == [1d0,5d0]), &
        'fully constrained system has no free equilibrium equations')
    call require(all(residual == [-3d0,10d0]), &
        'fully constrained solve preserves full reactions')

    problem%fail_tangent = .true.
    x = [1d0,0d0]
    call solver%solve(problem, linear, constraints, x, info, error, residual)
    call require(index(error,'material tangent failure') > 0 .and. &
        .not. info%converged .and. .not. allocated(residual), &
        'propagate tangent failure')
    call require(all(x == [1d0,5d0]), 'retain accepted projected iterate')
    problem%fail_tangent = .false.
    problem%fail_residual = .true.
    call solver%solve(problem, linear, constraints, x, info, error)
    call require(index(error,'material failure') > 0, &
        'propagate residual failure')
    problem%fail_residual = .false.

    x = [1d0,5d0]
    call solver%solve(problem, wrong, constraints, x, info, error)
    call require(index(error,'not a descent direction') > 0 .and. &
        all(x == [1d0,5d0]), 'reject an inexact non-descent direction')

    x = [0.1d0,0d0]
    solver%max_backtracks = 0
    call solver%solve(problem, linear, constraints, x, info, error)
    call require(index(error,'outside material domain') > 0 .and. &
        info%rejected_trials == 1 .and. .not. info%converged, &
        'report exhausted recoverable trials')
    call require(all(x == [0.1d0,5d0]), 'reject trial without changing x')
    solver%max_backtracks = 20
    solver%max_iterations = 1
    call solver%solve(problem, linear, constraints, x, info, error)
    call require(index(error,'iteration limit') > 0 .and. &
        info%iterations == 1 .and. .not. info%converged, &
        'report Newton iteration limit')
    solver%max_iterations = 50
    problem%restrict_domain = .false.
    x = [0.1d0,0d0]
    call solver%solve(problem, linear, constraints, x, info, error)
    call require(error == '' .and. info%rejected_trials > 0 .and. &
        abs(x(1)-2d0) < 1d-7, 'backtrack finite residual increases')
    solver%use_line_search = .false.
    x = [1d0,0d0]
    call solver%solve(problem, linear, constraints, x, info, error)
    call require(error == '' .and. abs(x(1)-2d0) < 1d-7 .and. &
        info%rejected_trials == 0, 'full-step Newton')

    ! Reduced equilibrium includes virtual work from both full components.
    call ties%initialize_relations(2, [2], [2d0], [1,2], [1], [3d0], error)
    call require(error == '', 'initialize multipoint tie')
    problem%second_residual = -1d0
    x = [1d0,0d0]
    call solver%solve(problem, linear, ties, x, info, error)
    call require(error == '' .and. info%converged, &
        'solve multipoint-constrained equilibrium: ' // error)
    call require(abs(x(1)-sqrt(7d0)) < 1d-7 .and. &
        abs(x(2)-(2d0+3d0*sqrt(7d0))) < 1d-7, &
        'multipoint equilibrium includes slave residual')
    c = dense_to_csr(reshape([-3d0,1d0], [1,2]))
    call equations%initialize_equations(c, [2d0], error)
    call require(error == '', 'initialize general constraint equation')
    x = [1d0,5d0]
    call solver%solve(problem, linear, equations, x, info, error)
    call require(error == '' .and. info%converged .and. &
        abs(x(1)-sqrt(7d0)) < 1d-7, 'solve general constrained equilibrium')
    problem%second_residual = 10d0
    x = [1d0,0d0]
    call solver%solve(problem, linear, ties, x, info, error)
    call require(len(error) > 0 .and. .not. info%converged, &
        'detect no real root in reduced equilibrium')
contains
    subroutine require(condition, message)
        !! Report and terminate on a failed test assertion.
        logical, intent(in) :: condition
            !! True when the assertion passes.
        character(*), intent(in) :: message
            !! Description of the failed assertion.
        if (.not. condition) then
            write(*, '(a)') 'FAIL: ' // message
            error stop 1
        end if
    end subroutine
end program
