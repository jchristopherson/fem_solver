! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_nonlinear_solvers
    !! Constrained Newton solves with trial-only residual evaluations.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix, matmul
    use fem_constraints, only : constraint_manager
    use fem_linear_solvers, only : linear_system_solver, iterative_solver_info
    implicit none
    private
    public :: nonlinear_problem
    public :: newton_solver
    public :: nonlinear_solver_info
    public :: nonlinear_ok
    public :: nonlinear_retry
    public :: nonlinear_error

    integer, parameter :: nonlinear_ok = 0
        !! Residual evaluation succeeded.
    integer, parameter :: nonlinear_retry = 1
        !! Trial is invalid but may become valid with a smaller step.
    integer, parameter :: nonlinear_error = 2
        !! Residual evaluation failed and the solve must stop.

    type, abstract :: nonlinear_problem
        !! Extend to evaluate a full residual and consistent CSR tangent.
        !! Evaluations may update workspace, but must not commit material state.
    contains
        procedure(residual_evaluation), deferred :: residual
        procedure(tangent_evaluation), deferred :: tangent
    end type

    type :: nonlinear_solver_info
        !! Diagnostics for one Newton solve, reset at entry.
        logical :: converged = .false.
            !! True only when the reduced residual meets its target.
        integer :: iterations = 0
            !! Number of accepted Newton updates.
        integer :: residual_evaluations = 0
            !! Number of residual evaluations, including rejected trials.
        integer :: tangent_evaluations = 0
            !! Number of tangent evaluations.
        integer :: rejected_trials = 0
            !! Number of rejected line-search trial points.
        real(real64) :: initial_residual = 0d0
            !! Initial reduced residual norm after projection.
        real(real64) :: residual_norm = 0d0
            !! Reduced residual norm at the last accepted iterate.
        real(real64) :: target_residual = 0d0
            !! Required reduced residual norm for convergence.
        type(iterative_solver_info) :: linear
            !! Diagnostics from the most recent linear solve.
    end type

    type :: newton_solver
        !! Newton iteration with optional residual-merit Armijo backtracking.
        real(real64) :: relative_tolerance = 1d-8
            !! Relative tolerance in [0,1), measured against the initial norm.
        real(real64) :: absolute_tolerance = 1d-12
            !! Nonnegative absolute residual tolerance.
        integer :: max_iterations = 50
            !! Maximum number of accepted Newton updates; must be positive.
        logical :: use_line_search = .true.
            !! True to backtrack; false to use full Newton steps.
        real(real64) :: backtrack_factor = 0.5d0
            !! Step multiplier in (0,1) after each rejected trial.
        real(real64) :: armijo_factor = 1d-4
            !! Armijo sufficient-decrease factor in (0,0.5).
        integer :: max_backtracks = 20
            !! Maximum reductions after the initial full-step trial.
    contains
        procedure :: solve => solve_newton
    end type

    abstract interface
        subroutine residual_evaluation(this, x, residual, status, error)
            !! Evaluate the full residual at X without committing trial state.
            import :: nonlinear_problem, real64
            class(nonlinear_problem), intent(inout) :: this
                !! Problem context and trial-only workspace.
            real(real64), intent(in), dimension(:) :: x
                !! Finite full vector satisfying the constraints.
            real(real64), intent(out), dimension(:) :: residual
                !! Finite full residual on NONLINEAR_OK.
            integer, intent(out) :: status
                !! NONLINEAR_OK, NONLINEAR_RETRY, or NONLINEAR_ERROR.
            character(:), allocatable, intent(out) :: error
                !! Allocated empty string on success; diagnostic on failure.
        end subroutine
        subroutine tangent_evaluation(this, x, tangent, error)
            !! Evaluate the consistent full tangent without committing state.
            import :: nonlinear_problem, real64, csr_matrix
            class(nonlinear_problem), intent(inout) :: this
                !! Problem context and trial-only workspace.
            real(real64), intent(in), dimension(:) :: x
                !! Finite full vector satisfying the constraints.
            type(csr_matrix), intent(out) :: tangent
                !! Finite square CSR Jacobian of the full residual.
            character(:), allocatable, intent(out) :: error
                !! Allocated empty string on success, otherwise a diagnostic.
        end subroutine
    end interface
contains
! ------------------------------------------------------------------------------
    subroutine solve_newton(this, problem, linear_solver, constraints, x, &
        info, error, residual)
        !! Solve the projected equilibrium equations. X is projected before the
        !! first evaluation and retains the last accepted iterate on failure.
        !! RESIDUAL, when present, is allocated only on success.
        class(newton_solver), intent(in) :: this
            !! Newton and line-search controls.
        class(nonlinear_problem), intent(inout) :: problem
            !! Problem evaluator; committed material state remains caller-owned.
        class(linear_system_solver), intent(in) :: linear_solver
            !! Solver for each reduced Newton correction.
        type(constraint_manager), intent(in) :: constraints
            !! Initialized, fixed affine constraints for this solve.
        real(real64), intent(inout), dimension(:) :: x
            !! Initial full estimate; last accepted feasible iterate on return.
        type(nonlinear_solver_info), intent(out) :: info
            !! Iteration counts and convergence diagnostics.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        real(real64), allocatable, optional, intent(out), &
            dimension(:) :: residual
            !! Final full residual including reactions; unallocated on failure.
        type(csr_matrix) :: tangent, reduced_tangent
        real(real64), allocatable, dimension(:) :: q, full, reduced, direction
        real(real64), allocatable, dimension(:) :: trial_q, trial_x, trial_full
        real(real64), allocatable, dimension(:) :: trial_reduced, jdir
        real(real64) :: norm, trial_norm, slope, alpha, bound
        integer :: n, nf, status, attempt
        logical :: accepted
        character(:), allocatable :: callback_error, last_retry

        info = nonlinear_solver_info()
        error = ''
        n = constraints%size()
        nf = constraints%free_size()
        if (n < 1 .or. size(x) /= n .or. &
            .not. all(ieee_is_finite(x))) then
            error = 'Initial vector and constraint dimensions must be valid'
            return
        end if
        if (.not. ieee_is_finite(this%relative_tolerance) .or. &
            .not. ieee_is_finite(this%absolute_tolerance) .or. &
            .not. ieee_is_finite(this%backtrack_factor) .or. &
            .not. ieee_is_finite(this%armijo_factor)) then
            error = 'Newton controls must be finite'
            return
        end if
        if (this%relative_tolerance < 0d0 .or. &
            this%relative_tolerance >= 1d0 .or. &
            this%absolute_tolerance < 0d0 .or. &
            (this%relative_tolerance == 0d0 .and. &
            this%absolute_tolerance == 0d0) .or. &
            this%max_iterations < 1 .or. this%max_backtracks < 0 .or. &
            this%backtrack_factor <= 0d0 .or. &
            this%backtrack_factor >= 1d0 .or. &
            this%armijo_factor <= 0d0 .or. this%armijo_factor >= 0.5d0) then
            error = 'Invalid Newton controls'
            return
        end if
        call constraints%coordinates(x, q, error)
        if (len(error) /= 0) return
        call constraints%expand(q, trial_x, error)
        if (len(error) /= 0) return
        x = trial_x
        allocate(full(n), trial_full(n))
        call problem%residual(x, full, status, callback_error)
        info%residual_evaluations = 1
        call check_evaluation(status, callback_error, error)
        if (len(error) /= 0) return
        if (.not. all(ieee_is_finite(full))) then
            error = 'Initial residual is nonfinite'
            return
        end if
        call constraints%reduce_vector(full, reduced, error)
        if (len(error) /= 0) return
        norm = norm2(reduced)
        if (.not. ieee_is_finite(norm)) then
            error = 'Initial reduced residual norm is nonfinite'
            return
        end if
        info%initial_residual = norm
        info%residual_norm = norm
        info%target_residual = max(this%absolute_tolerance, &
            this%relative_tolerance*norm)
        if (norm <= info%target_residual) then
            info%converged = .true.
            if (present(residual)) residual = full
            return
        end if
        do while (info%iterations < this%max_iterations)
            call problem%tangent(x, tangent, callback_error)
            info%tangent_evaluations = info%tangent_evaluations+1
            if (.not. allocated(callback_error)) then
                error = 'Tangent callback did not return an error string'
                return
            end if
            if (len(callback_error) /= 0) then
                error = 'Tangent evaluation failed: ' // callback_error
                return
            end if
            call constraints%reduce_matrix(tangent, reduced_tangent, error)
            if (len(error) /= 0) return
            call linear_solver%solve(reduced_tangent, -reduced, direction, &
                info%linear, callback_error)
            if (.not. allocated(callback_error)) then
                error = 'Linear solver did not return an error string'
                return
            end if
            if (len(callback_error) /= 0) then
                error = 'Newton linear solve failed: ' // callback_error
                return
            end if
            if (.not. allocated(direction)) then
                error = 'Linear solver did not return a direction'
                return
            end if
            if (size(direction) /= nf .or. &
                .not. all(ieee_is_finite(direction)) .or. &
                .not. info%linear%converged) then
                error = 'Linear solver returned an invalid direction'
                return
            end if
            slope = -1d0
            if (this%use_line_search) then
                ! GMRES directions are inexact: use the actual merit slope.
                jdir = matmul(reduced_tangent, direction)
                if (.not. all(ieee_is_finite(jdir))) then
                    error = 'Newton directional derivative is nonfinite'
                    return
                end if
                if (norm < 1d0) then
                    if (any(abs(jdir) > huge(norm)*norm)) then
                        error = 'Scaled directional derivative overflows'
                        return
                    end if
                end if
                jdir = jdir/norm
                if (.not. all(ieee_is_finite(jdir))) then
                    error = 'Scaled directional derivative is nonfinite'
                    return
                end if
                slope = dot_product(reduced/norm, jdir)
                if (.not. ieee_is_finite(slope)) then
                    error = 'Newton merit slope is nonfinite'
                    return
                end if
                if (slope >= 0d0) then
                    error = 'Newton direction is not a descent direction'
                    return
                end if
            end if
            alpha = 1d0
            accepted = .false.
            last_retry = ''
            do attempt = 0, this%max_backtracks
                call take_step(q, direction, alpha, trial_q, error)
                if (len(error) /= 0) return
                if (all(trial_q == q)) then
                    error = 'Newton step stagnated before convergence'
                    return
                end if
                call constraints%expand(trial_q, trial_x, error)
                if (len(error) /= 0) return
                call problem%residual(trial_x, trial_full, status, &
                    callback_error)
                info%residual_evaluations = info%residual_evaluations+1
                if (status == nonlinear_retry .and. this%use_line_search) then
                    if (.not. allocated(callback_error)) then
                        error = 'Residual callback did not return an ' // &
                            'error string'
                        return
                    end if
                    last_retry = callback_error
                else
                    call check_evaluation(status, callback_error, error)
                    if (len(error) /= 0) return
                    if (.not. all(ieee_is_finite(trial_full))) then
                        error = 'Trial residual is nonfinite'
                        return
                    end if
                    call constraints%reduce_vector(trial_full, trial_reduced, &
                        error)
                    if (len(error) /= 0) return
                    trial_norm = norm2(trial_reduced)
                    if (.not. ieee_is_finite(trial_norm)) then
                        error = 'Trial reduced residual norm is nonfinite'
                        return
                    end if
                    if (.not. this%use_line_search) then
                        accepted = .true.
                    else if (trial_norm <= norm) then
                        ! Normalize the Armijo test to avoid squaring norms.
                        bound = 1d0 + 2d0*this%armijo_factor*alpha*slope
                        if (bound >= 0d0) then
                            accepted = (trial_norm/norm)**2 <= bound
                        end if
                    end if
                    if (accepted) exit
                end if
                info%rejected_trials = info%rejected_trials+1
                if (.not. this%use_line_search) exit
                alpha = alpha*this%backtrack_factor
            end do
            if (.not. accepted) then
                error = 'Newton line search failed'
                if (len(last_retry) /= 0) error = error // ': ' // last_retry
                return
            end if
            q = trial_q
            x = trial_x
            full = trial_full
            reduced = trial_reduced
            norm = trial_norm
            info%iterations = info%iterations+1
            info%residual_norm = norm
            if (norm <= info%target_residual) then
                info%converged = .true.
                if (present(residual)) residual = full
                return
            end if
        end do
        error = 'Newton iteration limit reached'
    end subroutine
! ------------------------------------------------------------------------------
    subroutine check_evaluation(status, callback_error, error)
        !! Validate the residual callback's status and error-string contract.
        integer, intent(in) :: status
            !! Status returned by the residual callback.
        character(:), allocatable, intent(in) :: callback_error
            !! Callback diagnostic, required to be allocated.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        error = ''
        if (.not. allocated(callback_error)) then
            error = 'Residual callback did not return an error string'
        else if (status /= nonlinear_ok) then
            error = 'Residual evaluation failed'
            if (len(callback_error) /= 0) then
                error = error // ': ' // callback_error
            end if
        else if (len(callback_error) /= 0) then
            error = 'Residual callback returned success with an error: ' // &
                callback_error
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine take_step(q, direction, alpha, trial, error)
        !! Form a finite trial vector, rejecting arithmetic overflow.
        real(real64), intent(in), dimension(:) :: q
            !! Current independent coordinates.
        real(real64), intent(in), dimension(:) :: direction
            !! Finite Newton correction in independent coordinates.
        real(real64), intent(in) :: alpha
            !! Trial step length in [0,1].
        real(real64), allocatable, intent(out), dimension(:) :: trial
            !! Trial coordinates; unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        real(real64), allocatable, dimension(:) :: result
        real(real64) :: step
        integer :: i
        error = ''
        allocate(result(size(q)))
        do i = 1, size(q)
            step = alpha*direction(i)
            if (step > 0d0) then
                if (q(i) > huge(step)-step) then
                    error = 'Newton trial step overflows'
                    return
                end if
            else if (step < 0d0) then
                if (q(i) < -huge(step)-step) then
                    error = 'Newton trial step overflows'
                    return
                end if
            end if
            result(i) = q(i)+step
        end do
        call move_alloc(result, trial)
    end subroutine
end module
