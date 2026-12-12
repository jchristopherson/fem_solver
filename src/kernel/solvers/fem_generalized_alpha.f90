! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_generalized_alpha
    !! Generalized-alpha stepping for second-order mechanical systems.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix, matmul, size, operator(+), &
        operator(*), validate_csr_storage
    use fem_constraints, only : constraint_manager
    use fem_linear_solvers, only : linear_system_solver
    use fem_nonlinear_solvers, only : nonlinear_problem, newton_solver, &
        nonlinear_solver_info, nonlinear_retry
    implicit none
    private
    public :: dynamic_problem, generalized_alpha_step
    public :: adaptive_generalized_alpha_step
    public :: generalized_alpha_options, generalized_alpha_info
    public :: integrate_generalized_alpha

    type, abstract :: dynamic_problem
        !! Displacement-dependent force excluding inertia and damping.
        !! Evaluations must not commit material state.
    contains
        procedure(dynamic_residual), deferred :: residual
        procedure(dynamic_tangent), deferred :: tangent
    end type

    type :: generalized_alpha_options
        !! Controls fixed-step or adaptive generalized-alpha integration.
        logical :: adaptive = .true.
            !! False selects fixed steps; true uses step doubling.
        real(real64) :: step = 0.01d0
            !! Fixed step size or initial adaptive step size.
        real(real64) :: min_step = 1d-10, max_step = 1d0
            !! Adaptive step-size bounds.
        real(real64) :: rho_infinity = 1d0
            !! Target high-frequency spectral radius, from zero to one.
        real(real64) :: relative_tolerance = 1d-5
            !! Adaptive relative tolerance.
        real(real64) :: displacement_tolerance = 1d-8
            !! Adaptive absolute displacement tolerance.
        real(real64) :: velocity_tolerance = 1d-8
            !! Adaptive absolute velocity tolerance.
        integer :: max_attempts = 20, max_steps = 100000
            !! Maximum attempts per step and accepted steps per integration.
    end type

    type :: generalized_alpha_info
        !! Diagnostics for an integration.
        integer :: accepted_steps = 0, rejected_steps = 0
            !! Accepted steps and rejected adaptive comparisons.
        real(real64) :: last_time = 0d0, last_step = 0d0
            !! Last accepted time and effective step size.
        type(nonlinear_solver_info) :: newton
            !! Most recent Newton solve diagnostics.
    end type

    type, extends(nonlinear_problem) :: step_problem
        !! Effective nonlinear equilibrium for one generalized-alpha step.
        class(dynamic_problem), pointer :: model => null()
            !! Borrowed dynamic force model.
        type(csr_matrix), pointer :: mass => null(), damping => null()
            !! Borrowed mass and optional damping matrices.
        real(real64), allocatable :: u(:), v(:), a(:)
            !! Displacement, velocity, and acceleration at the step start.
        real(real64) :: time, h, alpha_m, alpha_f, beta, gamma
            !! Start time, step size, and generalized-alpha parameters.
        logical :: trial_retry = .false.
            !! Most recent force evaluation reported a recoverable trial.
    contains
        procedure :: residual => step_residual
        procedure :: tangent => step_tangent
    end type

    abstract interface
        subroutine dynamic_residual(this, time, x, residual, status, error)
            !! Evaluate internal minus external force at a trial state.
            import :: dynamic_problem, real64
            class(dynamic_problem), intent(inout) :: this
                !! Problem data and uncommitted workspace.
            real(real64), intent(in) :: time
                !! Evaluation time.
            real(real64), intent(in), dimension(:) :: x
                !! Trial displacement vector.
            real(real64), intent(out), dimension(:) :: residual
                !! Full force residual on success.
            integer, intent(out) :: status
                !! Kernel nonlinear status.
            character(:), allocatable, intent(out) :: error
                !! Empty on success, otherwise a diagnostic.
        end subroutine
        subroutine dynamic_tangent(this, time, x, tangent, error)
            !! Evaluate the displacement derivative of the force residual.
            import :: dynamic_problem, real64, csr_matrix
            class(dynamic_problem), intent(inout) :: this
                !! Problem data and uncommitted workspace.
            real(real64), intent(in) :: time
                !! Evaluation time.
            real(real64), intent(in), dimension(:) :: x
                !! Trial displacement vector.
            type(csr_matrix), intent(out) :: tangent
                !! Full sparse force tangent on success.
            character(:), allocatable, intent(out) :: error
                !! Empty on success, otherwise a diagnostic.
        end subroutine
    end interface
contains
! ------------------------------------------------------------------------------
    subroutine integrate_generalized_alpha(problem, mass, constraints, linear, &
        newton, options, times, initial_u, initial_v, initial_a, output_times, &
        displacements, velocities, accelerations, info, error, damping)
        !! Integrate at accepted points or a caller-specified time grid.
        class(dynamic_problem), target, intent(inout) :: problem
            !! Trial-only force and tangent evaluator.
        type(csr_matrix), target, intent(in) :: mass
            !! Constant reference mass matrix.
        type(constraint_manager), intent(in) :: constraints
            !! Fixed affine displacement constraints.
        class(linear_system_solver), intent(in) :: linear
            !! Linear solver for Newton corrections.
        type(newton_solver), intent(in) :: newton
            !! Newton controls.
        type(generalized_alpha_options), intent(in) :: options
            !! Fixed or adaptive integration controls.
        real(real64), intent(in), dimension(:) :: times
            !! Increasing time grid; two entries return all accepted steps.
        real(real64), intent(in), dimension(:) :: initial_u
            !! Constraint-consistent initial displacement.
        real(real64), intent(in), dimension(:) :: initial_v
            !! Constraint-consistent initial velocity.
        real(real64), intent(in), dimension(:) :: initial_a
            !! Equilibrium-consistent initial acceleration.
        real(real64), allocatable, intent(out), dimension(:) :: output_times
            !! Output times, unallocated on failure.
        real(real64), allocatable, intent(out), dimension(:,:) :: displacements
            !! Full nodal displacements, one column per time.
        real(real64), allocatable, intent(out), dimension(:,:) :: velocities
            !! Full nodal velocities, one column per time.
        real(real64), allocatable, intent(out), dimension(:,:) :: accelerations
            !! Full nodal accelerations, one column per time.
        type(generalized_alpha_info), intent(out) :: info
            !! Integration diagnostics including the last accepted time.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(csr_matrix), optional, target, intent(in) :: damping
            !! Optional constant viscous damping matrix.
        real(real64), allocatable :: u(:), v(:), a(:), un(:), vn(:), an(:)
        real(real64), allocatable :: stored_t(:), stored_u(:,:), stored_v(:,:)
        real(real64), allocatable :: stored_a(:,:)
        real(real64) :: time, h, remaining, taken, suggested, estimate, tol
        integer :: target, count, attempts
        logical :: every_step

        info = generalized_alpha_info()
        error = ''
        if (size(times) < 2) then
            error = 'At least two generalized-alpha times are required'
            return
        end if
        if (.not. all(ieee_is_finite(times))) then
            error = 'Generalized-alpha times must be finite'
            return
        end if
        if (any(times(2:) <= times(:size(times)-1))) then
            error = 'Generalized-alpha times must be strictly increasing'
            return
        end if
        if (.not. ieee_is_finite(options%step) .or. options%step <= 0d0 .or. &
            options%max_steps < 1) then
            error = 'Invalid generalized-alpha integration controls'
            return
        end if
        if (constraints%size() < 1 .or. &
            size(initial_u) /= constraints%size() .or. &
            size(initial_v) /= size(initial_u) .or. &
            size(initial_a) /= size(initial_u)) then
            error = 'Invalid generalized-alpha initial state dimensions'
            return
        end if
        time = times(1)
        info%last_time = time
        u = initial_u
        v = initial_v
        a = initial_a
        h = options%step
        every_step = size(times) == 2
        allocate(stored_t(16),stored_u(size(u),16),stored_v(size(u),16), &
            stored_a(size(u),16))
        count = 0
        call append_state(time,u,v,a,stored_t,stored_u,stored_v,stored_a,count)
        target = 2
        do while (target <= size(times))
            if (info%accepted_steps >= options%max_steps) then
                error = 'Generalized-alpha integration step limit reached'
                return
            end if
            remaining = times(target)-time
            tol = min(4d0*spacing(max(abs(time),abs(times(target)))), &
                options%step*1d-8)
            if (.not. ieee_is_finite(remaining) .or. remaining <= 0d0) then
                error = 'Generalized-alpha time interval is not representable'
                return
            end if
            if (options%adaptive) then
                h = min(h,remaining)
                call adaptive_generalized_alpha_step(problem,mass, &
                    constraints,linear,newton,time,h,options%min_step, &
                    options%max_step,options%rho_infinity, &
                    options%relative_tolerance,options%displacement_tolerance, &
                    options%velocity_tolerance,options%max_attempts,u,v,a, &
                    un,vn,an,taken,suggested,estimate,attempts,info%newton, &
                    error,damping)
                info%rejected_steps = info%rejected_steps+max(0,attempts-1)
                if (len(error) /= 0) return
                h = suggested
            else
                if (remaining < options%step) then
                    if (options%step-remaining > tol) then
                        error = 'Fixed-step output times must align with step'
                        return
                    end if
                end if
                taken = min(options%step,remaining)
                if (abs(remaining-options%step) <= tol) taken = remaining
                call generalized_alpha_step(problem,mass,constraints,linear, &
                    newton,time,taken,options%rho_infinity,u,v,a,un,vn,an, &
                    info%newton,error,damping)
                if (len(error) /= 0) return
            end if
            time = time+taken
            call move_alloc(un,u)
            call move_alloc(vn,v)
            call move_alloc(an,a)
            info%accepted_steps = info%accepted_steps+1
            info%last_step = taken
            info%last_time = time
            if (taken >= remaining .or. time >= times(target)) then
                time = times(target)
                info%last_time = time
                call append_state(time,u,v,a,stored_t,stored_u,stored_v, &
                    stored_a,count)
                target = target+1
            else if (every_step) then
                call append_state(time,u,v,a,stored_t,stored_u,stored_v, &
                    stored_a,count)
            end if
        end do
        output_times = stored_t(:count)
        displacements = stored_u(:,:count)
        velocities = stored_v(:,:count)
        accelerations = stored_a(:,:count)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine append_state(time, u, v, a, stored_t, stored_u, stored_v, &
        stored_a, count)
        !! Append an accepted state to geometrically growing output arrays.
        real(real64), intent(in) :: time
            !! Evaluation time.
        real(real64), intent(in), dimension(:) :: u
            !! Full displacement.
        real(real64), intent(in), dimension(:) :: v
            !! Constraint-consistent velocity.
        real(real64), intent(in), dimension(:) :: a
            !! Constraint-consistent acceleration.
        real(real64), allocatable, intent(inout), dimension(:) :: stored_t
            !! Buffered times.
        real(real64), allocatable, intent(inout), dimension(:,:) :: stored_u
            !! Buffered accepted displacements.
        real(real64), allocatable, intent(inout), dimension(:,:) :: stored_v
            !! Buffered accepted velocities.
        real(real64), allocatable, intent(inout), dimension(:,:) :: stored_a
            !! Buffered accelerations.
        integer, intent(inout) :: count
            !! Number of stored states.
        real(real64), allocatable :: t(:), x(:,:), y(:,:), z(:,:)
        integer :: capacity

        if (count == size(stored_t)) then
            capacity = 2*size(stored_t)
            allocate(t(capacity),x(size(u),capacity),y(size(u),capacity), &
                z(size(u),capacity))
            t(:count) = stored_t(:count)
            x(:,:count) = stored_u(:,:count)
            y(:,:count) = stored_v(:,:count)
            z(:,:count) = stored_a(:,:count)
            call move_alloc(t,stored_t)
            call move_alloc(x,stored_u)
            call move_alloc(y,stored_v)
            call move_alloc(z,stored_a)
        end if
        count = count+1
        stored_t(count) = time
        stored_u(:,count) = u
        stored_v(:,count) = v
        stored_a(:,count) = a
    end subroutine
! ------------------------------------------------------------------------------
    subroutine generalized_alpha_step(problem, mass, constraints, linear, &
        newton, time, step, rho_infinity, u, v, a, next_u, next_v, next_a, &
        info, error, damping, retry)
        !! Take one implicit generalized-alpha step with fixed constraints.
        class(dynamic_problem), target, intent(inout) :: problem
            !! Trial-only force and tangent evaluator.
        type(csr_matrix), target, intent(in) :: mass
            !! Constant reference mass matrix.
        type(constraint_manager), intent(in) :: constraints
            !! Fixed affine displacement constraints.
        class(linear_system_solver), intent(in) :: linear
            !! Solver for constrained Newton corrections.
        type(newton_solver), intent(in) :: newton
            !! Newton and line-search controls.
        real(real64), intent(in) :: time
            !! Evaluation time.
        real(real64), intent(in) :: step
            !! Positive time step.
        real(real64), intent(in) :: rho_infinity
            !! High-frequency spectral radius in [0,1].
        real(real64), intent(in), dimension(:) :: u
            !! Full displacement.
        real(real64), intent(in), dimension(:) :: v
            !! Constraint-consistent velocity.
        real(real64), intent(in), dimension(:) :: a
            !! Constraint-consistent acceleration.
        real(real64), allocatable, intent(out), dimension(:) :: next_u
            !! End displacement, unallocated on failure.
        real(real64), allocatable, intent(out), dimension(:) :: next_v
            !! End velocity, unallocated on failure.
        real(real64), allocatable, intent(out), dimension(:) :: next_a
            !! End acceleration, unallocated on failure.
        type(nonlinear_solver_info), intent(out) :: info
            !! Newton solve diagnostics.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(csr_matrix), optional, target, intent(in) :: damping
            !! Optional constant viscous damping matrix.
        logical, optional, intent(out) :: retry
            !! True when a smaller time step may avoid the failed trial.
        type(step_problem) :: effective
        real(real64), allocatable :: x(:), velocity(:), acceleration(:)
        real(real64), allocatable :: q(:), expanded(:)
        integer :: n

        error = ''
        if (present(retry)) retry = .false.
        info = nonlinear_solver_info()
        n = constraints%size()
        if (n < 1 .or. size(u) /= n .or. size(v) /= n .or. size(a) /= n) then
            error = 'Invalid generalized-alpha state dimensions'
            return
        end if
        if (.not. all(ieee_is_finite(u)) .or. &
            .not. all(ieee_is_finite(v)) .or. &
            .not. all(ieee_is_finite(a)) .or. &
            .not. ieee_is_finite(time) .or. .not. ieee_is_finite(step) .or. &
            .not. ieee_is_finite(rho_infinity)) then
            error = 'Generalized-alpha inputs must be finite'
            return
        end if
        if (step <= 0d0 .or. rho_infinity < 0d0 .or. &
            rho_infinity > 1d0 .or. time+step <= time .or. &
            .not. ieee_is_finite(time+step)) then
            error = 'Invalid generalized-alpha step or spectral radius'
            return
        end if
        if (step < sqrt(tiny(1d0))*4d0 .or. &
            step > sqrt(huge(1d0))/4d0) then
            error = 'Generalized-alpha step is outside the numerical range'
            return
        end if
        if (validate_csr_storage(mass) /= 0) then
            error = 'Invalid structural mass matrix'
            return
        end if
        if (size(mass,1) /= n .or. size(mass,2) /= n) then
            error = 'Structural mass dimensions do not match constraints'
            return
        end if
        if (present(damping)) then
            if (validate_csr_storage(damping) /= 0) then
                error = 'Invalid structural damping matrix'
                return
            end if
            if (size(damping,1) /= n .or. size(damping,2) /= n) then
                error = 'Structural damping dimensions do not match constraints'
                return
            end if
            effective%damping => damping
        end if
        call constraints%coordinates(u,q,error)
        if (len(error) /= 0) return
        call constraints%expand(q,expanded,error)
        if (len(error) /= 0) return
        if (.not. compatible(u,expanded)) then
            error = 'Displacement does not satisfy the fixed constraints'
            return
        end if
        call constraints%coordinates(v,q,error)
        if (len(error) /= 0) return
        call constraints%expand(q,expanded,error,homogeneous=.true.)
        if (len(error) /= 0) return
        if (.not. compatible(v,expanded)) then
            error = 'Velocity does not satisfy the homogeneous constraints'
            return
        end if
        call constraints%coordinates(a,q,error)
        if (len(error) /= 0) return
        call constraints%expand(q,expanded,error,homogeneous=.true.)
        if (len(error) /= 0) return
        if (.not. compatible(a,expanded)) then
            error = 'Acceleration does not satisfy the homogeneous constraints'
            return
        end if
        effective%model => problem
        effective%mass => mass
        effective%u = u
        effective%v = v
        effective%a = a
        effective%time = time
        effective%h = step
        effective%alpha_m = (2d0*rho_infinity-1d0)/(rho_infinity+1d0)
        effective%alpha_f = rho_infinity/(rho_infinity+1d0)
        effective%gamma = 0.5d0-effective%alpha_m+effective%alpha_f
        effective%beta = (1d0-effective%alpha_m+effective%alpha_f)**2/4d0
        x = u+step*v+step*step*(0.5d0-effective%beta)*a
        if (.not. all(ieee_is_finite(x))) then
            error = 'Generalized-alpha predictor is not finite'
            return
        end if
        call newton%solve(effective,linear,constraints,x,info,error)
        if (len(error) /= 0) then
            if (present(retry)) retry = effective%trial_retry
            return
        end if
        call kinematics(effective,x,velocity,acceleration)
        if (.not. all(ieee_is_finite(velocity)) .or. &
            .not. all(ieee_is_finite(acceleration))) then
            error = 'Generalized-alpha state is not finite'
            return
        end if
        call constraints%coordinates(velocity,q,error)
        if (len(error) /= 0) return
        call constraints%expand(q,expanded,error,homogeneous=.true.)
        if (len(error) /= 0) return
        velocity = expanded
        call constraints%coordinates(acceleration,q,error)
        if (len(error) /= 0) return
        call constraints%expand(q,expanded,error,homogeneous=.true.)
        if (len(error) /= 0) return
        acceleration = expanded
        call move_alloc(x,next_u)
        call move_alloc(velocity,next_v)
        call move_alloc(acceleration,next_a)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine adaptive_generalized_alpha_step(problem, mass, constraints, &
        linear, newton, time, step, min_step, max_step, rho_infinity, &
        relative_tolerance, displacement_tolerance, velocity_tolerance, &
        max_attempts, u, v, a, next_u, next_v, next_a, accepted_step, &
        suggested_step, error_estimate, attempts, info, error, damping)
        !! Control local error using one full step and two half steps.
        class(dynamic_problem), target, intent(inout) :: problem
            !! Trial-only force and tangent evaluator.
        type(csr_matrix), target, intent(in) :: mass
            !! Constant reference mass matrix.
        type(constraint_manager), intent(in) :: constraints
            !! Fixed affine displacement constraints.
        class(linear_system_solver), intent(in) :: linear
            !! Solver for constrained Newton corrections.
        type(newton_solver), intent(in) :: newton
            !! Newton and line-search controls.
        real(real64), intent(in) :: time
            !! Evaluation time.
        real(real64), intent(in) :: step
            !! Positive time step.
        real(real64), intent(in) :: min_step
            !! Positive minimum adaptive time step.
        real(real64), intent(in) :: max_step
            !! Positive maximum adaptive time step.
        real(real64), intent(in) :: rho_infinity
            !! High-frequency spectral radius in [0,1].
        real(real64), intent(in) :: relative_tolerance
            !! Nonnegative relative error tolerance.
        real(real64), intent(in) :: displacement_tolerance
            !! Positive absolute displacement error tolerance.
        real(real64), intent(in) :: velocity_tolerance
            !! Positive absolute velocity error tolerance.
        integer, intent(in) :: max_attempts
            !! Maximum number of full-step/half-step comparisons.
        real(real64), intent(in), dimension(:) :: u
            !! Full displacement.
        real(real64), intent(in), dimension(:) :: v
            !! Constraint-consistent velocity.
        real(real64), intent(in), dimension(:) :: a
            !! Constraint-consistent acceleration.
        real(real64), allocatable, intent(out), dimension(:) :: next_u
            !! End displacement, unallocated on failure.
        real(real64), allocatable, intent(out), dimension(:) :: next_v
            !! End velocity, unallocated on failure.
        real(real64), allocatable, intent(out), dimension(:) :: next_a
            !! Accepted end acceleration, unallocated on failure.
        real(real64), intent(out) :: accepted_step
            !! Accepted time step.
        real(real64), intent(out) :: suggested_step
            !! Suggested next time step.
        real(real64), intent(out) :: error_estimate
            !! Scaled local error estimate.
        integer, intent(out) :: attempts
            !! Number of attempted comparisons.
        type(nonlinear_solver_info), intent(out) :: info
            !! Newton diagnostics for the final half-step solve.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(csr_matrix), optional, target, intent(in) :: damping
            !! Optional constant viscous damping matrix.
        real(real64), allocatable :: coarse_u(:), coarse_v(:), coarse_a(:)
        real(real64), allocatable :: half_u(:), half_v(:), half_a(:)
        real(real64), allocatable :: fine_u(:), fine_v(:), fine_a(:)
        real(real64), allocatable :: uscale(:), vscale(:)
        real(real64) :: h, factor, unorm, vnorm
        logical :: retry
        character(:), allocatable :: last_failure

        accepted_step = 0d0
        suggested_step = 0d0
        error_estimate = 0d0
        attempts = 0
        info = nonlinear_solver_info()
        error = ''
        last_failure = ''
        if (.not. ieee_is_finite(step) .or. &
            .not. ieee_is_finite(min_step) .or. &
            .not. ieee_is_finite(max_step) .or. &
            .not. ieee_is_finite(relative_tolerance) .or. &
            .not. ieee_is_finite(displacement_tolerance) .or. &
            .not. ieee_is_finite(velocity_tolerance)) then
            error = 'Adaptive generalized-alpha controls must be finite'
            return
        end if
        if (min_step <= 0d0 .or. max_step < min_step .or. &
            step < min_step .or. step > max_step .or. &
            relative_tolerance < 0d0 .or. displacement_tolerance <= 0d0 .or. &
            velocity_tolerance <= 0d0 .or. max_attempts < 1) then
            error = 'Invalid adaptive generalized-alpha controls'
            return
        end if
        h = step
        do while (attempts < max_attempts)
            attempts = attempts+1
            call generalized_alpha_step(problem,mass,constraints,linear, &
                newton,time,h,rho_infinity,u,v,a,coarse_u,coarse_v,coarse_a, &
                info,error,damping,retry)
            if (len(error) /= 0) then
                last_failure = error
                call reduce_failed_step(h,min_step,retry,error)
                if (len(error) /= 0) return
                cycle
            end if
            call generalized_alpha_step(problem,mass,constraints,linear, &
                newton,time,h/2d0,rho_infinity,u,v,a,half_u,half_v,half_a, &
                info,error,damping,retry)
            if (len(error) /= 0) then
                last_failure = error
                call reduce_failed_step(h,min_step,retry,error)
                if (len(error) /= 0) return
                cycle
            end if
            call generalized_alpha_step(problem,mass,constraints,linear, &
                newton,time+h/2d0,h/2d0,rho_infinity,half_u,half_v,half_a, &
                fine_u,fine_v,fine_a,info,error,damping,retry)
            if (len(error) /= 0) then
                last_failure = error
                call reduce_failed_step(h,min_step,retry,error)
                if (len(error) /= 0) return
                cycle
            end if
            last_failure = ''
            uscale = displacement_tolerance+relative_tolerance* &
                max(abs(fine_u),abs(coarse_u))
            vscale = velocity_tolerance+relative_tolerance* &
                max(abs(fine_v),abs(coarse_v))
            if (.not. all(ieee_is_finite(uscale)) .or. &
                .not. all(ieee_is_finite(vscale))) then
                error = 'Adaptive generalized-alpha error scale is not finite'
                return
            end if
            unorm = maxval((abs(fine_u-coarse_u)/uscale)/3d0)
            vnorm = maxval((abs(fine_v-coarse_v)/vscale)/3d0)
            error_estimate = max(unorm,vnorm)
            if (.not. ieee_is_finite(error_estimate)) then
                error = 'Adaptive generalized-alpha error estimate is ' // &
                    'not finite'
                return
            end if
            if (error_estimate == 0d0) then
                factor = 2d0
            else
                factor = min(2d0,max(0.2d0,0.9d0*error_estimate**(-1d0/3d0)))
            end if
            suggested_step = min(max_step,max(min_step,h*factor))
            if (error_estimate <= 1d0) then
                accepted_step = h
                call move_alloc(fine_u,next_u)
                call move_alloc(fine_v,next_v)
                call move_alloc(fine_a,next_a)
                return
            end if
            if (suggested_step >= h) then
                error = 'Adaptive generalized-alpha cannot reduce the step'
                return
            end if
            h = suggested_step
        end do
        error = 'Adaptive generalized-alpha attempt limit reached'
        if (len(last_failure) > 0) error = error//': '//last_failure
    end subroutine
! ------------------------------------------------------------------------------
    subroutine reduce_failed_step(step, min_step, retry, error)
        !! Backtrack a recoverable trial without hiding fatal callback errors.
        real(real64), intent(inout) :: step
            !! Proposed time step, reduced on success.
        real(real64), intent(in) :: min_step
            !! Minimum permitted time step.
        logical, intent(in) :: retry
            !! Whether the failed trial is recoverable.
        character(:), allocatable, intent(inout) :: error
            !! Failure diagnostic; cleared only when retrying.
        real(real64) :: reduced
        if (.not. retry) return
        reduced = max(min_step,step/2d0)
        if (reduced >= step) then
            error = 'Cannot reduce failed generalized-alpha step: '//error
            return
        end if
        step = reduced
        error = ''
    end subroutine
! ------------------------------------------------------------------------------
    logical function compatible(x, expected)
        !! Check a full state against its affine reconstruction.
        real(real64), intent(in), dimension(:) :: x
            !! Vector to check.
        real(real64), intent(in), dimension(:) :: expected
            !! Expected or reconstructed vector.
        compatible = all(abs(x-expected) <= &
            64d0*epsilon(1d0)*max(1d0,abs(x),abs(expected)))
    end function
! ------------------------------------------------------------------------------
    subroutine kinematics(this, x, velocity, acceleration)
        !! Recover end-of-step velocity and acceleration from displacement.
        class(step_problem), intent(in) :: this
            !! Step context.
        real(real64), intent(in), dimension(:) :: x
            !! End-of-step displacement.
        real(real64), allocatable, intent(out), dimension(:) :: velocity
            !! End-of-step velocity.
        real(real64), allocatable, intent(out), dimension(:) :: acceleration
            !! End-of-step acceleration.
        acceleration = (x-this%u-this%h*this%v- &
            this%h*this%h*(0.5d0-this%beta)*this%a)/ &
            (this%beta*this%h*this%h)
        velocity = this%v+this%h*((1d0-this%gamma)*this%a+ &
            this%gamma*acceleration)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine step_residual(this, x, residual, status, error)
        !! Evaluate weighted force, inertia and optional damping.
        class(step_problem), intent(inout) :: this
            !! Effective step context.
        real(real64), intent(in), dimension(:) :: x
            !! Trial end-of-step displacement.
        real(real64), intent(out), dimension(:) :: residual
            !! Effective residual on success.
        integer, intent(out) :: status
            !! Kernel nonlinear evaluation status.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), allocatable :: velocity(:), acceleration(:), weighted(:)

        call kinematics(this,x,velocity,acceleration)
        weighted = (1d0-this%alpha_f)*x+this%alpha_f*this%u
        call this%model%residual(this%time+(1d0-this%alpha_f)*this%h, &
            weighted,residual,status,error)
        this%trial_retry = .false.
        if (status == nonlinear_retry .and. allocated(error)) &
            this%trial_retry = .true.
        if (status /= 0) return
        residual = residual+matmul(this%mass, &
            (1d0-this%alpha_m)*acceleration+this%alpha_m*this%a)
        if (associated(this%damping)) residual = residual+ &
            matmul(this%damping,(1d0-this%alpha_f)*velocity+ &
            this%alpha_f*this%v)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine step_tangent(this, x, tangent, error)
        !! Assemble the consistent effective tangent.
        class(step_problem), intent(inout) :: this
            !! Effective step context.
        real(real64), intent(in), dimension(:) :: x
            !! Trial end-of-step displacement.
        type(csr_matrix), intent(out) :: tangent
            !! Effective tangent on success.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(csr_matrix) :: force_tangent
        real(real64), allocatable :: weighted(:)
        real(real64) :: mass_factor, damping_factor

        weighted = (1d0-this%alpha_f)*x+this%alpha_f*this%u
        call this%model%tangent(this%time+(1d0-this%alpha_f)*this%h, &
            weighted,force_tangent,error)
        if (.not. allocated(error)) then
            error = 'Force tangent did not return an error string'
            return
        end if
        if (len(error) /= 0) return
        if (validate_csr_storage(force_tangent) /= 0) then
            error = 'Invalid structural force tangent'
            return
        end if
        if (size(force_tangent,1) /= size(this%mass,1) .or. &
            size(force_tangent,2) /= size(this%mass,2)) then
            error = 'Structural force tangent dimensions do not match mass'
            return
        end if
        mass_factor = (1d0-this%alpha_m)/(this%beta*this%h*this%h)
        damping_factor = (1d0-this%alpha_f)*this%gamma/(this%beta*this%h)
        if (.not. ieee_is_finite(mass_factor) .or. &
            .not. ieee_is_finite(damping_factor)) then
            error = 'Generalized-alpha tangent factors are not finite'
            return
        end if
        tangent = (1d0-this%alpha_f)*force_tangent+mass_factor*this%mass
        if (associated(this%damping)) tangent = tangent+ &
            damping_factor*this%damping
    end subroutine
end module
