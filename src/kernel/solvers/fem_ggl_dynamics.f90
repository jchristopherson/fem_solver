! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_ggl_dynamics
    !! BDF dynamics with autonomous holonomic constraints via DIFFEQ GGL.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix, matmul, size, validate_csr_storage
    use diffeq, only : bdf, ggl_container, ode_callback_error
    use fem_generalized_alpha, only : dynamic_problem
    use fem_nonlinear_solvers, only : nonlinear_ok, nonlinear_retry
    implicit none
    private
    public :: holonomic_constraints
    public :: integrate_bdf_ggl

    integer, parameter :: callback_fatal = 701, callback_retry = 702

    type, abstract :: holonomic_constraints
        !! Autonomous constraints g(u)=0, evaluated at off-manifold trials.
    contains
        procedure(constraint_residual), deferred :: residual
        procedure(constraint_jacobian), deferred :: jacobian
        procedure(constraint_curvature), deferred :: curvature
    end type

    abstract interface
        subroutine constraint_residual(this, u, value, status, error)
            !! Evaluate the position constraints.
            import :: holonomic_constraints, real64
            class(holonomic_constraints), intent(inout) :: this
                !! Constraint data and trial workspace.
            real(real64), intent(in), dimension(:) :: u
                !! Full displacement.
            real(real64), intent(out), dimension(:) :: value
                !! Constraint residuals.
            integer, intent(out) :: status
                !! Kernel nonlinear status.
            character(:), allocatable, intent(out) :: error
                !! Empty on success, otherwise a diagnostic.
        end subroutine
        subroutine constraint_jacobian(this, u, jacobian, status, error)
            !! Evaluate the derivative of the constraints.
            import :: holonomic_constraints, real64
            class(holonomic_constraints), intent(inout) :: this
                !! Constraint data and trial workspace.
            real(real64), intent(in), dimension(:) :: u
                !! Full displacement.
            real(real64), intent(out), dimension(:,:) :: jacobian
                !! Constraint-by-displacement Jacobian.
            integer, intent(out) :: status
                !! Kernel nonlinear status.
            character(:), allocatable, intent(out) :: error
                !! Empty on success, otherwise a diagnostic.
        end subroutine
        subroutine constraint_curvature(this, u, direction, velocity, &
            value, status, error)
            !! Evaluate DG(u)[direction]*velocity.
            import :: holonomic_constraints, real64
            class(holonomic_constraints), intent(inout) :: this
                !! Constraint data and trial workspace.
            real(real64), intent(in), dimension(:) :: u
                !! Full displacement.
            real(real64), intent(in), dimension(:) :: direction
                !! Constraint Jacobian directional derivative argument.
            real(real64), intent(in), dimension(:) :: velocity
                !! Velocity vector.
            real(real64), intent(out), dimension(:) :: value
                !! One curvature term per constraint.
            integer, intent(out) :: status
                !! Kernel nonlinear status.
            character(:), allocatable, intent(out) :: error
                !! Empty on success, otherwise a diagnostic.
        end subroutine
    end interface

    type :: ggl_context
        !! Per-solve model, constraints, matrices and diagnostic.
        class(dynamic_problem), pointer :: problem => null()
            !! Borrowed force model.
        class(holonomic_constraints), pointer :: constraints => null()
            !! Borrowed holonomic constraint callbacks.
        type(csr_matrix), pointer :: mass => null(), damping => null()
            !! Borrowed mass and optional damping matrices.
        character(:), allocatable :: message
            !! Diagnostic retained across callback boundaries.
    end type
    type :: ggl_argument
        !! Indirection permits a callback to preserve a diagnostic.
        type(ggl_context), pointer :: context => null()
            !! Context for the current GGL integration.
    end type
contains
! ------------------------------------------------------------------------------
    subroutine integrate_bdf_ggl(problem, constraints, constraint_count, mass, &
        solver, times, initial_u, initial_v, constraint_tolerance, &
        output_times, displacements, velocities, force_multipliers, &
        kinematic_multipliers, error, damping, alpha, beta)
        !! Integrate an autonomous holonomic system using stabilized GGL.
        class(dynamic_problem), target, intent(inout) :: problem
            !! Force and tangent model; evaluations must not commit history.
        class(holonomic_constraints), target, intent(inout) :: constraints
            !! Position, Jacobian and curvature callbacks.
        integer, intent(in) :: constraint_count
            !! Number of independent constraints, between one and N.
        type(csr_matrix), target, intent(in) :: mass
            !! Constant nonsingular physical mass matrix.
        type(bdf), intent(inout) :: solver
            !! Caller-configured DIFFEQ BDF integrator.
        real(real64), intent(in), dimension(:) :: times
            !! Increasing integration time grid.
        real(real64), intent(in), dimension(:) :: initial_u
            !! Constraint-consistent initial displacement.
        real(real64), intent(in), dimension(:) :: initial_v
            !! Constraint-consistent initial velocity.
        real(real64), intent(in) :: constraint_tolerance
            !! Absolute tolerance for both g and G*v initially.
        real(real64), allocatable, intent(out), dimension(:) :: output_times
            !! Returned times, unallocated on failure.
        real(real64), allocatable, intent(out), dimension(:,:) :: displacements
            !! Full displacement at each output time.
        real(real64), allocatable, intent(out), dimension(:,:) :: velocities
            !! Physical velocity at each output time.
        real(real64), allocatable, intent(out), &
            dimension(:,:) :: force_multipliers
            !! GGL force multipliers, one column per time.
        real(real64), allocatable, intent(out), &
            dimension(:,:) :: kinematic_multipliers
            !! GGL kinematic multipliers, one column per time.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(csr_matrix), optional, target, intent(in) :: damping
            !! Optional constant viscous damping matrix.
        real(real64), optional, intent(in) :: alpha
            !! Nonnegative GGL stabilization rate; defaults to one.
        real(real64), optional, intent(in) :: beta
            !! Nonnegative GGL stabilization rate; defaults to one.
        type(ggl_container) :: equations
        type(ode_callback_error) :: status
        type(ggl_context), target :: context
        type(ggl_argument) :: argument
        real(real64), allocatable :: state(:), result(:,:)
        real(real64), allocatable :: tt(:), us(:,:), vs(:,:), ls(:,:), ms(:,:)
        real(real64) :: gain_a, gain_b
        integer :: n, m
        logical :: valid

        call solver%clear_buffer()
        error = ''
        n = size(initial_u)
        m = constraint_count
        if (n < 1 .or. size(initial_v) /= n .or. m < 1 .or. m > n) then
            error = 'Invalid GGL state or constraint dimensions'
            return
        end if
        if (n > (huge(n)/2)-m) then
            error = 'GGL state exceeds integer capacity'
            return
        end if
        if (size(times) < 2) then
            error = 'At least two GGL times are required'
            return
        end if
        if (.not. all(ieee_is_finite(times)) .or. &
            .not. all(ieee_is_finite(initial_u)) .or. &
            .not. all(ieee_is_finite(initial_v)) .or. &
            .not. ieee_is_finite(constraint_tolerance)) then
            error = 'GGL times, initial state and tolerance must be finite'
            return
        end if
        if (any(times(2:) <= times(:size(times)-1)) .or. &
            constraint_tolerance < 0d0) then
            error = 'Invalid GGL time grid or constraint tolerance'
            return
        end if
        gain_a = 1d0
        gain_b = 1d0
        if (present(alpha)) gain_a = alpha
        if (present(beta)) gain_b = beta
        if (.not. ieee_is_finite(gain_a) .or. &
            .not. ieee_is_finite(gain_b)) then
            error = 'GGL stabilization rates must be finite'
            return
        end if
        if (gain_a < 0d0 .or. gain_b < 0d0) then
            error = 'GGL stabilization rates must be nonnegative'
            return
        end if
        if (validate_csr_storage(mass) /= 0) then
            error = 'Invalid GGL physical mass matrix'
            return
        end if
        if (size(mass,1) /= n .or. size(mass,2) /= n) then
            error = 'GGL physical mass dimensions do not match the state'
            return
        end if
        if (present(damping)) then
            if (validate_csr_storage(damping) /= 0) then
                error = 'Invalid GGL damping matrix'
                return
            end if
            if (size(damping,1) /= n .or. size(damping,2) /= n) then
                error = 'GGL damping dimensions do not match the state'
                return
            end if
            context%damping => damping
        end if
        context%problem => problem
        context%constraints => constraints
        context%mass => mass
        context%message = ''
        argument%context => context
        call equations%initialize(n,m,alpha=gain_a,beta=gain_b)
        call equations%set_thread_count(1)
        equations%fcn_aware => ggl_force
        equations%sparse_mass_matrix_aware => ggl_mass
        equations%constraints_aware => ggl_constraint
        equations%constraint_jacobian_aware => ggl_jacobian
        equations%constraint_curvature_aware => ggl_curvature
        allocate(state(2*(n+m)),source=0d0)
        state(:n) = initial_u
        state(n+1:2*n) = initial_v
        valid = equations%validate_initial_conditions(times(1),state, &
            constraint_tolerance,args=argument,err=status)
        if (status%error_flag /= 0) then
            call describe_failure('GGL initial validation',status,context,error)
            return
        end if
        if (.not. valid) then
            error = 'Initial GGL displacement or velocity violates constraints'
            return
        end if
        call equations%initialize_multipliers(times(1),state, &
            args=argument,err=status)
        if (status%error_flag /= 0) then
            call describe_failure('GGL multiplier initialization',status, &
                context,error)
            return
        end if
        call solver%solve(equations,times,state,err=status,args=argument)
        if (status%error_flag /= 0 .or. &
            .not. solver%get_integration_successful()) then
            call describe_failure('GGL BDF integration',status,context,error)
            return
        end if
        result = solver%get_solution()
        if (size(result,2) /= size(state)+1 .or. size(result,1) < 2) then
            error = 'BDF returned an invalid GGL solution shape'
            return
        end if
        if (.not. all(ieee_is_finite(result))) then
            error = 'BDF returned nonfinite GGL solution data'
            return
        end if
        if (any(result(2:,1) <= result(:size(result,1)-1,1))) then
            error = 'BDF returned non-increasing GGL times'
            return
        end if
        if (size(times) > 2) then
            if (size(result,1) /= size(times)) then
                error = 'BDF did not return every requested GGL time'
                return
            end if
            if (any(result(:,1) /= times)) then
                error = 'BDF returned unexpected GGL output times'
                return
            end if
        end if
        if (result(1,1) /= times(1) .or. &
            abs(result(size(result,1),1)-times(size(times))) > &
            64d0*epsilon(1d0)*max(1d0,abs(times(size(times))))) then
            error = 'BDF did not return the full GGL time interval'
            return
        end if
        tt = result(:,1)
        us = transpose(result(:,2:n+1))
        vs = transpose(result(:,n+2:2*n+1))
        ls = transpose(result(:,2*n+2:2*n+m+1))
        ms = transpose(result(:,2*n+m+2:))
        call move_alloc(tt,output_times)
        call move_alloc(us,displacements)
        call move_alloc(vs,velocities)
        call move_alloc(ls,force_multipliers)
        call move_alloc(ms,kinematic_multipliers)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine ggl_force(time, state, force, status, args)
        !! Return applied force excluding the GGL multiplier forces.
        real(real64), intent(in) :: time
            !! Evaluation time.
        real(real64), intent(in), dimension(:) :: state
            !! Full trial displacement followed by physical velocity.
        real(real64), intent(out), dimension(:) :: force
            !! Applied force.
        type(ode_callback_error), intent(out) :: status
            !! DIFFEQ callback status.
        class(*), optional, intent(in) :: args
            !! Per-solve context.
        character(:), allocatable :: message
        integer :: n, evaluation
        status = ode_callback_error()
        if (.not. present(args)) then
            status%error_flag = callback_fatal
            return
        end if
        select type (args)
        type is (ggl_argument)
            block
                type(ggl_context), pointer :: ctx
                ctx => args%context
                n = size(force)
                call ctx%problem%residual(time,state(:n),force,evaluation, &
                    message)
                call callback_result(ctx,evaluation,message,status,'Force')
                if (status%error_flag /= 0) return
                if (.not. all(ieee_is_finite(force))) then
                    call callback_failure(ctx,'Nonfinite GGL force',status)
                    return
                end if
                force = -force
                if (associated(ctx%damping)) force = force- &
                    matmul(ctx%damping,state(n+1:))
                if (.not. all(ieee_is_finite(force))) &
                    call callback_failure(ctx,'Nonfinite GGL force',status)
            end block
        class default
            status%error_flag = callback_fatal
        end select
    end subroutine
! ------------------------------------------------------------------------------
    subroutine ggl_mass(time, u, mass, status, args)
        !! Supply the constant physical mass matrix to DIFFEQ.
        real(real64), intent(in) :: time
            !! Evaluation time, unused for constant mass.
        real(real64), intent(in), dimension(:) :: u
            !! Trial displacement, unused for constant mass.
        type(csr_matrix), intent(out) :: mass
            !! Physical mass matrix.
        type(ode_callback_error), intent(out) :: status
            !! DIFFEQ callback status.
        class(*), optional, intent(in) :: args
            !! Per-solve context.
        status = ode_callback_error()
        if (.not. present(args)) then
            status%error_flag = callback_fatal
            return
        end if
        select type (args)
        type is (ggl_argument)
            mass = args%context%mass
        class default
            status%error_flag = callback_fatal
        end select
    end subroutine
! ------------------------------------------------------------------------------
    subroutine ggl_constraint(time, u, value, status, args)
        !! Evaluate autonomous constraint residuals.
        real(real64), intent(in) :: time
            !! Evaluation time; unused by autonomous constraints.
        real(real64), intent(in), dimension(:) :: u
            !! Full displacement.
        real(real64), intent(out), dimension(:) :: value
            !! Position constraint residuals.
        type(ode_callback_error), intent(out) :: status
            !! DIFFEQ callback status.
        class(*), optional, intent(in) :: args
            !! Per-solve context.
        character(:), allocatable :: message
        integer :: evaluation
        status = ode_callback_error()
        if (.not. present(args)) then
            status%error_flag = callback_fatal
            return
        end if
        select type (args)
        type is (ggl_argument)
            block
                type(ggl_context), pointer :: ctx
                ctx => args%context
                call ctx%constraints%residual(u,value,evaluation,message)
                call callback_result(ctx,evaluation,message,status, &
                    'Constraint')
                if (status%error_flag /= 0) return
                if (.not. all(ieee_is_finite(value))) &
                    call callback_failure(ctx,'Nonfinite GGL constraint',status)
            end block
        class default
            status%error_flag = callback_fatal
        end select
    end subroutine
! ------------------------------------------------------------------------------
    subroutine ggl_jacobian(time, u, jacobian, status, args)
        !! Evaluate the autonomous constraint Jacobian.
        real(real64), intent(in) :: time
            !! Evaluation time; unused by autonomous constraints.
        real(real64), intent(in), dimension(:) :: u
            !! Full displacement.
        real(real64), intent(out), dimension(:,:) :: jacobian
            !! Constraint-by-displacement Jacobian.
        type(ode_callback_error), intent(out) :: status
            !! DIFFEQ callback status.
        class(*), optional, intent(in) :: args
            !! Per-solve context.
        character(:), allocatable :: message
        integer :: evaluation
        status = ode_callback_error()
        if (.not. present(args)) then
            status%error_flag = callback_fatal
            return
        end if
        select type (args)
        type is (ggl_argument)
            block
                type(ggl_context), pointer :: ctx
                ctx => args%context
                call ctx%constraints%jacobian(u,jacobian,evaluation,message)
                call callback_result(ctx,evaluation,message,status, &
                    'Constraint Jacobian')
                if (status%error_flag /= 0) return
                if (.not. all(ieee_is_finite(jacobian))) &
                    call callback_failure(ctx,'Nonfinite GGL Jacobian',status)
            end block
        class default
            status%error_flag = callback_fatal
        end select
    end subroutine
! ------------------------------------------------------------------------------
    subroutine ggl_curvature(time, u, direction, velocity, value, status, args)
        !! Evaluate the directional constraint curvature.
        real(real64), intent(in) :: time
            !! Evaluation time; unused by autonomous constraints.
        real(real64), intent(in), dimension(:) :: u
            !! Full displacement.
        real(real64), intent(in), dimension(:) :: direction
            !! Constraint Jacobian directional derivative argument.
        real(real64), intent(in), dimension(:) :: velocity
            !! Velocity vector.
        real(real64), intent(out), dimension(:) :: value
            !! Constraint curvature terms.
        type(ode_callback_error), intent(out) :: status
            !! DIFFEQ callback status.
        class(*), optional, intent(in) :: args
            !! Per-solve context.
        character(:), allocatable :: message
        integer :: evaluation
        status = ode_callback_error()
        if (.not. present(args)) then
            status%error_flag = callback_fatal
            return
        end if
        select type (args)
        type is (ggl_argument)
            block
                type(ggl_context), pointer :: ctx
                ctx => args%context
                call ctx%constraints%curvature(u,direction,velocity,value, &
                    evaluation,message)
                call callback_result(ctx,evaluation,message,status, &
                    'Constraint curvature')
                if (status%error_flag /= 0) return
                if (.not. all(ieee_is_finite(value))) &
                    call callback_failure(ctx,'Nonfinite GGL curvature',status)
            end block
        class default
            status%error_flag = callback_fatal
        end select
    end subroutine
! ------------------------------------------------------------------------------
    subroutine callback_result(context, evaluation, message, status, label)
        !! Translate kernel callback status into DIFFEQ status.
        type(ggl_context), intent(inout) :: context
            !! Per-solve diagnostic storage.
        integer, intent(in) :: evaluation
            !! Kernel callback status.
        character(:), allocatable, intent(in) :: message
            !! Callback diagnostic, required to be allocated.
        type(ode_callback_error), intent(out) :: status
            !! DIFFEQ status.
        character(*), intent(in) :: label
            !! Callback name for malformed results.
        status = ode_callback_error()
        if (.not. allocated(message)) then
            call callback_failure(context,label//' returned no error string', &
                status)
        else if (evaluation == nonlinear_ok .and. len(message) == 0) then
            return
        else
            context%message = message
            if (len(message) == 0) context%message = label//' evaluation failed'
            status%error_flag = callback_fatal
            if (evaluation == nonlinear_retry) then
                status%error_flag = callback_retry
                status%recoverable_error = .true.
            end if
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine callback_failure(context, message, status)
        !! Report a fatal adapter or callback contract violation.
        type(ggl_context), intent(inout) :: context
            !! Per-solve diagnostic storage.
        character(*), intent(in) :: message
            !! Failure diagnostic.
        type(ode_callback_error), intent(out) :: status
            !! DIFFEQ status.
        context%message = message
        status = ode_callback_error(callback_fatal)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine describe_failure(stage, status, context, error)
        !! Format a DIFFEQ failure and any matching callback diagnostic.
        character(*), intent(in) :: stage
            !! Failing operation.
        type(ode_callback_error), intent(in) :: status
            !! DIFFEQ status.
        type(ggl_context), intent(in) :: context
            !! Per-solve diagnostic storage.
        character(:), allocatable, intent(out) :: error
            !! Nonempty error diagnostic.
        character(32) :: code
        write(code,'(i0)') status%error_flag
        error = stage//' failed (status '//trim(code)//')'
        if (status%error_flag == callback_fatal .or. &
            status%error_flag == callback_retry) then
            if (len(context%message) > 0) error = error//': '//context%message
        end if
    end subroutine
end module
