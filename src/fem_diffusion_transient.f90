! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_diffusion_transient
    !! Time integration of the semidiscrete diffusion equations.
    !!
    !! The integrator evaluates the equations many times, often repeatedly at
    !! one time while Newton's method converges. Linear operators depend only
    !! on time, so the reduced matrices and load are kept between callbacks
    !! and assembled again only when the time changes. Those that are known not
    !! to vary with time are assembled once per solve.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix, matmul
    use fem_assembly, only : csr_pattern
    use diffeq, only : ode_integrator, bdf, rosenbrock, ode_container, &
        ode_callback_error
    use fem_mesh, only : mesh
    use fem_constraints, only : constraint_manager
    use fem_boundary_conditions, only : neumann_condition, &
        robin_condition, constant_boundary_value
    use fem_diffusion, only : scalar_diffusion_data, tensor_diffusion_data, &
        tensor_diffusion_data_3d, nonlinear_diffusion_data, &
        assemble_diffusion_capacity, assemble_diffusion_with_fields, &
        assemble_diffusion_with_tensor, assemble_diffusion_with_tensor_3d, &
        assemble_nonlinear_diffusion, assemble_nonlinear_diffusion_residual, &
        constant_diffusion_data, cell_diffusion_data, &
        constant_tensor_diffusion_data, cell_tensor_diffusion_data, &
        constant_tensor_diffusion_data_3d, cell_tensor_diffusion_data_3d
    implicit none
    private
    public :: transient_diffusion_problem, solve_transient_diffusion

    integer, parameter :: callback_fatal = 701, callback_retry = 702

    type :: transient_diffusion_problem
        !! Diffusion data for c*u_t - div(K grad u) = source.
        type(mesh) :: model
            !! Reference planar or spatial mesh.
        class(scalar_diffusion_data), allocatable :: capacity, source
            !! Positive capacity and state-independent source.
        class(scalar_diffusion_data), allocatable :: conductivity
            !! Scalar conductivity; exclusive with the other models.
        class(tensor_diffusion_data), allocatable :: tensor
            !! Planar tensor conductivity.
        class(tensor_diffusion_data_3d), allocatable :: tensor_3d
            !! Spatial tensor conductivity.
        class(nonlinear_diffusion_data), allocatable :: nonlinear
            !! Memoryless scalar conductivity depending on the state.
        character(:), allocatable :: field_name
            !! Scalar field name matching the boundary conditions.
        type(neumann_condition), allocatable :: neumann(:)
            !! Applied natural fluxes.
        type(robin_condition), allocatable :: robin(:)
            !! Robin conditions.
        integer, allocatable :: boundary_degree, volume_degree
            !! Optional quadrature degrees.
        logical :: constant_capacity = .false.
            !! Declare that CAPACITY does not vary with time.
        logical :: constant_conductivity = .false.
            !! Declare that the linear conductivity and the Robin A and B
            !! coefficients do not vary with time.
        logical :: constant_load = .false.
            !! Declare that SOURCE, the Neumann fluxes, and all Robin data do
            !! not vary with time.
    end type

    type :: callback_context
        !! Per-solve data passed through DIFFEQ's read-only callback argument.
        type(transient_diffusion_problem), pointer :: problem => null()
            !! Problem data, borrowed for the duration of a solve.
        type(constraint_manager), pointer :: constraints => null()
            !! Fixed constraints, borrowed for the duration of a solve.
        character(:), allocatable :: message
            !! Last callback failure diagnostic.
        logical :: constant_capacity = .false.
            !! True when the capacity matrix does not vary with time.
        logical :: constant_matrix = .false.
            !! True when the linear diffusion matrix does not vary with time.
        logical :: constant_load = .false.
            !! True when the natural load and source do not vary with time.
        logical :: has_capacity = .false.
            !! True when CAPACITY is available.
        logical :: has_matrix = .false.
            !! True when MATRIX and OFFSET_FLUX are available.
        logical :: has_load = .false.
            !! True when LOAD is available.
        real(real64) :: capacity_time = 0d0
            !! Evaluation time of CAPACITY.
        real(real64) :: matrix_time = 0d0
            !! Evaluation time of MATRIX and OFFSET_FLUX.
        real(real64) :: load_time = 0d0
            !! Evaluation time of LOAD.
        type(csr_matrix) :: capacity
            !! Reduced capacity matrix.
        type(csr_matrix) :: matrix
            !! Reduced linear diffusion matrix.
        real(real64), allocatable :: offset_flux(:)
            !! Full diffusion matrix times the constraint offset.
        real(real64), allocatable :: load(:)
            !! Reduced load, including the effect of prescribed values.
        type(csr_pattern) :: pattern
            !! Sparsity structure shared by nonlinear tangents.
    end type

    type :: callback_argument
        !! Indirection permits a callback to preserve its diagnostic.
        !! Callbacks use explicit pointers to avoid an IFX INTENT(IN) error
        !! when associating directly with this pointer component.
        type(callback_context), pointer :: context => null()
            !! Mutable diagnostics and read-only model data.
    end type
contains
! ------------------------------------------------------------------------------
    subroutine solve_transient_diffusion(problem, constraints, times, initial, &
        solver, output_times, values, error)
        !! Integrate using a caller-configured DIFFEQ integrator.
        !!
        !! BDF accepts all problems. ROSENBROCK requires a capacity that is
        !! known not to vary with time, because DIFFEQ forms its sparse mass
        !! matrix only once. Other integrators are rejected.
        type(transient_diffusion_problem), target, intent(in) :: problem
            !! Diffusion data, valid throughout the solve.
        type(constraint_manager), target, intent(in) :: constraints
            !! Fixed affine constraints, with at least one free coordinate.
        real(real64), intent(in), dimension(:) :: times
            !! Increasing integration time grid.
        real(real64), intent(in), dimension(:) :: initial
            !! Constraint-consistent initial state.
        class(ode_integrator), intent(inout) :: solver
            !! BDF or ROSENBROCK controls and diagnostics; its previous output
            !! is cleared.
        real(real64), allocatable, intent(out), dimension(:) :: output_times
            !! Output times, unallocated on failure.
        real(real64), allocatable, intent(out), dimension(:,:) :: values
            !! Full nodal solutions, one per output time.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic; outputs stay empty.
        type(ode_container) :: equations
        type(ode_callback_error) :: status
        type(callback_context), target :: context
        type(callback_argument) :: argument
        real(real64), allocatable :: q(:), projected(:), result(:,:), full(:)
        real(real64), allocatable :: result_times(:), result_values(:,:)
        integer :: i, models
        character(32) :: code

        call solver%clear_buffer()
        error = ''
        if (size(times) < 2) then
            error = 'At least two integration times are required'
            return
        end if
        if (.not. all(ieee_is_finite(times))) then
            error = 'Integration times must be finite'
            return
        end if
        if (any(times(2:) <= times(:size(times)-1))) then
            error = 'Integration times must be strictly increasing'
            return
        end if
        if (.not. allocated(problem%capacity) .or. &
            .not. allocated(problem%source) .or. &
            .not. allocated(problem%field_name)) then
            error = 'Capacity, source, and field name must be allocated'
            return
        end if
        models = 0
        if (allocated(problem%conductivity)) models = models+1
        if (allocated(problem%tensor)) models = models+1
        if (allocated(problem%tensor_3d)) models = models+1
        if (allocated(problem%nonlinear)) models = models+1
        if (models /= 1) then
            error = 'Allocate exactly one diffusion conductivity model'
            return
        end if
        if (constraints%free_size() <= 0) then
            error = 'Constraints must have at least one free coordinate'
            return
        end if
        call constraints%coordinates(initial,q,error)
        if (len(error) /= 0) return
        call constraints%expand(q,projected,error)
        if (len(error) /= 0) return
        if (size(initial) /= size(projected)) then
            error = 'Initial state does not match the constraints'
            return
        end if
        if (any(abs(initial-projected) > &
            64d0*epsilon(1d0)*max(1d0,abs(initial),abs(projected)))) then
            error = 'Initial state does not satisfy the fixed constraints'
            return
        end if
        context%problem => problem
        context%constraints => constraints
        context%message = ''
        argument%context => context
        equations%fcn_aware => transient_rhs
        equations%sparse_jacobian_aware => transient_jacobian
        equations%sparse_mass_matrix_aware => transient_mass
        call find_constant_operators(context)
        select type (solver)
        class is (bdf)
        class is (rosenbrock)
            if (.not. context%constant_capacity) then
                error = 'The Rosenbrock integrator requires a capacity ' // &
                    'that does not vary with time; set ' // &
                    'constant_capacity if this is true of the data, ' // &
                    'or use BDF'
                return
            end if
        class default
            error = 'Transient diffusion requires a BDF or Rosenbrock ' // &
                'integrator'
            return
        end select
        call equations%set_is_mass_matrix_dependent( &
            .not. context%constant_capacity)
        call solver%solve(equations,times,q,err=status,args=argument)
        if (status%error_flag /= 0 .or. &
            .not. solver%get_integration_successful()) then
            write(code,'(i0)') status%error_flag
            error = 'Transient integration failed (status '//trim(code)//')'
            if (status%error_flag == callback_fatal .or. &
                status%error_flag == callback_retry) then
                if (len(context%message) > 0) &
                    error = error//': '//context%message
                if (status%recoverable_error) &
                    error = error//' (recoverable callback error)'
            end if
            return
        end if
        result = solver%get_solution()
        if (size(result,2) /= size(q)+1 .or. size(result,1) < 2) then
            error = 'Integrator returned an invalid solution shape'
            return
        end if
        if (size(times) > 2) then
            if (size(result,1) /= size(times)) then
                error = 'Integrator did not return every requested time'
                return
            end if
            if (any(result(:,1) /= times)) then
                error = 'Integrator returned unexpected output times'
                return
            end if
        end if
        if (.not. all(ieee_is_finite(result))) then
            error = 'Integrator returned nonfinite solution data'
            return
        end if
        if (any(result(2:,1) <= result(:size(result,1)-1,1))) then
            error = 'Integrator returned non-increasing output times'
            return
        end if
        if (result(1,1) /= times(1) .or. &
            abs(result(size(result,1),1)-times(size(times))) > &
            64d0*epsilon(1d0)*max(1d0,abs(times(size(times))))) then
            error = 'Integrator did not return the full integration interval'
            return
        end if
        allocate(result_times(size(result,1)), &
            result_values(size(initial),size(result,1)))
        result_times = result(:,1)
        do i = 1, size(result,1)
            call constraints%expand(result(i,2:),full,error)
            if (len(error) /= 0) return
            result_values(:,i) = full
        end do
        call move_alloc(result_times,output_times)
        call move_alloc(result_values,values)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine transient_rhs(time, q, rhs, status, args)
        !! Evaluate the reduced right-hand side, including natural loads.
        real(real64), intent(in) :: time
            !! Evaluation time.
        real(real64), intent(in), dimension(:) :: q
            !! Reduced trial state.
        real(real64), intent(out), dimension(:) :: rhs
            !! Reduced right-hand side on success.
        type(ode_callback_error), intent(out) :: status
            !! DIFFEQ callback status.
        class(*), optional, intent(in) :: args
            !! Per-solve callback context.
        type(callback_context), pointer :: ctx
        real(real64), allocatable :: full(:), force(:), reduced(:)
        character(:), allocatable :: error
        logical :: retry

        status = ode_callback_error()
        if (.not. present(args)) then
            status%error_flag = callback_fatal
            return
        end if
        select type (args)
        type is (callback_argument)
            ctx => args%context
            associate(p => ctx%problem, c => ctx%constraints)
                if (allocated(p%nonlinear)) then
                    retry = .false.
                    call c%expand(q,full,error)
                    if (len(error) == 0) &
                        call assemble_nonlinear_diffusion_residual(p%model, &
                            p%nonlinear,p%source,full,p%field_name,time,force, &
                            error,p%neumann,p%robin,p%boundary_degree, &
                            p%volume_degree,retry)
                    if (len(error) /= 0) then
                        call set_failure(ctx,error,status,retry)
                        return
                    end if
                    call c%reduce_vector(-force,reduced,error)
                else
                    call update_operators(ctx,time,error)
                    if (len(error) == 0) &
                        reduced = ctx%load-matmul(ctx%matrix,q)
                    if (len(error) == 0) then
                        if (.not. all(ieee_is_finite(reduced))) &
                            error = 'Diffusion right-hand side is not finite'
                    end if
                end if
                if (len(error) /= 0) then
                    call set_failure(ctx,error,status,.false.)
                    return
                end if
                rhs = reduced
            end associate
        class default
            status%error_flag = callback_fatal
        end select
    end subroutine
! ------------------------------------------------------------------------------
    subroutine transient_jacobian(time, q, jac, status, args)
        !! Evaluate the sparse Jacobian of the reduced right-hand side.
        real(real64), intent(in) :: time
            !! Evaluation time.
        real(real64), intent(in), dimension(:) :: q
            !! Reduced trial state.
        type(csr_matrix), intent(out) :: jac
            !! Reduced sparse Jacobian on success.
        type(ode_callback_error), intent(out) :: status
            !! DIFFEQ callback status.
        class(*), optional, intent(in) :: args
            !! Per-solve callback context.
        type(callback_context), pointer :: ctx
        type(csr_matrix) :: matrix
        real(real64), allocatable :: full(:), unused(:)
        character(:), allocatable :: error
        logical :: retry

        status = ode_callback_error()
        if (.not. present(args)) then
            status%error_flag = callback_fatal
            return
        end if
        select type (args)
        type is (callback_argument)
            ctx => args%context
            associate(p => ctx%problem, c => ctx%constraints)
                retry = .false.
                if (allocated(p%nonlinear)) then
                    call c%expand(q,full,error)
                    if (len(error) == 0) &
                        call assemble_nonlinear_diffusion(p%model,p%nonlinear, &
                            p%source,full,p%field_name,time,matrix,unused, &
                            error,p%neumann,p%robin,p%boundary_degree, &
                            p%volume_degree,retry,ctx%pattern)
                    if (len(error) == 0) &
                        call c%reduce_matrix(matrix,jac,error)
                else
                    call update_operators(ctx,time,error)
                    if (len(error) == 0) jac = ctx%matrix
                end if
                if (len(error) /= 0) then
                    call set_failure(ctx,error,status,retry)
                    return
                end if
                jac%values = -jac%values
            end associate
        class default
            status%error_flag = callback_fatal
        end select
    end subroutine
! ------------------------------------------------------------------------------
    subroutine transient_mass(time, q, mass, status, args)
        !! Return the consistent reduced capacity matrix at the current time.
        real(real64), intent(in) :: time
            !! Evaluation time.
        real(real64), intent(in), dimension(:) :: q
            !! Reduced trial state.
        type(csr_matrix), intent(out) :: mass
            !! Reduced capacity matrix on success.
        type(ode_callback_error), intent(out) :: status
            !! DIFFEQ callback status.
        class(*), optional, intent(in) :: args
            !! Per-solve callback context.
        type(callback_context), pointer :: ctx
        type(csr_matrix) :: matrix
        character(:), allocatable :: error

        status = ode_callback_error()
        if (.not. present(args)) then
            status%error_flag = callback_fatal
            return
        end if
        select type (args)
        type is (callback_argument)
            ctx => args%context
            associate(p => ctx%problem, c => ctx%constraints)
                if (.not. (ctx%has_capacity .and. (ctx%constant_capacity &
                    .or. time == ctx%capacity_time))) then
                    ctx%has_capacity = .false.
                    call assemble_diffusion_capacity(p%model,p%capacity,time, &
                        matrix,error,p%volume_degree)
                    if (len(error) == 0) &
                        call c%reduce_matrix(matrix,ctx%capacity,error)
                    if (len(error) /= 0) then
                        call set_failure(ctx,error,status,.false.)
                        return
                    end if
                    ctx%capacity_time = time
                    ctx%has_capacity = .true.
                end if
                mass = ctx%capacity
            end associate
        class default
            status%error_flag = callback_fatal
        end select
    end subroutine
! ------------------------------------------------------------------------------
    subroutine update_operators(context, time, error)
        !! Make the reduced matrix and load of a linear problem current.
        type(callback_context), intent(inout) :: context
            !! Operators to update, assembling only those that are out of date.
        real(real64), intent(in) :: time
            !! Evaluation time.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(csr_matrix) :: matrix
        real(real64), allocatable :: force(:), zero(:), offset(:)
        logical :: keep_matrix, keep_load

        error = ''
        keep_matrix = context%has_matrix .and. (context%constant_matrix .or. &
            time == context%matrix_time)
        keep_load = context%has_load .and. (context%constant_load .or. &
            time == context%load_time)
        ! The prescribed values make the load depend on the matrix as well.
        if (keep_matrix .and. keep_load) return
        context%has_load = .false.
        context%has_matrix = keep_matrix
        call assemble_linear(context%problem,time,keep_matrix,matrix,force, &
            error)
        if (len(error) /= 0) return
        if (.not. keep_matrix) then
            call context%constraints%reduce_matrix(matrix,context%matrix,error)
            if (len(error) /= 0) return
            allocate(zero(context%constraints%free_size()),source=0d0)
            call context%constraints%expand(zero,offset,error)
            if (len(error) /= 0) return
            context%offset_flux = matmul(matrix,offset)
            context%matrix_time = time
            context%has_matrix = .true.
        end if
        force = force-context%offset_flux
        call context%constraints%reduce_vector(force,context%load,error)
        if (len(error) /= 0) return
        context%load_time = time
        context%has_load = .true.
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assemble_linear(p, time, load_only, matrix, rhs, error)
        !! Assemble the chosen state-independent diffusion operator.
        type(transient_diffusion_problem), intent(in) :: p
            !! Validated problem data.
        real(real64), intent(in) :: time
            !! Evaluation time.
        logical, intent(in) :: load_only
            !! Skip the matrix when true.
        type(csr_matrix), intent(out) :: matrix
            !! Full diffusion matrix on success, empty for LOAD_ONLY.
        real(real64), allocatable, intent(out), dimension(:) :: rhs
            !! Full source and natural-load vector on success.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.

        if (allocated(p%conductivity)) then
            call assemble_diffusion_with_fields(p%model,p%conductivity, &
                p%source,p%field_name,time,matrix,rhs,error,p%neumann, &
                p%robin,p%boundary_degree,p%volume_degree,load_only)
        else if (allocated(p%tensor)) then
            call assemble_diffusion_with_tensor(p%model,p%tensor,p%source, &
                p%field_name,time,matrix,rhs,error,p%neumann,p%robin, &
                p%boundary_degree,p%volume_degree,load_only)
        else
            call assemble_diffusion_with_tensor_3d(p%model,p%tensor_3d, &
                p%source,p%field_name,time,matrix,rhs,error,p%neumann, &
                p%robin,p%boundary_degree,p%volume_degree,load_only)
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine find_constant_operators(context)
        !! Combine the user's declarations with data of built-in types that
        !! cannot vary with time.
        type(callback_context), intent(inout) :: context
            !! Context whose constant-operator flags are set.
        logical :: fixed_matrix, fixed_load
        integer :: i

        associate(p => context%problem)
            context%constant_capacity = p%constant_capacity .or. &
                is_time_independent(p%capacity)
            fixed_matrix = .false.
            if (allocated(p%conductivity)) &
                fixed_matrix = is_time_independent(p%conductivity)
            if (allocated(p%tensor)) &
                fixed_matrix = is_time_independent(p%tensor)
            if (allocated(p%tensor_3d)) &
                fixed_matrix = is_time_independent(p%tensor_3d)
            fixed_load = is_time_independent(p%source)
            if (allocated(p%neumann)) then
                do i = 1, size(p%neumann)
                    fixed_load = fixed_load .and. &
                        is_time_independent(p%neumann(i)%flux)
                end do
            end if
            if (allocated(p%robin)) then
                do i = 1, size(p%robin)
                    fixed_matrix = fixed_matrix .and. &
                        is_time_independent(p%robin(i)%a) .and. &
                        is_time_independent(p%robin(i)%b)
                    fixed_load = fixed_load .and. &
                        is_time_independent(p%robin(i)%b) .and. &
                        is_time_independent(p%robin(i)%g)
                end do
            end if
            context%constant_matrix = p%constant_conductivity .or. fixed_matrix
            context%constant_load = p%constant_load .or. fixed_load
        end associate
    end subroutine
! ------------------------------------------------------------------------------
    logical function is_time_independent(data) result(fixed)
        !! Recognize built-in data that does not depend on time.
        class(*), optional, intent(in) :: data
            !! Coefficient or boundary data. Types that extend a built-in type
            !! may override its evaluation, so they are not recognized.
            !! Unallocated data, which assembly rejects, counts as absent.

        fixed = .false.
        if (.not. present(data)) return
        select type (data)
        type is (constant_diffusion_data)
            fixed = .true.
        type is (cell_diffusion_data)
            fixed = .true.
        type is (constant_tensor_diffusion_data)
            fixed = .true.
        type is (cell_tensor_diffusion_data)
            fixed = .true.
        type is (constant_tensor_diffusion_data_3d)
            fixed = .true.
        type is (cell_tensor_diffusion_data_3d)
            fixed = .true.
        type is (constant_boundary_value)
            fixed = .true.
        end select
    end function
! ------------------------------------------------------------------------------
    subroutine set_failure(context, message, status, retry)
        !! Pass a diagnostic through DIFFEQ's callback status interface.
        type(callback_context), intent(inout) :: context
            !! Context that retains the diagnostic.
        character(*), intent(in) :: message
            !! Failure description.
        type(ode_callback_error), intent(out) :: status
            !! Failure status for DIFFEQ.
        logical, intent(in) :: retry
            !! Whether the failure is potentially recoverable.
        context%message = message
        status = ode_callback_error()
        status%error_flag = callback_fatal
        status%recoverable_error = retry
        if (retry) status%error_flag = callback_retry
    end subroutine
end module
