! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_diffusion_transient
    !! BDF integration of the semidiscrete diffusion equations.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix, matmul
    use diffeq, only : bdf, ode_container, ode_callback_error
    use fem_mesh, only : mesh
    use fem_constraints, only : constraint_manager
    use fem_boundary_conditions, only : neumann_condition, robin_condition
    use fem_diffusion, only : scalar_diffusion_data, tensor_diffusion_data, &
        tensor_diffusion_data_3d, nonlinear_diffusion_data, &
        assemble_diffusion_capacity, assemble_diffusion_with_fields, &
        assemble_diffusion_with_tensor, assemble_diffusion_with_tensor_3d, &
        assemble_nonlinear_diffusion, assemble_nonlinear_diffusion_residual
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
    end type

    type :: callback_context
        !! Per-solve data passed through DIFFEQ's read-only callback argument.
        type(transient_diffusion_problem), pointer :: problem => null()
            !! Problem data, borrowed for the duration of a solve.
        type(constraint_manager), pointer :: constraints => null()
            !! Fixed constraints, borrowed for the duration of a solve.
        character(:), allocatable :: message
            !! Last callback failure diagnostic.
    end type

    type :: callback_argument
        !! Indirection permits a callback to preserve its diagnostic.
        type(callback_context), pointer :: context => null()
            !! Mutable diagnostics and read-only model data.
    end type
contains
! ------------------------------------------------------------------------------
    subroutine solve_transient_diffusion(problem, constraints, times, initial, &
        solver, output_times, values, error)
        !! Integrate using a caller-configured DIFFEQ BDF instance.
        type(transient_diffusion_problem), target, intent(in) :: problem
            !! Diffusion data, valid throughout the solve.
        type(constraint_manager), target, intent(in) :: constraints
            !! Fixed affine constraints, with at least one free coordinate.
        real(real64), intent(in), dimension(:) :: times
            !! Increasing integration time grid.
        real(real64), intent(in), dimension(:) :: initial
            !! Constraint-consistent initial state.
        type(bdf), intent(inout) :: solver
            !! BDF controls and diagnostics; its previous output is cleared.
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
        call equations%set_is_mass_matrix_dependent(.true.)
        call solver%solve(equations,times,q,err=status,args=argument)
        if (status%error_flag /= 0 .or. &
            .not. solver%get_integration_successful()) then
            write(code,'(i0)') status%error_flag
            error = 'Transient BDF integration failed (status '//trim(code)//')'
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
            error = 'BDF returned an invalid solution shape'
            return
        end if
        if (size(times) > 2) then
            if (size(result,1) /= size(times)) then
                error = 'BDF did not return every requested time'
                return
            end if
            if (any(result(:,1) /= times)) then
                error = 'BDF returned unexpected output times'
                return
            end if
        end if
        if (.not. all(ieee_is_finite(result))) then
            error = 'BDF returned nonfinite solution data'
            return
        end if
        if (any(result(2:,1) <= result(:size(result,1)-1,1))) then
            error = 'BDF returned non-increasing output times'
            return
        end if
        if (result(1,1) /= times(1) .or. &
            abs(result(size(result,1),1)-times(size(times))) > &
            64d0*epsilon(1d0)*max(1d0,abs(times(size(times))))) then
            error = 'BDF did not return the full integration interval'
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
        real(real64), allocatable :: full(:), force(:), reduced(:)
        type(csr_matrix) :: matrix
        character(:), allocatable :: error
        logical :: retry

        status = ode_callback_error()
        if (.not. present(args)) then
            status%error_flag = callback_fatal
            return
        end if
        select type (args)
        type is (callback_argument)
            associate(ctx => args%context, p => args%context%problem, &
                c => args%context%constraints)
                call c%expand(q,full,error)
                if (len(error) == 0) then
                    if (allocated(p%nonlinear)) then
                        call assemble_nonlinear_diffusion_residual(p%model, &
                            p%nonlinear,p%source,full,p%field_name,time,force, &
                            error,p%neumann,p%robin,p%boundary_degree, &
                            p%volume_degree,retry)
                        if (len(error) /= 0) then
                            call set_failure(ctx,error,status,retry)
                            return
                        end if
                        force = -force
                    else
                        call assemble_linear(p,time,matrix,force,error)
                        if (len(error) == 0) force = force-matmul(matrix,full)
                    end if
                end if
                if (len(error) == 0) call c%reduce_vector(force,reduced,error)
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
            associate(ctx => args%context, p => args%context%problem, &
                c => args%context%constraints)
                retry = .false.
                call c%expand(q,full,error)
                if (len(error) == 0) then
                    if (allocated(p%nonlinear)) then
                        call assemble_nonlinear_diffusion(p%model,p%nonlinear, &
                            p%source,full,p%field_name,time,matrix,unused, &
                            error,p%neumann,p%robin,p%boundary_degree, &
                            p%volume_degree,retry)
                    else
                        call assemble_linear(p,time,matrix,unused,error)
                    end if
                end if
                if (len(error) == 0) call c%reduce_matrix(matrix,jac,error)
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
        !! Assemble the consistent reduced capacity matrix at the current time.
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
        type(csr_matrix) :: matrix
        character(:), allocatable :: error

        status = ode_callback_error()
        if (.not. present(args)) then
            status%error_flag = callback_fatal
            return
        end if
        select type (args)
        type is (callback_argument)
            associate(ctx => args%context, p => args%context%problem, &
                c => args%context%constraints)
                call assemble_diffusion_capacity(p%model,p%capacity,time, &
                    matrix,error,p%volume_degree)
                if (len(error) == 0) call c%reduce_matrix(matrix,mass,error)
                if (len(error) /= 0) &
                    call set_failure(ctx,error,status,.false.)
            end associate
        class default
            status%error_flag = callback_fatal
        end select
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assemble_linear(p, time, matrix, rhs, error)
        !! Assemble the chosen state-independent diffusion operator.
        type(transient_diffusion_problem), intent(in) :: p
            !! Validated problem data.
        real(real64), intent(in) :: time
            !! Evaluation time.
        type(csr_matrix), intent(out) :: matrix
            !! Full diffusion matrix on success.
        real(real64), allocatable, intent(out), dimension(:) :: rhs
            !! Full source and natural-load vector on success.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.

        if (allocated(p%conductivity)) then
            call assemble_diffusion_with_fields(p%model,p%conductivity, &
                p%source,p%field_name,time,matrix,rhs,error,p%neumann, &
                p%robin,p%boundary_degree,p%volume_degree)
        else if (allocated(p%tensor)) then
            call assemble_diffusion_with_tensor(p%model,p%tensor,p%source, &
                p%field_name,time,matrix,rhs,error,p%neumann,p%robin, &
                p%boundary_degree,p%volume_degree)
        else
            call assemble_diffusion_with_tensor_3d(p%model,p%tensor_3d, &
                p%source,p%field_name,time,matrix,rhs,error,p%neumann, &
                p%robin,p%boundary_degree,p%volume_degree)
        end if
    end subroutine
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
