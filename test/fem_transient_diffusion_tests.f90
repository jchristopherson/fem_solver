! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module transient_test_data
    !! Time-dependent and nonlinear data for transient tests.
    use iso_fortran_env, only : real64, int64
    use fem_physics, only : scalar_diffusion_data, nonlinear_diffusion_data
    implicit none
    type, extends(scalar_diffusion_data) :: variable_capacity
        !! Capacity 1+t, with an optional callback failure.
        logical :: fail = .false.
            !! Fail at every evaluation when set.
        real(real64) :: fail_after = huge(1d0)
            !! Also fail after this evaluation time.
    contains
        procedure :: evaluate => eval_capacity
    end type
    type, extends(nonlinear_diffusion_data) :: state_conductivity
        !! Conductivity 2+u.
    contains
        procedure :: evaluate => eval_conductivity
    end type
contains
    subroutine eval_capacity(this,position,time,cell_index,cell_id,value,error)
        !! Evaluate the time-dependent capacity or a requested failure.
        class(variable_capacity), intent(in) :: this
            !! Test controls.
        real(real64), intent(in) :: position(3)
            !! Physical evaluation position.
        real(real64), intent(in) :: time
            !! Evaluation time.
        integer, intent(in) :: cell_index
            !! Mesh cell position.
        integer(int64), intent(in) :: cell_id
            !! External cell identifier.
        real(real64), intent(out) :: value
            !! Capacity on success.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        value = 1d0+time
        error = ''
        if (this%fail .or. time > this%fail_after) &
            error = 'Capacity callback failure'
    end subroutine
    subroutine eval_conductivity(this,position,time,cell_index,cell_id,state, &
        value,derivative,error)
        !! Evaluate a linear state-dependent conductivity.
        class(state_conductivity), intent(in) :: this
            !! Test data.
        real(real64), intent(in) :: position(3)
            !! Physical evaluation position.
        real(real64), intent(in) :: time
            !! Evaluation time.
        real(real64), intent(in) :: state
            !! Interpolated state.
        integer, intent(in) :: cell_index
            !! Mesh cell position.
        integer(int64), intent(in) :: cell_id
            !! External cell identifier.
        real(real64), intent(out) :: value
            !! Evaluated conductivity.
        real(real64), intent(out) :: derivative
            !! Conductivity derivative with respect to state.
        character(:), allocatable, intent(out) :: error
            !! Empty success status.
        value = 2d0+state
        derivative = 1d0
        error = ''
    end subroutine
end module

program fem_transient_diffusion_tests
    !! Verify transient diffusion integration and callback behavior.
    use iso_fortran_env, only : real64, int64
    use diffeq, only : bdf
    use fem_kernel, only : mesh, constraint_manager, cell_quadrilateral, &
        cell_hexahedron, cell_line, constant_boundary_value
    use fem_physics, only : transient_diffusion_problem, &
        solve_transient_diffusion, constant_diffusion_data, &
        constant_tensor_diffusion_data, constant_tensor_diffusion_data_3d
    use transient_test_data, only : variable_capacity, state_conductivity
    implicit none

    call test_decay(.false.)
    call test_decay(.true.)
    call test_nonlinear()
    call test_natural_flux()
contains
    subroutine test_decay(solid)
        !! Compare a one-free-node FE system with its exact exponential decay.
        logical, intent(in) :: solid
            !! True for the unit cube; false for the unit square.
        type(transient_diffusion_problem) :: problem
        type(constraint_manager) :: constraints
        type(bdf) :: solver
        real(real64), allocatable :: initial(:), times(:), values(:,:)
        real(real64) :: rate, exact
        integer, allocatable :: slaves(:)
        integer :: n, i
        character(:), allocatable :: error

        call make_mesh(problem%model,solid)
        n = size(problem%model%node_ids)
        allocate(initial(n),slaves(n-1))
        initial = 0.4d0
        initial(1) = 1.4d0
        slaves = [(i,i=2,n)]
        call constraints%initialize_relations(n,slaves,spread(0.4d0,1,n-1), &
            spread(1,1,n),[integer ::],[real(real64) ::],error)
        call require(error == '', 'initialize constraints: '//error)
        allocate(problem%capacity,source=constant_diffusion_data(1d0))
        allocate(problem%source,source=constant_diffusion_data(0d0))
        allocate(problem%conductivity,source=constant_diffusion_data(1d0))
        problem%field_name = 'u'
        call solver%set_absolute_tolerance(1d-9)
        call solver%set_relative_tolerance(1d-8)
        call solve_transient_diffusion(problem,constraints, &
            [0d0,0.05d0,0.2d0],initial,solver,times,values,error)
        call require(error == '', 'decay integration: '//error)
        rate = 6d0
        if (solid) rate = 9d0
        call require(size(times) == 3 .and. size(values,1) == n .and. &
            size(values,2) == 3, 'requested time output shape')
        call require(all(times == [0d0,0.05d0,0.2d0]), &
            'return the exact requested time grid')
        do i = 1, size(times)
            exact = 0.4d0+exp(-rate*times(i))
            call require(abs(values(1,i)-exact) < 3d-5, &
                'analytical finite-element decay')
            call require(maxval(abs(values(2:,i)-0.4d0)) < 1d-14, &
                'prescribed values remain fixed')
        end do
        call solve_transient_diffusion(problem,constraints,[0d0,0.2d0], &
            initial,solver,times,values,error)
        call require(error == '' .and. size(times) > 2 .and. &
            abs(times(size(times))-0.2d0) < 1d-14, &
            'two-point interval returns accepted integration steps')
        call solve_transient_diffusion(problem,constraints,[0d0,0d0], &
            initial,solver,times,values,error)
        call require(len(error) > 0 .and. .not. allocated(times) .and. &
            .not. solver%get_integration_successful(), &
            'invalid grid clears earlier integration success')
        deallocate(problem%conductivity)
        if (solid) then
            allocate(problem%tensor_3d,source= &
                constant_tensor_diffusion_data_3d(reshape([1d0,0d0,0d0, &
                0d0,1d0,0d0,0d0,0d0,1d0],[3,3])))
        else
            allocate(problem%tensor,source=constant_tensor_diffusion_data( &
                reshape([1d0,0d0,0d0,1d0],[2,2])))
        end if
        call solve_transient_diffusion(problem,constraints, &
            [0d0,0.1d0,0.2d0],initial,solver,times,values,error)
        call require(error == '', 'tensor diffusion integration: '//error)
        call require(abs(values(1,3)-(0.4d0+exp(-0.2d0*rate))) < 3d-5, &
            'tensor conductivity produces analytical decay')
        deallocate(problem%capacity)
        allocate(variable_capacity :: problem%capacity)
        call solve_transient_diffusion(problem,constraints, &
            [0d0,0.1d0,0.2d0],initial,solver,times,values,error)
        call require(error == '', 'variable capacity integration: '//error)
        exact = 0.4d0+(1d0+0.2d0)**(-rate)
        call require(abs(values(1,3)-exact) < 3d-5, &
            'capacity is reevaluated over time')
        select type (capacity => problem%capacity)
        type is (variable_capacity)
            capacity%fail = .true.
        end select
        call solve_transient_diffusion(problem,constraints,[0d0,0.2d0], &
            initial,solver,times,values,error)
        call require(index(error,'Capacity callback failure') > 0 .and. &
            .not. allocated(times) .and. .not. allocated(values), &
            'capacity failure propagates without partial results')
        select type (capacity => problem%capacity)
        type is (variable_capacity)
            capacity%fail = .false.
            capacity%fail_after = 0.02d0
        end select
        call solve_transient_diffusion(problem,constraints,[0d0,0.2d0], &
            initial,solver,times,values,error)
        call require(index(error,'Capacity callback failure') > 0 .and. &
            .not. allocated(values), 'late callback failure has no results')
        select type (capacity => problem%capacity)
        type is (variable_capacity)
            capacity%fail_after = huge(1d0)
        end select
        call solver%set_step_limit(0)
        call solve_transient_diffusion(problem,constraints,[0d0,0.2d0], &
            initial,solver,times,values,error)
        call require(index(error,'status 10007') > 0 .and. &
            .not. solver%get_integration_successful() .and. &
            .not. allocated(values), 'propagate BDF step-limit failure')
        call solver%set_step_limit(1000000)
        initial(2) = 1d0
        call solve_transient_diffusion(problem,constraints,[0d0,0.2d0], &
            initial,solver,times,values,error)
        call require(index(error,'does not satisfy') > 0, &
            'reject inconsistent initial constraints')
    end subroutine

    subroutine test_nonlinear()
        !! A uniform source yields u=t despite state-dependent conductivity.
        type(transient_diffusion_problem) :: problem
        type(constraint_manager) :: constraints
        type(constraint_manager) :: fixed
        type(bdf) :: solver
        real(real64), allocatable :: times(:), values(:,:)
        real(real64) :: exact
        character(:), allocatable :: error

        call make_mesh(problem%model,.false.)
        call constraints%initialize_relations(4,[2],[0d0], &
            [1,2],[1],[1d0],error)
        call require(error == '', 'initialize multipoint constraints')
        allocate(problem%capacity,source=constant_diffusion_data(1d0))
        allocate(problem%source,source=constant_diffusion_data(1d0))
        allocate(state_conductivity :: problem%nonlinear)
        problem%field_name = 'u'
        call solver%set_absolute_tolerance(1d-9)
        call solver%set_relative_tolerance(1d-8)
        call solve_transient_diffusion(problem,constraints, &
            [0d0,0.05d0,0.1d0],spread(0d0,1,4),solver,times,values,error)
        call require(error == '', 'nonlinear integration: '//error)
        call require(maxval(abs(values(:,3)-0.1d0)) < 3d-5, &
            'uniform nonlinear source solution')
        call solve_transient_diffusion(problem,constraints, &
            [0d0,0.1d0],spread(-3d0,1,4),solver,times,values,error)
        call require(index(error,'recoverable callback error') > 0 .and. &
            .not. allocated(values), 'propagate retryable conductivity error')
        call fixed%initialize_relations(4,[2,3,4],[0d0,0d0,0d0], &
            [1,1,1,1],[integer ::],[real(real64) ::],error)
        call require(error == '', 'initialize nonlinear constraints')
        deallocate(problem%source)
        allocate(problem%source,source=constant_diffusion_data(0d0))
        call solve_transient_diffusion(problem,fixed, &
            [0d0,0.05d0,0.1d0],[1d0,0d0,0d0,0d0],solver, &
            times,values,error)
        call require(error == '', 'nonlinear decay: '//error)
        exact = 12d0*exp(-1.2d0)/(12d0+2.25d0*(1d0-exp(-1.2d0)))
        call require(abs(values(1,3)-exact) < 3d-5, &
            'nonlinear finite-element analytical decay')
    end subroutine

    subroutine test_natural_flux()
        !! Check integrated conservation with a prescribed boundary flux.
        type(transient_diffusion_problem) :: problem
        type(constraint_manager) :: constraints
        type(bdf) :: solver
        real(real64), allocatable :: times(:), values(:,:)
        character(:), allocatable :: error

        call make_mesh(problem%model,.false.)
        problem%model%cell_ids = [10_int64,20_int64]
        problem%model%cell_types = [cell_quadrilateral,cell_line]
        problem%model%offsets = [1,5,7]
        problem%model%connectivity = [1,2,3,4,2,3]
        problem%field_name = 'u'
        allocate(problem%capacity,source=constant_diffusion_data(1d0))
        allocate(problem%source,source=constant_diffusion_data(0d0))
        allocate(problem%conductivity,source=constant_diffusion_data(1d0))
        allocate(problem%neumann(1))
        problem%neumann(1)%field_name = 'u'
        problem%neumann(1)%target_ids = [20_int64]
        problem%neumann(1)%flux = constant_boundary_value(2d0)
        call constraints%initialize_relations(4,[integer ::], &
            [real(real64) ::],[1],[integer ::],[real(real64) ::],error)
        call require(error == '', 'initialize Neumann constraints')
        call solver%set_absolute_tolerance(1d-9)
        call solver%set_relative_tolerance(1d-8)
        call solve_transient_diffusion(problem,constraints, &
            [0d0,0.05d0,0.1d0],spread(0d0,1,4),solver,times,values,error)
        call require(error == '', 'natural flux integration: '//error)
        call require(abs(sum(values(:,3))/4d0-0.2d0) < 3d-5, &
            'transient flux conserves integrated capacity')
    end subroutine

    subroutine make_mesh(model, solid)
        !! Construct one unit square or cube.
        type(mesh), intent(out) :: model
            !! One-cell model.
        logical, intent(in) :: solid
            !! True for the unit cube.
        integer :: n, i
        if (solid) then
            n = 8
            model%coordinates = reshape([0d0,0d0,0d0, 1d0,0d0,0d0, &
                1d0,1d0,0d0, 0d0,1d0,0d0, 0d0,0d0,1d0, 1d0,0d0,1d0, &
                1d0,1d0,1d0, 0d0,1d0,1d0],[3,8])
            model%cell_types = [cell_hexahedron]
        else
            n = 4
            model%coordinates = reshape([0d0,0d0,0d0, 1d0,0d0,0d0, &
                1d0,1d0,0d0, 0d0,1d0,0d0],[3,4])
            model%cell_types = [cell_quadrilateral]
        end if
        model%node_ids = [(int(i,int64),i=1,n)]
        model%cell_ids = [10_int64]
        model%offsets = [1,n+1]
        model%connectivity = [(i,i=1,n)]
    end subroutine

    subroutine require(condition, message)
        !! Stop on a failed assertion.
        logical, intent(in) :: condition
            !! Expected true condition.
        character(*), intent(in) :: message
            !! Failure description.
        if (.not. condition) then
            write(*,'(a)') 'FAIL: '//message
            error stop 1
        end if
    end subroutine
end program
