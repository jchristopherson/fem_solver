! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module transient_test_data
    !! Time-dependent and nonlinear data for transient tests.
    use iso_fortran_env, only : real64, int64
    use fem_physics, only : scalar_diffusion_data, nonlinear_diffusion_data
    implicit none
    integer :: evaluations = 0
        !! Number of COUNTED_DATA evaluations since the last reset.
    type, extends(scalar_diffusion_data) :: counted_data
        !! Coefficient base+rate*t that counts its evaluations.
        real(real64) :: base = 1d0
            !! Value at time zero.
        real(real64) :: rate = 0d0
            !! Rate of change with time.
    contains
        procedure :: evaluate => eval_counted
    end type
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
    subroutine eval_counted(this,position,time,cell_index,cell_id,value,error)
        !! Evaluate and count a coefficient that is linear in time.
        class(counted_data), intent(in) :: this
            !! Coefficient definition.
        real(real64), intent(in) :: position(3)
            !! Physical evaluation position.
        real(real64), intent(in) :: time
            !! Evaluation time.
        integer, intent(in) :: cell_index
            !! Mesh cell position.
        integer(int64), intent(in) :: cell_id
            !! External cell identifier.
        real(real64), intent(out) :: value
            !! Coefficient value.
        character(:), allocatable, intent(out) :: error
            !! Empty success status.
        evaluations = evaluations+1
        value = this%base+this%rate*time
        error = ''
    end subroutine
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
    use diffeq, only : bdf, rosenbrock, runge_kutta_45
    use fem_kernel, only : mesh, constraint_manager, cell_quadrilateral, &
        cell_hexahedron, cell_line, constant_boundary_value, &
        use_direct_ode_solver
    use fem_physics, only : transient_diffusion_problem, &
        solve_transient_diffusion, constant_diffusion_data, &
        constant_tensor_diffusion_data, constant_tensor_diffusion_data_3d
    use transient_test_data, only : variable_capacity, state_conductivity, &
        counted_data, evaluations
    implicit none

    call test_decay(.false.)
    call test_decay(.true.)
    call test_nonlinear()
    call test_natural_flux()
    call test_operator_reuse()
    call test_varying_operators()
    call test_rosenbrock()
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

    subroutine test_operator_reuse()
        !! Declared constant data is assembled once and gives equal results.
        type(transient_diffusion_problem) :: problem
        type(constraint_manager) :: constraints
        real(real64), allocatable :: reference(:,:), values(:,:)
        integer :: single, which

        call make_decay_problem(problem,constraints)
        allocate(problem%capacity,source=constant_diffusion_data(1d0))
        allocate(problem%conductivity,source=constant_diffusion_data(1d0))
        allocate(problem%source,source=constant_diffusion_data(0.5d0))
        call integrate(problem,constraints,.false.,reference)
        do which = 1, 3
            ! Count one coefficient at a time.
            select case (which)
            case (1)
                deallocate(problem%capacity)
                allocate(problem%capacity,source=counted_data(1d0))
            case (2)
                deallocate(problem%capacity)
                allocate(problem%capacity,source=constant_diffusion_data(1d0))
                deallocate(problem%conductivity)
                allocate(problem%conductivity,source=counted_data(1d0))
            case (3)
                deallocate(problem%conductivity)
                allocate(problem%conductivity, &
                    source=constant_diffusion_data(1d0))
                deallocate(problem%source)
                allocate(problem%source,source=counted_data(0.5d0))
            end select
            problem%constant_capacity = .false.
            problem%constant_conductivity = .false.
            problem%constant_load = .false.
            evaluations = 0
            call integrate(problem,constraints,.false.,values)
            call require(evaluations > 40, 'undeclared data is reevaluated')
            call require(maxval(abs(values-reference)) < 1d-12, &
                'undeclared constant data gives equal results')
            problem%constant_capacity = which == 1
            problem%constant_conductivity = which == 2
            problem%constant_load = which == 3
            evaluations = 0
            call integrate(problem,constraints,.false.,values)
            single = evaluations
            call require(single > 0 .and. single <= 16, &
                'declared constant data is evaluated once per point')
            call require(maxval(abs(values-reference)) < 1d-12, &
                'declared constant data gives equal results')
        end do
        call integrate(problem,constraints,.true.,values)
        call require(maxval(abs(values-reference)) < 1d-6, &
            'direct solver gives equal results')
    end subroutine

    subroutine test_varying_operators()
        !! Each time-dependent coefficient is refreshed beside constant ones.
        !!
        !! With u=0.4+v at the free node, the unit square gives
        !! (1/9)*dv/dt = -(2/3)*k*v+f/4.
        type(transient_diffusion_problem) :: problem
        type(constraint_manager) :: constraints
        real(real64), allocatable :: values(:,:)
        real(real64) :: exact
        logical :: direct
        integer :: i

        do i = 1, 2
            direct = i == 2
            call make_decay_problem(problem,constraints)
            allocate(problem%capacity,source=constant_diffusion_data(1d0))
            allocate(problem%conductivity,source=counted_data(1d0,2d0))
            allocate(problem%source,source=constant_diffusion_data(0d0))
            call integrate(problem,constraints,direct,values)
            exact = 0.4d0+exp(-6d0*(0.2d0+0.2d0**2))
            call require(abs(values(1,3)-exact) < 3d-5, &
                'conductivity is reevaluated over time')
            deallocate(problem%conductivity,problem%source)
            allocate(problem%conductivity,source=constant_diffusion_data(1d0))
            allocate(problem%source,source=counted_data(0d0,8d0))
            call integrate(problem,constraints,direct,values)
            ! dv/dt = -6*v+18*t with v(0)=1.
            exact = 0.4d0+3d0*0.2d0-0.5d0+1.5d0*exp(-1.2d0)
            call require(abs(values(1,3)-exact) < 3d-5, &
                'source is reevaluated over time')
        end do
    end subroutine

    subroutine test_rosenbrock()
        !! Rosenbrock integrates varying loads and nonlinear conductivity, and
        !! is rejected when the capacity may vary.
        type(transient_diffusion_problem) :: problem
        type(constraint_manager) :: constraints
        type(rosenbrock) :: solver
        type(runge_kutta_45) :: explicit
        real(real64), allocatable :: times(:), values(:,:)
        real(real64) :: exact
        real(real64), parameter :: initial(4) = [1.4d0,0.4d0,0.4d0,0.4d0]
        real(real64), parameter :: grid(3) = [0d0,0.1d0,0.2d0]
        character(:), allocatable :: error
        integer :: i

        call solver%set_absolute_tolerance(1d-9)
        call solver%set_relative_tolerance(1d-8)
        do i = 1, 2
            if (i == 2) call use_direct_ode_solver(solver)
            call make_decay_problem(problem,constraints)
            allocate(problem%capacity,source=constant_diffusion_data(1d0))
            allocate(problem%conductivity,source=counted_data(1d0,2d0))
            allocate(problem%source,source=constant_diffusion_data(0d0))
            call solve_transient_diffusion(problem,constraints,grid,initial, &
                solver,times,values,error)
            call require(error == '', 'Rosenbrock conductivity: '//error)
            exact = 0.4d0+exp(-6d0*(0.2d0+0.2d0**2))
            call require(abs(values(1,3)-exact) < 1d-6, &
                'Rosenbrock follows a varying conductivity')
            deallocate(problem%conductivity,problem%source)
            allocate(problem%conductivity,source=constant_diffusion_data(1d0))
            allocate(problem%source,source=counted_data(0d0,8d0))
            call solve_transient_diffusion(problem,constraints, &
                [0d0,0.2d0],initial,solver,times,values,error)
            call require(error == '', 'Rosenbrock source: '//error)
            exact = 0.4d0+3d0*0.2d0-0.5d0+1.5d0*exp(-1.2d0)
            call require(size(times) > 2 .and. &
                abs(values(1,size(times))-exact) < 1d-6, &
                'Rosenbrock follows a varying source')
            deallocate(problem%conductivity,problem%source)
            allocate(state_conductivity :: problem%nonlinear)
            allocate(problem%source,source=constant_diffusion_data(0d0))
            call constraints%initialize_relations(4,[2,3,4],spread(0d0,1,3), &
                [1,1,1,1],[integer ::],[real(real64) ::],error)
            call require(error == '', 'Rosenbrock nonlinear constraints')
            call solve_transient_diffusion(problem,constraints, &
                [0d0,0.05d0,0.1d0],[1d0,0d0,0d0,0d0],solver,times,values, &
                error)
            call require(error == '', 'Rosenbrock nonlinear: '//error)
            exact = 12d0*exp(-1.2d0)/(12d0+2.25d0*(1d0-exp(-1.2d0)))
            call require(abs(values(1,3)-exact) < 1d-6, &
                'Rosenbrock nonlinear decay')
        end do

        call make_decay_problem(problem,constraints)
        allocate(problem%capacity,source=counted_data(1d0))
        allocate(problem%conductivity,source=constant_diffusion_data(1d0))
        allocate(problem%source,source=constant_diffusion_data(0d0))
        call solve_transient_diffusion(problem,constraints,grid,initial, &
            solver,times,values,error)
        call require(index(error,'constant_capacity') > 0 .and. &
            .not. allocated(values), 'Rosenbrock rejects a varying capacity')
        problem%constant_capacity = .true.
        call solve_transient_diffusion(problem,constraints,grid,initial, &
            solver,times,values,error)
        call require(error == '', 'Rosenbrock declared capacity: '//error)
        call require(abs(values(1,3)-0.4d0-exp(-1.2d0)) < 1d-6, &
            'Rosenbrock accepts a capacity declared constant')
        call solve_transient_diffusion(problem,constraints,grid,initial, &
            explicit,times,values,error)
        call require(index(error,'BDF or Rosenbrock') > 0, &
            'reject other integrators')
    end subroutine

    subroutine make_decay_problem(problem, constraints)
        !! Build a unit square with one free node and no coefficients.
        type(transient_diffusion_problem), intent(out) :: problem
            !! Problem without capacity, conductivity, or source.
        type(constraint_manager), intent(out) :: constraints
            !! Constraints holding nodes 2 to 4 at 0.4.
        character(:), allocatable :: error

        call make_mesh(problem%model,.false.)
        problem%field_name = 'u'
        call constraints%initialize_relations(4,[2,3,4],spread(0.4d0,1,3), &
            [1,1,1,1],[integer ::],[real(real64) ::],error)
        call require(error == '', 'initialize decay constraints')
    end subroutine

    subroutine integrate(problem, constraints, direct, values)
        !! Integrate the one-free-node problem to t=0.2 from u=1.4.
        type(transient_diffusion_problem), intent(in) :: problem
            !! Complete problem.
        type(constraint_manager), intent(in) :: constraints
            !! Prescribed values.
        logical, intent(in) :: direct
            !! True to use the direct linear solver.
        real(real64), allocatable, intent(out) :: values(:,:)
            !! Nodal values at three output times.
        type(bdf) :: solver
        real(real64), allocatable :: times(:)
        character(:), allocatable :: error

        call solver%set_absolute_tolerance(1d-9)
        call solver%set_relative_tolerance(1d-8)
        if (direct) call use_direct_ode_solver(solver)
        call solve_transient_diffusion(problem,constraints, &
            [0d0,0.1d0,0.2d0],[1.4d0,0.4d0,0.4d0,0.4d0],solver,times, &
            values,error)
        call require(error == '', 'one-node integration: '//error)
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
