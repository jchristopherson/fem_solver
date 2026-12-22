! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module thermal_integrator_loads
    !! Heat sources for the integrator comparison.
    use iso_fortran_env, only : real64, int64
    use fem_physics, only : scalar_diffusion_data
    implicit none

    integer, parameter :: load_none = 1
        !! No source.
    integer, parameter :: load_smooth = 2
        !! Source that varies smoothly with time.
    integer, parameter :: load_pulses = 3
        !! Source that is switched on and off.

    type, extends(scalar_diffusion_data) :: time_source
        !! Spatially uniform heat source.
        integer :: load = load_none
            !! One of the LOAD_* cases.
    contains
        procedure :: evaluate => evaluate_source
    end type
contains
! ------------------------------------------------------------------------------
    subroutine evaluate_source(this, position, time, cell_index, cell_id, &
        value, error)
        !! Evaluate the source at one time.
        class(time_source), intent(in) :: this
            !! Source definition.
        real(real64), intent(in) :: position(3)
            !! Physical position, unused.
        real(real64), intent(in) :: time
            !! Evaluation time.
        integer, intent(in) :: cell_index
            !! Mesh cell position, unused.
        integer(int64), intent(in) :: cell_id
            !! External cell identifier, unused.
        real(real64), intent(out) :: value
            !! Heat source per unit volume.
        character(:), allocatable, intent(out) :: error
            !! Always empty.

        error = ''
        value = 0d0
        select case (this%load)
        case (load_smooth)
            value = 10d0*sin(60d0*time)
        case (load_pulses)
            if ((time >= 0.025d0 .and. time < 0.045d0) .or. &
                time >= 0.075d0) value = 20d0
        end select
    end subroutine
end module

program benchmark_thermal_integrators
    !! Compare BDF and Rosenbrock integration of transient heat conduction.
    !!
    !! Both use the direct linear solver. Errors are measured against a BDF
    !! solution with a tight tolerance, so they exclude the mesh error.
    use iso_fortran_env, only : real64
    use diffeq, only : ode_integrator, ode_results, bdf, rosenbrock
    use fem_kernel, only : constraint_manager, cell_hexahedron20, &
        use_direct_ode_solver
    use fem_physics, only : thermal_problem, solve_transient_thermal, &
        constant_diffusion_data
    use thermal_integrator_loads
    use benchmark_common
    implicit none
    type(thermal_problem) :: problem
    type(constraint_manager) :: constraints
    real(real64), allocatable :: initial(:), reference(:,:)
    logical, allocatable :: mask(:)
    real(real64) :: tolerance
    character(6), parameter :: names(3) = ['decay ','smooth','pulses']
    integer :: n, load, k

    n = benchmark_size(4)
    call make_grid(problem%model,n,n,n,cell_hexahedron20)
    problem%field_name = 'temperature'
    allocate(problem%conductivity,source=constant_diffusion_data(1d0))
    allocate(problem%capacity,source=constant_diffusion_data(1d0))
    mask = problem%model%coordinates(1,:) == 0d0 .or. &
        problem%model%coordinates(1,:) == 1d0
    initial = sin(acos(-1d0)*problem%model%coordinates(1,:))
    where (mask) initial = 0d0
    call fixed_constraints(mask,spread(0d0,1,size(mask)),constraints)
    call print_header('thermal_integrators',n,size(problem%model%node_ids), &
        size(problem%model%cell_ids))
    write(*,'(a,i0)') 'free_equations=',constraints%free_size()
    write(*,'(a)') 'load,tolerance,integrator,seconds,max_error,steps,'// &
        'failed_steps,function_evaluations,jacobian_evaluations'
    do load = load_none, load_pulses
        if (allocated(problem%source)) deallocate(problem%source)
        allocate(problem%source,source=time_source(load))
        problem%constant_load = load == load_none
        if (allocated(reference)) deallocate(reference)
        call run('bdf',1d-10,.false.)
        do k = 3, 6
            tolerance = 10d0**(-k)
            call run('bdf',tolerance,.true.)
            call run('rosenbrock',tolerance,.true.)
        end do
    end do
contains
! ------------------------------------------------------------------------------
    subroutine run(method, tolerance, report)
        !! Integrate once, storing the reference or reporting the result.
        character(*), intent(in) :: method
            !! Integrator, bdf or rosenbrock.
        real(real64), intent(in) :: tolerance
            !! Relative tolerance; the absolute tolerance is a tenth of it.
        logical, intent(in) :: report
            !! False to keep the solution as the reference.
        class(ode_integrator), allocatable :: integrator
        type(ode_results) :: results
        real(real64), allocatable :: times(:), temperatures(:,:)
        character(:), allocatable :: error
        real(real64) :: t, elapsed, largest
        integer :: i

        if (method == 'bdf') then
            allocate(bdf :: integrator)
        else
            allocate(rosenbrock :: integrator)
        end if
        select type (integrator)
        type is (bdf)
            call use_direct_ode_solver(integrator)
        type is (rosenbrock)
            call use_direct_ode_solver(integrator)
        end select
        call integrator%set_relative_tolerance(tolerance)
        call integrator%set_absolute_tolerance(0.1d0*tolerance)
        t = timestamp()
        call solve_transient_thermal(problem,constraints, &
            [(0.01d0*i,i=0,10)],initial,integrator,times,temperatures,error)
        elapsed = timestamp()-t
        call check(error)
        if (.not. report) then
            call move_alloc(temperatures,reference)
            return
        end if
        largest = maxval(abs(temperatures-reference))
        results = integrator%get_ode_results()
        associate(s => results%statistics)
            write(*,'(2a,es8.1,3a,f0.3,a,es10.2,4(a,i0))') &
                trim(names(load)),',',tolerance,',',method,',',elapsed,',', &
                largest,',',s%successful_steps,',',s%failed_steps,',', &
                s%function_evaluations,',',s%jacobian_evaluations
        end associate
        call require(largest < 20d0*tolerance, &
            'Thermal integrator error is far above its tolerance')
    end subroutine
end program
