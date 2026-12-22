! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program benchmark_transient_thermal
    !! Benchmark the decay of a temperature field in a quadratic solid.
    use iso_fortran_env, only : real64
    use diffeq, only : bdf, ode_results
    use fem_kernel, only : constraint_manager, cell_hexahedron20, &
        use_direct_ode_solver
    use fem_physics, only : thermal_problem, solve_transient_thermal, &
        constant_diffusion_data
    use benchmark_common
    implicit none
    type(thermal_problem) :: problem
    type(constraint_manager) :: constraints
    real(real64), allocatable :: initial(:)
    logical, allocatable :: mask(:)
    real(real64) :: pi
    real(real64), parameter :: final_time = 0.1d0
    integer :: n

    ! The unit cube has faces X=0 and X=1 held at zero and all others
    ! insulated, so sin(pi*x) decays at the rate pi**2.
    n = benchmark_size(4)
    pi = acos(-1d0)
    call make_grid(problem%model,n,n,n,cell_hexahedron20)
    problem%field_name = 'temperature'
    allocate(problem%conductivity,source=constant_diffusion_data(1d0))
    allocate(problem%capacity,source=constant_diffusion_data(1d0))
    allocate(problem%source,source=constant_diffusion_data(0d0))
    mask = problem%model%coordinates(1,:) == 0d0 .or. &
        problem%model%coordinates(1,:) == 1d0
    initial = sin(pi*problem%model%coordinates(1,:))
    where (mask) initial = 0d0
    call fixed_constraints(mask,spread(0d0,1,size(mask)),constraints)
    call print_header('transient_thermal',n,size(problem%model%node_ids), &
        size(problem%model%cell_ids))
    write(*,'(a,i0)') 'free_equations=',constraints%free_size()

    call run('default',.false.)
    call run('direct',.true.)
contains
! ------------------------------------------------------------------------------
    subroutine run(label, direct)
        !! Integrate with one linear solver and check the solution.
        character(*), intent(in) :: label
            !! Name of the linear solver in the output.
        logical, intent(in) :: direct
            !! True to use the direct solver, false for DIFFEQ's own choice.
        type(bdf) :: integrator
        type(ode_results) :: results
        real(real64), allocatable :: times(:), temperatures(:,:)
        character(:), allocatable :: error
        real(real64) :: t, elapsed, final_error

        call integrator%set_relative_tolerance(1d-6)
        call integrator%set_absolute_tolerance(1d-8)
        if (direct) call use_direct_ode_solver(integrator)
        t = timestamp()
        call solve_transient_thermal(problem,constraints, &
            [0d0,0.5d0*final_time,final_time],initial,integrator,times, &
            temperatures,error)
        elapsed = timestamp()-t
        call check(error)
        final_error = maxval(abs(temperatures(:,size(times))- &
            initial*exp(-pi**2*final_time)))
        call print_time(label//'_integration',elapsed)
        results = integrator%get_ode_results()
        associate(s => results%statistics)
            write(*,'(2a,i0)') label,'_steps=',s%successful_steps
            write(*,'(2a,i0)') label,'_failed_steps=',s%failed_steps
            write(*,'(2a,i0)') label,'_function_evaluations=', &
                s%function_evaluations
            write(*,'(2a,i0)') label,'_jacobian_evaluations=', &
                s%jacobian_evaluations
            write(*,'(2a,i0)') label,'_matrix_factorizations=', &
                s%matrix_factorizations
        end associate
        write(*,'(2a,es16.8)') label,'_max_temperature_error=',final_error
        call require(final_error < 2d-2, 'Transient thermal benchmark '// &
            'failed analytical solution check')
    end subroutine
end program
