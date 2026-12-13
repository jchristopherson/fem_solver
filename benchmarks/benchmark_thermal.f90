! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program benchmark_thermal
    !! Benchmark a manufactured 3D quadratic solid heat-conduction problem.
    use iso_fortran_env, only : real64
    use linalg_sparse, only : csr_matrix
    use fem_kernel, only : constraint_manager, csr_gmres_solver, &
        iterative_solver_info, cell_hexahedron20
    use fem_physics, only : thermal_problem, diffusion_report, &
        constant_diffusion_data, assemble_thermal_conduction, report_diffusion
    use fem_application, only : solve_constrained_linear_system
    use benchmark_common
    implicit none
    type(thermal_problem) :: problem
    type(diffusion_report) :: report
    type(constraint_manager) :: constraints
    type(csr_gmres_solver) :: solver
    type(iterative_solver_info) :: info
    type(csr_matrix) :: matrix
    real(real64), allocatable :: rhs(:), temperature(:), values(:)
    logical, allocatable :: mask(:)
    real(real64) :: t, assembly, solve, recovery, temperature_error, flux_error
    character(:), allocatable :: error
    integer :: n

    n = benchmark_size(4)
    call make_grid(problem%model,n,n,n,cell_hexahedron20)
    problem%field_name = 'temperature'
    allocate(problem%conductivity,source=constant_diffusion_data(1d0))
    allocate(problem%source,source=constant_diffusion_data(-2d0))
    mask = problem%model%coordinates(1,:) == 0d0 .or. &
        problem%model%coordinates(1,:) == 1d0
    values = problem%model%coordinates(1,:)**2
    call fixed_constraints(mask,values,constraints)
    solver%relative_tolerance = 1d-10
    solver%max_matvecs = 5000
    solver%use_ilut = .true.
    call print_header('thermal',n,size(problem%model%node_ids), &
        size(problem%model%cell_ids))
    t = timestamp()
    call assemble_thermal_conduction(problem,0d0,matrix,rhs,error)
    call check(error)
    assembly = timestamp()-t
    t = timestamp()
    call solve_constrained_linear_system(matrix,rhs,constraints,solver, &
        temperature,info,error)
    call check(error)
    solve = timestamp()-t
    t = timestamp()
    call report_diffusion(problem%model,problem%source,temperature, &
        problem%field_name,0d0,[integer ::],report,error, &
        conductivity=problem%conductivity)
    call check(error)
    recovery = timestamp()-t
    temperature_error = maxval(abs(temperature-values))
    flux_error = max(maxval(abs(report%fluxes(1,:)+ &
        2d0*report%positions(1,:))),maxval(abs(report%fluxes(2:3,:))))
    call require(temperature_error < 1d-7 .and. flux_error < 1d-6, &
        'Thermal benchmark failed manufactured solution check')
    call print_time('assembly_including_finalize',assembly)
    call print_time('constraint_and_solve',solve)
    call print_time('recovery_including_reassembly',recovery)
    write(*,'(a,i0)') 'nnz=',size(matrix%values)
    write(*,'(a,i0)') 'matvecs=',info%matvecs
    write(*,'(a,es16.8)') 'max_temperature_error=',temperature_error
    write(*,'(a,es16.8)') 'max_flux_error=',flux_error
end program
