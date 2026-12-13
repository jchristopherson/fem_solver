! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program benchmark_electrostatic
    !! Benchmark a planar parallel-plate dielectric on a structured Q4 grid.
    use iso_fortran_env, only : real64
    use linalg_sparse, only : csr_matrix
    use fem_kernel, only : constraint_manager, csr_gmres_solver, &
        iterative_solver_info, cell_quadrilateral
    use fem_physics, only : electrostatic_problem, electrostatic_field_report, &
        constant_diffusion_data, assemble_electrostatic_potential, &
        report_electrostatic_fields
    use fem_application, only : solve_constrained_linear_system
    use benchmark_common
    implicit none
    type(electrostatic_problem) :: problem
    type(electrostatic_field_report) :: report
    type(constraint_manager) :: constraints
    type(csr_gmres_solver) :: solver
    type(iterative_solver_info) :: info
    type(csr_matrix) :: matrix
    real(real64), allocatable :: rhs(:), potential(:), values(:)
    logical, allocatable :: mask(:)
    real(real64) :: t, assembly, solve, recovery, potential_error, field_error
    character(:), allocatable :: error
    integer :: n

    n = benchmark_size(24)
    call make_grid(problem%model,n,n,1,cell_quadrilateral)
    problem%field_name = 'potential'
    allocate(problem%permittivity,source=constant_diffusion_data(1d0))
    allocate(problem%charge_density,source=constant_diffusion_data(0d0))
    mask = problem%model%coordinates(1,:) == 0d0 .or. &
        problem%model%coordinates(1,:) == 1d0
    values = problem%model%coordinates(1,:)
    call fixed_constraints(mask,values,constraints)
    solver%relative_tolerance = 1d-10
    solver%max_matvecs = 5000
    solver%use_ilut = .true.
    call print_header('electrostatic',n,size(problem%model%node_ids), &
        size(problem%model%cell_ids))
    t = timestamp()
    call assemble_electrostatic_potential(problem,0d0,matrix,rhs,error)
    call check(error)
    assembly = timestamp()-t
    t = timestamp()
    call solve_constrained_linear_system(matrix,rhs,constraints,solver, &
        potential,info,error)
    call check(error)
    solve = timestamp()-t
    t = timestamp()
    call report_electrostatic_fields(problem,potential,0d0,report,error)
    call check(error)
    recovery = timestamp()-t
    potential_error = maxval(abs(potential-values))
    field_error = max(maxval(abs(report%electric_field(1,:)+1d0)), &
        maxval(abs(report%electric_field(2:3,:))))
    call require(potential_error < 1d-7 .and. field_error < 1d-6, &
        'Electrostatic benchmark failed analytical solution check')
    call print_time('assembly_including_finalize',assembly)
    call print_time('constraint_and_solve',solve)
    call print_time('recovery_including_reassembly',recovery)
    write(*,'(a,i0)') 'nnz=',size(matrix%values)
    write(*,'(a,i0)') 'matvecs=',info%matvecs
    write(*,'(a,es16.8)') 'max_potential_error=',potential_error
    write(*,'(a,es16.8)') 'max_field_error=',field_error
end program
