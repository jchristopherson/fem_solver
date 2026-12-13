! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program benchmark_mixed
    !! Benchmark a beam stiffener sharing nodes with a Q8 shell cantilever.
    use iso_fortran_env, only : real64
    use fem_kernel, only : constraint_manager, csr_gmres_solver, &
        iterative_solver_info, modal_options, modal_info, cell_quadrilateral8
    use fem_physics, only : beam_timoshenko
    use fem_application, only : beam_shell_model, beam_shell_dof_map, &
        initialize_beam_shell_dof_map, solve_beam_shell_static, &
        solve_beam_shell_modes, solve_shell_static
    use benchmark_common
    implicit none
    type(beam_shell_model) :: problem
    type(beam_shell_dof_map) :: map
    type(constraint_manager) :: constraints, shell_constraints
    type(csr_gmres_solver) :: solver
    type(iterative_solver_info) :: info
    type(modal_options) :: options
    type(modal_info) :: mode_info
    real(real64), allocatable :: loads(:), shell_loads(:), displacement(:), &
        shell_displacement(:), values(:), eigenvalues(:), modes(:,:)
    logical, allocatable :: mask(:)
    real(real64) :: t, map_time, static_time, modal_time, shell_time
    real(real64) :: compliance, shell_compliance
    integer :: n, i, j, node, nn, ntip
    character(:), allocatable :: error

    n = benchmark_size(12)
    call make_grid(problem%shell_mesh,n,1,1,cell_quadrilateral8)
    call make_beam(problem%beam_mesh,2*n)
    do i = 1, size(problem%beam_mesh%node_ids)
        node = 0
        do j = 1, size(problem%shell_mesh%node_ids)
            if (all(problem%beam_mesh%coordinates(:,i) == &
                problem%shell_mesh%coordinates(:,j))) then
                node = j
                exit
            end if
        end do
        call require(node /= 0,'Cannot match benchmark stiffener node')
        problem%beam_mesh%node_ids(i) = problem%shell_mesh%node_ids(node)
        problem%beam_mesh%coordinates(:,i) = &
            problem%shell_mesh%coordinates(:,node)
    end do
    allocate(problem%beam_sections(1))
    problem%beam_sections(1) = make_section()
    problem%beam_formulation = beam_timoshenko
    problem%beam_density = [1d0]
    nn = size(problem%shell_mesh%node_ids)
    problem%shell_directors = spread([0d0,0d0,1d0],2,nn)
    problem%shell_thickness = [0.1d0]
    allocate(problem%shell_materials(1))
    problem%shell_materials(1)%young = 100d0
    problem%shell_materials(1)%poisson = 0.25d0
    problem%shell_density = [1d0]
    t = timestamp()
    call initialize_beam_shell_dof_map(problem,map,error)
    call check(error)
    map_time = timestamp()-t
    allocate(mask(6*size(map%node_ids)),values(6*size(map%node_ids)), &
        loads(6*size(map%node_ids)))
    mask = .false.
    values = 0d0
    loads = 0d0
    do i = 1, size(map%node_ids)
        if (map%coordinates(1,i) == 0d0) mask(6*i-5:6*i) = .true.
        mask(6*i) = .true.
    end do
    call fixed_constraints(mask,values,constraints)
    ntip = count(problem%shell_mesh%coordinates(1,:) == 1d0)
    allocate(shell_loads(6*nn),source=0d0)
    do i = 1, nn
        if (problem%shell_mesh%coordinates(1,i) /= 1d0) cycle
        loads(map%shell_dofs(6*i-3)) = -1d0/ntip
        shell_loads(6*i-3) = -1d0/ntip
    end do
    solver%relative_tolerance = 1d-9
    solver%max_matvecs = 10000
    solver%use_ilut = .true.
    options%count = 1
    options%basis_size = 8
    options%shift = -1d0
    options%linear_tolerance = 1d-9
    options%linear_max_matvecs = 10000
    call print_header('mixed_beam_shell',n,size(map%node_ids), &
        size(problem%beam_mesh%cell_ids)+size(problem%shell_mesh%cell_ids))
    t = timestamp()
    call solve_beam_shell_static(problem,map,constraints,solver,displacement, &
        info,error,applied_loads=loads)
    call check(error)
    static_time = timestamp()-t
    compliance = dot_product(loads,displacement)

    deallocate(mask,values)
    allocate(mask(6*nn),values(6*nn))
    mask = .false.
    values = 0d0
    do i = 1, nn
        if (problem%shell_mesh%coordinates(1,i) == 0d0) &
            mask(6*i-5:6*i) = .true.
        mask(6*i) = .true.
    end do
    call fixed_constraints(mask,values,shell_constraints)
    t = timestamp()
    call solve_shell_static(problem%shell_mesh,problem%shell_directors, &
        problem%shell_thickness,problem%shell_materials,shell_constraints, &
        solver,shell_displacement,info,error,applied_loads=shell_loads)
    call check(error)
    shell_time = timestamp()-t
    shell_compliance = dot_product(shell_loads,shell_displacement)
    call require(compliance > 0d0 .and. compliance < shell_compliance, &
        'Shared beam stiffener must reduce shell compliance')
    t = timestamp()
    call solve_beam_shell_modes(problem,map,constraints,options,eigenvalues, &
        modes,mode_info,error)
    call check(error)
    modal_time = timestamp()-t
    call require(eigenvalues(1) > 0d0,'Mixed eigenvalue must be positive')
    call print_time('node_map',map_time)
    call print_time('mixed_static_workflow',static_time)
    call print_time('mixed_modal_workflow',modal_time)
    call print_time('shell_only_static_reference',shell_time)
    write(*,'(a,es16.8)') 'mixed_compliance=',compliance
    write(*,'(a,es16.8)') 'shell_only_compliance=',shell_compliance
    write(*,'(a,es16.8)') 'mixed_first_eigenvalue=',eigenvalues(1)
end program
