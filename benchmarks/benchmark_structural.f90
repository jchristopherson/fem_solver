! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program benchmark_structural
    !! Benchmark static and modal cantilever beams and Q8 shell strips.
    use iso_fortran_env, only : real64
    use linalg_sparse, only : csr_matrix, matmul
    use fem_kernel, only : mesh, constraint_manager, csr_gmres_solver, &
        iterative_solver_info, modal_options, modal_info, solve_modes, &
        cell_quadrilateral8
    use fem_physics, only : beam_section, beam_timoshenko, &
        isotropic_elastic_material, assemble_beam_3d, assemble_beam_mass_3d, &
        assemble_shell_3d, assemble_shell_mass_3d
    use fem_application, only : solve_constrained_linear_system
    use benchmark_common
    implicit none
    type(mesh) :: model
    type(beam_section) :: section
    type(isotropic_elastic_material) :: material
    type(constraint_manager) :: constraints
    type(csr_gmres_solver) :: solver
    type(iterative_solver_info) :: info
    type(modal_options) :: options
    type(modal_info) :: mode_info
    type(csr_matrix) :: stiffness, mass
    real(real64), allocatable :: rhs(:), displacement(:), values(:), &
        eigenvalues(:), modes(:,:), directors(:,:), residual(:)
    logical, allocatable :: mask(:)
    real(real64) :: t, assembly, mass_time, static_time, mode_time, expected
    integer :: n, i, nn, tip, ntip
    character(:), allocatable :: error

    n = benchmark_size(12)
    if (n < 2) error stop 'Structural benchmark size must be at least 2'
    call make_beam(model,4*n)
    section = make_section()
    nn = size(model%node_ids)
    allocate(mask(6*nn),values(6*nn))
    mask = .false.
    mask(1:6) = .true.
    values = 0d0
    call fixed_constraints(mask,values,constraints)
    solver%relative_tolerance = 1d-9
    solver%max_matvecs = 10000
    solver%use_ilut = .true.
    options%count = 1
    options%basis_size = 8
    options%shift = -1d0
    options%linear_tolerance = 1d-9
    options%linear_max_matvecs = 10000
    call print_header('structural_beam_and_shell',n,nn,4*n)
    t = timestamp()
    call assemble_beam_3d(model,[section],beam_timoshenko,stiffness,rhs,error)
    call check(error)
    assembly = timestamp()-t
    rhs(6*(nn-1)+3) = -1d0
    t = timestamp()
    call solve_constrained_linear_system(stiffness,rhs,constraints,solver, &
        displacement,info,error)
    call check(error)
    static_time = timestamp()-t
    expected = -(1d0/(3d0*section%young*section%iz) + &
        1d0/(section%shear*section%shear_area_y))
    call require(abs(displacement(6*(nn-1)+3)-expected) < 1d-6*abs(expected), &
        'Beam cantilever deflection differs from Timoshenko solution')
    t = timestamp()
    call assemble_beam_mass_3d(model,[section],beam_timoshenko,[1d0],mass,error)
    call check(error)
    mass_time = timestamp()-t
    t = timestamp()
    call solve_modes(stiffness,mass,constraints,options,eigenvalues,modes, &
        mode_info,error)
    call check(error)
    mode_time = timestamp()-t
    expected = 1.875104068711961d0**4*section%young*section%iz/section%area
    call require(eigenvalues(1) > 0.5d0*expected .and. &
        eigenvalues(1) < 1.3d0*expected, &
        'Beam fundamental eigenvalue is outside the slender-beam reference range')
    call print_time('beam_stiffness_including_finalize',assembly)
    call print_time('beam_constraint_and_static_solve',static_time)
    call print_time('beam_mass_including_finalize',mass_time)
    call print_time('beam_modal_solve',mode_time)
    write(*,'(a,i0)') 'beam_stiffness_nnz=',size(stiffness%values)
    write(*,'(a,i0)') 'beam_static_matvecs=',info%matvecs
    write(*,'(a,es16.8)') 'beam_tip_displacement=',displacement(6*(nn-1)+3)
    write(*,'(a,es16.8)') 'beam_first_eigenvalue=',eigenvalues(1)

    call make_grid(model,n,1,1,cell_quadrilateral8)
    nn = size(model%node_ids)
    deallocate(mask,values)
    allocate(mask(6*nn),values(6*nn),directors(3,nn))
    mask = .false.
    values = 0d0
    directors = spread([0d0,0d0,1d0],2,nn)
    do i = 1, nn
        if (model%coordinates(1,i) == 0d0) mask(6*i-5:6*i) = .true.
        mask(6*i) = .true.
    end do
    call fixed_constraints(mask,values,constraints)
    material%young = 100d0
    material%poisson = 0.25d0
    t = timestamp()
    call assemble_shell_3d(model,directors,[0.1d0],[material],stiffness, &
        rhs,error)
    call check(error)
    assembly = timestamp()-t
    ntip = count(model%coordinates(1,:) == 1d0)
    tip = 0
    do i = 1, nn
        if (model%coordinates(1,i) /= 1d0) cycle
        rhs(6*i-3) = -1d0/ntip
        tip = i
    end do
    t = timestamp()
    call solve_constrained_linear_system(stiffness,rhs,constraints,solver, &
        displacement,info,error)
    call check(error)
    static_time = timestamp()-t
    call constraints%reduce_vector(matmul(stiffness,displacement)-rhs, &
        residual,error)
    call check(error)
    call require(norm2(residual) < 1d-7 .and. displacement(6*tip-3) < 0d0, &
        'Shell static response failed residual or deflection check')
    t = timestamp()
    call assemble_shell_mass_3d(model,directors,[0.1d0],[1d0],mass,error)
    call check(error)
    mass_time = timestamp()-t
    t = timestamp()
    call solve_modes(stiffness,mass,constraints,options,eigenvalues,modes, &
        mode_info,error)
    call check(error)
    mode_time = timestamp()-t
    call require(eigenvalues(1) > 0d0,'Shell eigenvalue must be positive')
    write(*,'(a,i0)') 'shell_nodes=',nn
    write(*,'(a,i0)') 'shell_cells=',n
    call print_time('shell_stiffness_including_finalize',assembly)
    call print_time('shell_constraint_and_static_solve',static_time)
    call print_time('shell_mass_including_finalize',mass_time)
    call print_time('shell_modal_solve',mode_time)
    write(*,'(a,i0)') 'shell_stiffness_nnz=',size(stiffness%values)
    write(*,'(a,i0)') 'shell_static_matvecs=',info%matvecs
    write(*,'(a,es16.8)') 'shell_tip_displacement=',displacement(6*tip-3)
    write(*,'(a,es16.8)') 'shell_static_residual=',norm2(residual)
    write(*,'(a,es16.8)') 'shell_first_eigenvalue=',eigenvalues(1)
end program
