! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program benchmark_transient_beam
    !! Compare structural transient integrators on a scalable beam model.
    use iso_fortran_env, only : real64, output_unit
    use linalg_sparse, only : csr_matrix
    use diffeq, only : bdf
    use fem_kernel, only : mesh, constraint_manager, csr_gmres_solver, &
        newton_solver, generalized_alpha_options, generalized_alpha_info, &
        integrate_generalized_alpha, integrate_bdf_dynamics, &
        use_structural_bdf_solver
    use fem_physics, only : beam_section, beam_timoshenko, &
        assemble_beam_3d, assemble_beam_mass_3d, beam_dynamic_problem
    use benchmark_common
    implicit none
    type(mesh) :: model
    type(beam_section) :: section
    type(beam_dynamic_problem) :: problem
    type(csr_matrix) :: mass
    type(constraint_manager) :: constraints
    type(csr_gmres_solver) :: linear
    type(newton_solver) :: newton
    type(generalized_alpha_options) :: options
    type(generalized_alpha_info) :: info
    type(bdf) :: integrator
    real(real64), allocatable :: u(:), v(:), a(:), fixed_values(:)
    real(real64), allocatable :: times(:), us(:,:), vs(:,:), accelerations(:,:)
    logical, allocatable :: mask(:)
    real(real64) :: theta, omega, t, stiffness_time, mass_time
    real(real64) :: alpha_time, bdf_time, alpha_error, bdf_error
    real(real64), parameter :: amplitude = 0.01d0, final_time = 0.1d0
    integer :: n, nodes, i
    character(:), allocatable :: error

    n = benchmark_size(16667,50000)
    if (n < 2) error stop 'Transient beam benchmark requires size >= 2'
    call make_beam(model,n)
    nodes = size(model%node_ids)
    section = make_section()
    allocate(mask(6*nodes),fixed_values(6*nodes),u(6*nodes), &
        v(6*nodes),a(6*nodes))
    mask = .false.
    mask(1:6) = .true.
    fixed_values = 0d0
    call fixed_constraints(mask,fixed_values,constraints)
    call print_header('transient_beam',n,nodes,n)
    write(*,'(a,i0)') 'free_equations=',constraints%free_size()
    write(*,'(a,i0)') 'bdf_state_equations=',2*constraints%free_size()
    flush(output_unit)

    t = timestamp()
    call assemble_beam_3d(model,[section],beam_timoshenko, &
        problem%stiffness,problem%load,error)
    call check(error)
    stiffness_time = timestamp()-t
    t = timestamp()
    call assemble_beam_mass_3d(model,[section],beam_timoshenko,[1d0],mass,error)
    call check(error)
    mass_time = timestamp()-t

    theta = acos(-1d0)/(2d0*n)
    omega = sqrt(section%young*12d0*real(n,real64)**2*sin(theta/2d0)**2/ &
        (2d0+cos(theta)))
    u = 0d0
    v = 0d0
    do i = 1, nodes
        u(6*i-5) = amplitude*sin(acos(-1d0)*model%coordinates(1,i)/2d0)
    end do
    a = -omega**2*u
    linear%relative_tolerance = 1d-9
    linear%max_matvecs = 5000
    linear%use_ilut = .true.
    newton%absolute_tolerance = 1d-10
    options%adaptive = .false.
    options%step = 0.01d0
    t = timestamp()
    call integrate_generalized_alpha(problem,mass,constraints,linear,newton, &
        options,[0d0,0.05d0,final_time],u,v,a,times,us,vs,accelerations, &
        info,error)
    call check(error)
    alpha_time = timestamp()-t
    alpha_error = max(maxval(abs(us(:,size(times))-u*cos(omega*final_time))), &
        maxval(abs(vs(:,size(times))+u*omega*sin(omega*final_time)))/omega)
    call require(alpha_error < 1d-4, &
        'Generalized-alpha beam response failed modal solution check')
    call print_time('generalized_alpha',alpha_time)
    write(*,'(a,i0)') 'generalized_alpha_steps=',info%accepted_steps
    write(*,'(a,es16.8)') 'generalized_alpha_max_error=',alpha_error
    flush(output_unit)

    call integrator%set_relative_tolerance(1d-7)
    call integrator%set_absolute_tolerance(1d-9)
    call use_structural_bdf_solver(integrator)
    t = timestamp()
    call integrate_bdf_dynamics(problem,mass,constraints,integrator, &
        [0d0,0.05d0,final_time],u,v,times,us,vs,error)
    call check(error)
    bdf_time = timestamp()-t
    bdf_error = max(maxval(abs(us(:,size(times))-u*cos(omega*final_time))), &
        maxval(abs(vs(:,size(times))+u*omega*sin(omega*final_time)))/omega)
    call require(bdf_error < 1d-4, 'BDF beam response failed modal solution check')
    call print_time('stiffness_including_finalize',stiffness_time)
    call print_time('mass_including_finalize',mass_time)
    call print_time('bdf',bdf_time)
    write(*,'(a,i0)') 'stiffness_nnz=',size(problem%stiffness%values)
    write(*,'(a,i0)') 'mass_nnz=',size(mass%values)
    write(*,'(a,es16.8)') 'modal_frequency=',omega
    write(*,'(a,es16.8)') 'bdf_max_error=',bdf_error
end program
