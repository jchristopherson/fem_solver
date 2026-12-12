! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program beam_dynamics
    !! Integrate an axial vibration of a 3D Timoshenko beam.
    use iso_fortran_env, only : real64, int64
    use linalg_sparse, only : csr_matrix
    use fem_kernel, only : mesh, cell_line, constraint_manager, &
        csr_gmres_solver, newton_solver, generalized_alpha_options, &
        generalized_alpha_info, integrate_generalized_alpha
    use fem_physics, only : beam_section, beam_timoshenko, &
        assemble_beam_3d, assemble_beam_mass_3d, beam_dynamic_problem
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
    real(real64) :: initial_u(12), initial_v(12), initial_a(12), omega
    real(real64), allocatable :: times(:), displacements(:,:), velocities(:,:), &
        accelerations(:,:)
    character(:), allocatable :: error

    model%coordinates = reshape([0d0,0d0,0d0,2d0,0d0,0d0],[3,2])
    model%node_ids = [10_int64,20_int64]
    model%cell_ids = [100_int64]
    model%cell_types = [cell_line]
    model%offsets = [1,3]
    model%connectivity = [1,2]
    section%young = 100d0
    section%shear = 40d0
    section%area = 3d0
    section%iy = 2d0
    section%iz = 4d0
    section%torsion_constant = 1.5d0
    section%shear_area_y = 2d0
    section%shear_area_z = 1d0
    section%orientation = [0d0,1d0,0d0]
    call assemble_beam_3d(model,[section],beam_timoshenko, &
        problem%stiffness,problem%load,error)
    call check(error)
    call assemble_beam_mass_3d(model,[section],beam_timoshenko,[2d0], &
        mass,error)
    call check(error)

    ! Leave the second node's axial displacement as the only free DOF.
    call constraints%initialize_relations(12,[1,2,3,4,5,6,8,9,10,11,12], &
        spread(0d0,1,11),spread(1,1,12),[integer ::], &
        [real(real64) ::],error)
    call check(error)
    initial_u = 0d0
    initial_u(7) = 0.01d0
    initial_v = 0d0
    initial_a = 0d0
    omega = sqrt(3d0*section%young/(2d0*2d0**2))
    initial_a(7) = -omega**2*initial_u(7)
    linear%relative_tolerance = 1d-12
    newton%absolute_tolerance = 1d-11
    options%adaptive = .false.
    options%step = 1d0/1024d0
    call integrate_generalized_alpha(problem,mass,constraints,linear,newton, &
        options,[0d0,0.125d0],initial_u,initial_v,initial_a,times, &
        displacements,velocities,accelerations,info,error)
    call check(error)
    if (abs(displacements(7,size(times))-0.01d0*cos(omega*0.125d0)) > 1d-7) &
        error stop 'Beam response does not match the analytical axial mode'
    write(*,'(a,es14.6)') 'Final axial displacement: ', &
        displacements(7,size(times))
contains
! ------------------------------------------------------------------------------
    subroutine check(message)
        !! Stop with the reported diagnostic if an operation fails.
        character(*), intent(in) :: message
            !! Empty on success, otherwise a diagnostic.

        if (len(message) /= 0) error stop message
    end subroutine
end program
