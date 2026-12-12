! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program shell_dynamics
    !! Integrate a constrained radial vibration of a curved shell segment.
    use iso_fortran_env, only : real64, int64
    use linalg_sparse, only : csr_matrix, matmul
    use fem_kernel, only : mesh, reference_element, create_element, &
        cell_quadrilateral8, constraint_manager, csr_gmres_solver, &
        newton_solver, generalized_alpha_options, generalized_alpha_info, &
        integrate_generalized_alpha
    use fem_physics, only : isotropic_elastic_material, assemble_shell_3d, &
        assemble_shell_mass_3d, structural_dynamic_problem
    implicit none
    type(mesh) :: model
    type(isotropic_elastic_material) :: material
    type(structural_dynamic_problem) :: problem
    type(csr_matrix) :: mass
    type(constraint_manager) :: constraints
    type(csr_gmres_solver) :: linear
    type(newton_solver) :: newton
    type(generalized_alpha_options) :: options
    type(generalized_alpha_info) :: info
    class(reference_element), allocatable :: element
    real(real64), allocatable :: nodes(:,:), times(:), u(:,:), v(:,:), a(:,:)
    real(real64) :: directors(3,8), mode(48), velocity(48), acceleration(48)
    real(real64) :: coefficient(47), omega, angle
    integer :: dependent(47), offsets(48), columns(47), i, j, count
    integer, parameter :: independent = 27
    character(:), allocatable :: error

    call create_element(cell_quadrilateral8,element,error)
    call check(error)
    call element%reference_nodes(nodes)
    allocate(model%coordinates(3,8))
    do i = 1, 8
        angle = 0.3d0*nodes(1,i)
        model%coordinates(:,i) = &
            [3d0*sin(angle),nodes(2,i),3d0*(1d0-cos(angle))]
        directors(:,i) = [-sin(angle),0d0,cos(angle)]
    end do
    model%node_ids = [(int(i,int64),i=1,8)]
    model%cell_ids = [1_int64]
    model%cell_types = [cell_quadrilateral8]
    model%offsets = [1,9]
    model%connectivity = [(i,i=1,8)]
    material%young = 100d0
    material%poisson = 0.25d0
    call assemble_shell_3d(model,directors,[0.2d0],[material], &
        problem%stiffness,problem%load,error)
    call check(error)
    call assemble_shell_mass_3d(model,directors,[0.2d0],[3d0],mass,error)
    call check(error)
    mode = 0d0
    do i = 1, 8
        mode(6*(i-1)+1:6*(i-1)+3) = 0.01d0*directors(:,i)
    end do
    j = 0
    count = 0
    offsets(1) = 1
    do i = 1, 48
        if (i == independent) cycle
        j = j+1
        dependent(j) = i
        if (mode(i) /= 0d0) then
            count = count+1
            columns(count) = independent
            coefficient(count) = mode(i)/mode(independent)
        end if
        offsets(j+1) = count+1
    end do
    call constraints%initialize_relations(48,dependent,spread(0d0,1,47), &
        offsets,columns(:count),coefficient(:count),error)
    call check(error)
    omega = sqrt(dot_product(mode,matmul(problem%stiffness,mode))/ &
        dot_product(mode,matmul(mass,mode)))
    velocity = 0d0
    acceleration = -omega**2*mode
    linear%relative_tolerance = 1d-12
    newton%absolute_tolerance = 1d-11
    options%adaptive = .false.
    options%step = 1d0/2048d0
    call integrate_generalized_alpha(problem,mass,constraints,linear,newton, &
        options,[0d0,0.125d0],mode,velocity,acceleration,times,u,v,a,info,error)
    call check(error)
    if (abs(u(independent,size(times))-0.01d0*cos(omega*0.125d0)) > 1d-7) &
        error stop 'Shell vibration does not match the reduced oscillator'
    write(*,'(a,es14.6)') 'Final radial displacement: ',u(independent,size(times))
contains
! ------------------------------------------------------------------------------
    subroutine check(message)
        !! Stop with the reported diagnostic if an operation fails.
        character(*), intent(in) :: message
            !! Empty on success, otherwise a diagnostic.
        if (len(message) /= 0) error stop message
    end subroutine
end program
