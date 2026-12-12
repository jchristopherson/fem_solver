! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program transient_elasticity
    !! Vibrate a constrained plane-stress element with both step controllers.
    use iso_fortran_env, only : real64, int64
    use linalg_sparse, only : csr_matrix, csr_to_dense
    use diffeq, only : bdf
    use fem_kernel, only : cell_quadrilateral, constraint_manager, &
        csr_gmres_solver, newton_solver, nonlinear_ok, &
        generalized_alpha_options, generalized_alpha_info, &
        integrate_generalized_alpha, integrate_bdf_dynamics, &
        nodal_vector_field, vtu_writer, write_pvd_collection
    use fem_physics, only : elasticity_dynamic_problem, &
        assemble_elasticity_mass, constant_diffusion_data, plane_stress
    implicit none
    type(elasticity_dynamic_problem) :: problem
    type(constraint_manager) :: constraints
    type(csr_gmres_solver) :: linear
    type(newton_solver) :: newton
    type(generalized_alpha_options) :: options
    type(generalized_alpha_info) :: info
    type(bdf) :: bdf_solver
    type(csr_matrix) :: mass
    type(vtu_writer) :: writer
    type(nodal_vector_field) :: fields(2)
    real(real64) :: u(8), v(8), a(8), force(8)
    real(real64), allocatable :: dense(:,:), times(:), us(:,:), vs(:,:), as(:,:)
    integer :: mode, status, i
    character(64), allocatable :: files(:)
    character(:), allocatable :: error

    ! Connectivity indexes nodes; displacement components are interleaved.
    problem%data%model%coordinates = reshape([0d0,0d0,0d0, &
        1d0,0d0,0d0, 1d0,1d0,0d0, 0d0,1d0,0d0],[3,4])
    problem%data%model%node_ids = [1_int64,2_int64,3_int64,4_int64]
    problem%data%model%cell_ids = [10_int64]
    problem%data%model%cell_types = [cell_quadrilateral]
    problem%data%model%offsets = [1,5]
    problem%data%model%connectivity = [1,2,3,4]
    problem%data%dimension = 2
    problem%data%formulation = plane_stress
    problem%data%field_name = 'u'
    allocate(problem%data%isotropic(1))
    problem%data%isotropic(1)%young = 100d0
    problem%data%isotropic(1)%poisson = 0.25d0
    problem%finite_strain = .true.

    ! Density is per reference volume; planar thickness defaults to one.
    call assemble_elasticity_mass(problem%data%model, &
        constant_diffusion_data(1d0),2,0d0,mass,error)
    call check(error)
    call constraints%initialize_relations(8,[2,3,4,5,6,7,8], &
        [0d0,0d0,0d0,0d0,0d0,0d0,0d0],[1,1,1,1,1,1,1,1], &
        [integer ::],[real(real64) ::],error)
    call check(error)

    ! One free DOF makes the consistent initial acceleration a scalar solve:
    ! M_ff*a_f = -force_f. Reactions at fixed DOFs need not vanish.
    u = 0d0
    v = 0d0
    a = 0d0
    u(1) = 0.01d0
    call problem%residual(0d0,u,force,status,error)
    call check(error)
    if (status /= nonlinear_ok) error stop 'Initial force is unavailable'
    dense = csr_to_dense(mass)
    a(1) = -force(1)/dense(1,1)
    linear%relative_tolerance = 1d-12
    newton%absolute_tolerance = 1d-10
    options%step = 0.005d0

    ! Two endpoints request the accepted-step trajectory, including t=0.
    do mode = 1, 2
        options%adaptive = mode == 2
        call integrate_generalized_alpha(problem,mass,constraints,linear, &
            newton,options,[0d0,0.1d0],u,v,a,times,us,vs,as,info,error)
        call check(error)
        if (mode == 1) then
            write(*,'(a,i0,a,es12.4)') 'Fixed steps: ', &
                info%accepted_steps, ', final displacement: ',us(1,size(times))
        else
            write(*,'(a,i0,a,es12.4)') 'Adaptive steps: ', &
                info%accepted_steps, ', final displacement: ',us(1,size(times))
        end if
    end do
    ! BDF evolves displacement and velocity as a first-order system. Unlike
    ! generalized-alpha, this path does not require an initial acceleration.
    call bdf_solver%set_absolute_tolerance(1d-9)
    call bdf_solver%set_relative_tolerance(1d-8)
    call integrate_bdf_dynamics(problem,mass,constraints,bdf_solver, &
        [0d0,0.025d0,0.05d0,0.075d0,0.1d0],u,v,times,us,vs,error)
    call check(error)
    write(*,'(a,i0,a,es12.4)') 'BDF output points: ',size(times), &
        ', final displacement: ',us(1,size(times))
    fields(1)%name = 'displacement'
    fields(2)%name = 'velocity'
    allocate(fields(1)%values(2,4),fields(2)%values(2,4),files(size(times)))
    do i = 1, size(times)
        fields(1)%values(1,:) = us(1::2,i)
        fields(1)%values(2,:) = us(2::2,i)
        fields(2)%values(1,:) = vs(1::2,i)
        fields(2)%values(2,:) = vs(2::2,i)
        write(files(i),'(a,i6.6,a)') 'transient_elasticity_',i,'.vtu'
        call writer%write_with_vectors(trim(files(i)),problem%data%model,error, &
            vectors=fields)
        call check(error)
    end do
    call write_pvd_collection('transient_elasticity.pvd',times,files,error)
    call check(error)
contains
    subroutine check(message)
        !! Stop if an API call reports an error.
        character(*), intent(in) :: message
            !! Empty on success, otherwise a diagnostic.
        if (len(message) /= 0) error stop message
    end subroutine
end program
