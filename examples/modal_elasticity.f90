! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program modal_elasticity
    !! Export several mass-normalized plane-stress modes to one VTU file.
    use iso_fortran_env, only : real64, int64
    use linalg_sparse, only : csr_matrix
    use fem_kernel, only : cell_quadrilateral, constraint_manager, &
        modal_options, modal_info, solve_modes, nodal_vector_field, &
        vtu_scalar_metadata, vtu_writer
    use fem_physics, only : finite_strain_problem, plane_stress, &
        assemble_elasticity_mass, constant_diffusion_data
    implicit none
    type(finite_strain_problem) :: problem
    type(csr_matrix) :: stiffness, mass
    type(constraint_manager) :: constraints
    type(modal_options) :: options
    type(modal_info) :: info
    type(nodal_vector_field) :: fields(3)
    type(vtu_scalar_metadata) :: metadata(3)
    type(vtu_writer) :: writer
    real(real64) :: state(8), pi
    real(real64), allocatable :: values(:), modes(:,:)
    integer :: i
    character(32) :: name
    character(:), allocatable :: error

    problem%model%coordinates = reshape([0d0,0d0,0d0, 1d0,0d0,0d0, &
        1d0,1d0,0d0, 0d0,1d0,0d0],[3,4])
    problem%model%node_ids = [1_int64,2_int64,3_int64,4_int64]
    problem%model%cell_ids = [1_int64]
    problem%model%cell_types = [cell_quadrilateral]
    problem%model%offsets = [1,5]
    problem%model%connectivity = [1,2,3,4]
    problem%dimension = 2
    problem%formulation = plane_stress
    problem%field_name = 'u'
    allocate(problem%isotropic(1))
    problem%isotropic(1)%young = 100d0
    problem%isotropic(1)%poisson = 0.25d0
    state = 0d0
    call problem%tangent(state,stiffness,error)
    call check(error)
    call assemble_elasticity_mass(problem%model,constant_diffusion_data(1d0), &
        2,0d0,mass,error)
    call check(error)
    call constraints%initialize_relations(8,[1,2,7,8], &
        [0d0,0d0,0d0,0d0],[1,1,1,1,1], &
        [integer ::],[real(real64) ::],error)
    call check(error)
    options%count = 3
    options%shift = -1d0
    call solve_modes(stiffness,mass,constraints,options,values,modes,info,error)
    call check(error)
    pi = acos(-1d0)
    do i = 1, 3
        if (values(i) <= 0d0) error stop 'Example requires stable elastic modes'
        write(name,'(a,i3.3)') 'mode_',i
        fields(i)%name = trim(name)
        allocate(fields(i)%values(2,4))
        fields(i)%values(1,:) = modes(1::2,i)
        fields(i)%values(2,:) = modes(2::2,i)
        write(name,'(a,i3.3,a)') 'frequency_mode_',i,'_Hz'
        metadata(i)%name = trim(name)
        metadata(i)%value = sqrt(values(i))/(2d0*pi)
        write(*,'(a,i0,a,es12.4)') 'Mode ',i,' frequency (Hz): ',metadata(i)%value
    end do
    call writer%write_with_vectors('modal_elasticity.vtu',problem%model,error, &
        vectors=fields,metadata=metadata)
    call check(error)
contains
    subroutine check(message)
        !! Stop if an operation reports an error.
        character(*), intent(in) :: message
            !! Empty on success, otherwise a diagnostic.
        if (len(message) /= 0) error stop message
    end subroutine
end program
