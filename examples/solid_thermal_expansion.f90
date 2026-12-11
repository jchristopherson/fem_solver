! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program solid_thermal_expansion
    !! Recover free anisotropic thermal expansion of a unit cube.
    use iso_fortran_env, only : real64, int64
    use linalg_sparse, only : csr_matrix
    use fem_kernel, only : mesh, cell_hexahedron, nodal_field, nodal_dof_map, &
        dirichlet_condition, constant_boundary_value, collect_dirichlet_dofs, &
        apply_dirichlet_dofs, csr_gmres_solver, iterative_solver_info, &
        vtu_writer
    use fem_physics, only : anisotropic_elastic_material, &
        assemble_elasticity_3d
    implicit none
    type(mesh) :: model
    type(anisotropic_elastic_material) :: material(1)
    type(dirichlet_condition) :: prescribed, fixed(3)
    type(nodal_dof_map) :: map
    type(csr_matrix) :: matrix, constrained
    type(csr_gmres_solver) :: solver
    type(iterative_solver_info) :: info
    type(nodal_field) :: fields(4)
    type(vtu_writer) :: writer
    real(real64), allocatable :: rhs(:), b(:), values(:), displacement(:)
    real(real64) :: temperature(8)
    integer, allocatable :: dofs(:)
    integer :: i, status
    character(1024) :: filename
    character(:), allocatable :: error

    ! A 3D mesh uses XYZ coordinates. The hexahedron follows the kernel's
    ! VTK-compatible corner ordering; connectivity contains node positions.
    model%coordinates = reshape([0d0,0d0,0d0, 1d0,0d0,0d0, &
        1d0,1d0,0d0, 0d0,1d0,0d0, 0d0,0d0,1d0, 1d0,0d0,1d0, &
        1d0,1d0,1d0, 0d0,1d0,1d0],[3,8])
    model%node_ids = [(int(i,int64),i=1,8)]
    model%cell_ids = [10_int64]
    model%cell_types = [cell_hexahedron]
    model%offsets = [1,9]
    model%connectivity = [(i,i=1,8)]

    ! Specify a symmetric positive-definite stiffness in global coordinates.
    ! The order is xx,yy,zz,xy,yz,xz and shear strains are engineering shear.
    ! The expansion vector uses the same convention, including shear entries.
    do i = 1, 6
        material(1)%stiffness(i,i) = 100d0
    end do
    material(1)%stiffness(1,2) = 20d0
    material(1)%stiffness(2,1) = 20d0
    material(1)%expansion = [1d-5,2d-5,3d-5,0d0,0d0,0d0]
    material(1)%reference_temperature = 20d0
    temperature = 120d0

    ! Temperature is prescribed, not solved here. Nodal temperatures are
    ! interpolated at quadrature points; the resulting thermal stress produces
    ! an equivalent load in the unconstrained mechanical system.
    call assemble_elasticity_3d(model,material,[0d0,0d0,0d0], &
        'displacement',0d0,matrix,rhs,error,temperature_nodes=temperature)
    call check(error)

    ! Remove only the six rigid-body modes. Node 1 fixes translation; y and z
    ! at node 2, and z at node 4, prevent rotation while permitting expansion.
    ! Conditions use external node IDs and one-based displacement components.
    prescribed%field_name = 'displacement'
    prescribed%value = constant_boundary_value(0d0)
    prescribed%component = 1
    prescribed%target_ids = [1_int64]
    fixed(1) = prescribed
    prescribed%component = 2
    prescribed%target_ids = [1_int64,2_int64]
    fixed(2) = prescribed
    prescribed%component = 3
    prescribed%target_ids = [1_int64,2_int64,4_int64]
    fixed(3) = prescribed
    call map%initialize(model,3,error)
    call check(error)
    call collect_dirichlet_dofs(model,map,'displacement',fixed,0d0, &
        dofs,values,error)
    call check(error)
    call apply_dirichlet_dofs(matrix,rhs,dofs,values,constrained,b,error)
    call check(error)
    solver%relative_tolerance = 1d-12
    solver%absolute_tolerance = 1d-13
    call solver%solve(constrained,b,displacement,info,error)
    call check(error)

    ! Free expansion is u_i=alpha_i*(T-Tref)*x_i. Verify the computed field
    ! before writing it, rather than assuming solver convergence is sufficient.
    if (.not. info%converged .or. &
        maxval(abs(displacement(1::3)-0.001d0*model%coordinates(1,:))) &
        > 1d-10 .or. &
        maxval(abs(displacement(2::3)-0.002d0*model%coordinates(2,:))) &
        > 1d-10 .or. &
        maxval(abs(displacement(3::3)-0.003d0*model%coordinates(3,:))) &
        > 1d-10) error stop 'Thermal expansion solution is incorrect'

    ! The VTU writer accepts scalar nodal fields, so write displacement
    ! components separately along with the prescribed temperature. Its
    ! optional argument is an output path, which the writer will replace.
    fields(1)%name = 'displacement_x'
    fields(1)%values = displacement(1::3)
    fields(2)%name = 'displacement_y'
    fields(2)%values = displacement(2::3)
    fields(3)%name = 'displacement_z'
    fields(3)%values = displacement(3::3)
    fields(4)%name = 'temperature'
    fields(4)%values = temperature
    filename = 'solid_thermal_expansion.vtu'
    if (command_argument_count() > 0) then
        call get_command_argument(1,filename,status=status)
        if (status /= 0 .or. len_trim(filename) == 0) &
            error stop 'Invalid output file argument'
    end if
    call writer%write(trim(filename),model,error,fields)
    call check(error)
    write(*,'(a,a)') 'Wrote ',trim(filename)
contains
! ------------------------------------------------------------------------------
    subroutine check(message)
        !! Stop the example on an API error.
        character(*), intent(in) :: message
            !! Empty on success, otherwise a diagnostic.
        if (len(message) /= 0) error stop message
    end subroutine
end program
