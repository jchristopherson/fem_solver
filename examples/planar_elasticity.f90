! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program planar_elasticity
    !! Solve a plane-stress uniaxial tension problem on the unit square.
    !! For E=100, nu=0.25 and traction=1, the exact displacement is
    !! ux=0.01*x and uy=-0.0025*y.
    use iso_fortran_env, only : real64, int64
    use linalg_sparse, only : csr_matrix
    use fem_kernel, only : mesh, cell_quadrilateral, cell_line, nodal_field, &
        nodal_dof_map, dirichlet_condition, neumann_condition, &
        constant_boundary_value, collect_dirichlet_dofs, apply_dirichlet_dofs, &
        csr_gmres_solver, iterative_solver_info, vtu_writer
    use fem_physics, only : isotropic_elastic_material, plane_stress, &
        assemble_elasticity_2d
    implicit none
    type(mesh) :: model
    type(isotropic_elastic_material) :: material(1)
    type(dirichlet_condition) :: prescribed, fixed(2)
    type(neumann_condition) :: applied, traction(1)
    type(nodal_dof_map) :: map
    type(csr_matrix) :: matrix, constrained
    type(csr_gmres_solver) :: solver
    type(iterative_solver_info) :: info
    type(nodal_field) :: fields(2)
    type(vtu_writer) :: writer
    integer, allocatable :: dofs(:)
    real(real64), allocatable :: values(:), rhs(:), b(:), solution(:)
    character(:), allocatable :: error
    character(1024) :: filename
    integer :: arg_status

    ! Coordinates always have three components. Connectivity uses node array
    ! positions, whereas boundary conditions refer to external node or cell
    ! IDs. The line cell identifies the right edge of the quadrilateral.
    model%coordinates = reshape([0d0,0d0,0d0, 1d0,0d0,0d0, &
        1d0,1d0,0d0, 0d0,1d0,0d0],[3,4])
    model%node_ids = [10_int64,20_int64,30_int64,40_int64]
    model%cell_ids = [100_int64,200_int64]
    model%cell_types = [cell_quadrilateral,cell_line]
    model%offsets = [1,5,7]
    model%connectivity = [1,2,3,4,2,3]

    ! The material constants describe the underlying isotropic solid.
    ! Plane stress assumes zero out-of-plane stress. Thickness multiplies
    ! both stiffness and loads, so traction is specified as force per area.
    material(1)%young = 100d0
    material(1)%poisson = 0.25d0
    applied%field_name = 'displacement'
    applied%component = 1
    applied%target_ids = [200_int64]
    applied%flux = constant_boundary_value(1d0)
    traction(1) = applied
    call assemble_elasticity_2d(model,material,plane_stress,1d0, &
        [0d0,0d0],'displacement',0d0,matrix,rhs,error,traction=traction)
    call check(error)

    ! Prevent horizontal translation on the left edge, and fix vertical
    ! displacement at its bottom node. This removes rigid translation and
    ! rotation while allowing the expected Poisson contraction.
    prescribed%field_name = 'displacement'
    prescribed%component = 1
    prescribed%target_ids = [10_int64,40_int64]
    prescribed%value = constant_boundary_value(0d0)
    fixed(1) = prescribed
    prescribed%component = 2
    prescribed%target_ids = [10_int64]
    fixed(2) = prescribed

    ! A two-component map orders global DOFs ux,uy at each node. Resolve
    ! external node IDs, then apply constraints to a separate linear system;
    ! retaining the original matrix and RHS permits reaction calculation.
    call map%initialize(model,2,error)
    call check(error)
    call collect_dirichlet_dofs(model,map,'displacement',fixed,0d0, &
        dofs,values,error)
    call check(error)
    call apply_dirichlet_dofs(matrix,rhs,dofs,values,constrained,b,error)
    call check(error)
    solver%relative_tolerance = 1d-12
    solver%absolute_tolerance = 1d-13
    call solver%solve(constrained,b,solution,info,error)
    call check(error)
    if (.not. info%converged .or. &
        maxval(abs(solution(1::2)-0.01d0*model%coordinates(1,:))) > 1d-10 &
        .or. maxval(abs(solution(2::2)+ &
        0.0025d0*model%coordinates(2,:))) > 1d-10) then
        error stop 'Elasticity solution does not match the analytical patch'
    end if

    ! The current VTU writer accepts scalar nodal fields, so export each
    ! displacement component separately. The optional argument supplies an
    ! output path; the writer replaces an existing file at that path.
    fields(1)%name = 'displacement_x'
    fields(1)%values = solution(1::2)
    fields(2)%name = 'displacement_y'
    fields(2)%values = solution(2::2)
    filename = 'planar_elasticity.vtu'
    if (command_argument_count() > 0) then
        call get_command_argument(1,filename,status=arg_status)
        if (arg_status /= 0 .or. len_trim(filename) == 0) &
            error stop 'Invalid output file argument'
    end if
    call writer%write(trim(filename),model,error,fields)
    call check(error)
    write(*,'(a,a)') 'Wrote ',trim(filename)
contains
! ------------------------------------------------------------------------------
    subroutine check(message)
        !! Stop the example if an API call reports an error.
        character(*), intent(in) :: message
            !! Empty on success, otherwise a diagnostic.
        if (len(message) /= 0) error stop message
    end subroutine
end program
