! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program fem_elasticity_tests
    !! Analytical patch, load and failure tests for planar elasticity.
    use iso_fortran_env, only : real64, int64
    use linalg_sparse, only : csr_matrix, csr_to_dense
    use fem_kernel, only : mesh, cell_line, cell_line3, cell_triangle, &
        cell_triangle6, &
        cell_quadrilateral, cell_quadrilateral8, cell_quadrilateral9, &
        reference_element, create_element, nodal_dof_map, &
        dirichlet_condition, neumann_condition, constant_boundary_value, &
        collect_dirichlet_dofs, apply_dirichlet_dofs, csr_gmres_solver, &
        iterative_solver_info, gmsh_reader, collect_physical_group
    use fem_physics, only : isotropic_elastic_material, plane_stress, &
        plane_strain, assemble_elasticity_2d
    implicit none

    call test_element_energy()
    call test_uniaxial(plane_stress)
    call test_uniaxial(plane_strain)
    call test_loads_and_errors()
    call test_quadratic_traction()
    call test_imported_materials()
contains
! ------------------------------------------------------------------------------
    subroutine test_element_energy()
        !! Check affine strain energy and rigid modes for each planar element.
        integer, parameter :: kinds(5) = [cell_triangle,cell_triangle6, &
            cell_quadrilateral,cell_quadrilateral8,cell_quadrilateral9]
        type(mesh) :: model
        type(csr_matrix) :: matrix
        type(isotropic_elastic_material) :: material(1)
        class(reference_element), allocatable :: element
        real(real64), allocatable :: points(:,:), dense(:,:), rhs(:), u(:)
        real(real64) :: area, expected, lambda, mu
        integer :: k, i, nn
        character(:), allocatable :: error

        material(1)%young = 10d0
        material(1)%poisson = 0.25d0
        mu = 4d0
        lambda = 4d0
        expected = 2d0*(lambda*(0.02d0-0.01d0)**2 + &
            2d0*mu*(0.02d0**2+(-0.01d0)**2) + mu*0.07d0**2)
        do k = 1, size(kinds)
            call create_element(kinds(k),element,error)
            call require(error == '', 'create elasticity element')
            call element%reference_nodes(points)
            area = 0.5d0
            if (kinds(k) /= cell_triangle .and. &
                kinds(k) /= cell_triangle6) then
                points = (points+1d0)/2d0
                area = 1d0
            end if
            nn = size(points,2)
            if (allocated(model%coordinates)) then
                deallocate(model%coordinates,model%node_ids,model%cell_ids, &
                    model%cell_types,model%offsets,model%connectivity)
            end if
            allocate(model%coordinates(3,nn))
            model%coordinates = 0d0
            model%coordinates(:2,:) = points
            model%node_ids = [(int(i,int64),i=1,nn)]
            model%cell_ids = [1_int64]
            model%cell_types = [kinds(k)]
            model%offsets = [1,nn+1]
            model%connectivity = [(i,i=1,nn)]
            call assemble_elasticity_2d(model,material,plane_strain,2d0, &
                [0d0,0d0],'u',0d0,matrix,rhs,error)
            call require(error == '', 'assemble element energy: '//error)
            dense = csr_to_dense(matrix)
            call require(maxval(abs(dense-transpose(dense))) < 1d-11, &
                'symmetric elasticity matrix')
            if (allocated(u)) deallocate(u)
            allocate(u(2*nn))
            u(1::2) = 0.02d0*points(1,:)+0.03d0*points(2,:)
            u(2::2) = 0.04d0*points(1,:)-0.01d0*points(2,:)
            call require(abs(dot_product(u,matmul(dense,u))-area*expected) &
                < 1d-11, 'affine elastic energy')
            u(1::2) = 1d0-points(2,:)
            u(2::2) = 2d0+points(1,:)
            call require(maxval(abs(matmul(dense,u))) < 1d-10, &
                'rigid translation and rotation produce no force')
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_imported_materials()
        !! Check an imported two-material uniaxial interface solution.
        type(mesh) :: model
        type(gmsh_reader) :: reader
        type(isotropic_elastic_material), allocatable :: materials(:)
        type(neumann_condition) :: natural(1), load
        type(dirichlet_condition) :: fixed(2), condition
        type(nodal_dof_map) :: map
        type(csr_matrix) :: matrix, constrained
        type(csr_gmres_solver) :: solver
        type(iterative_solver_info) :: info
        integer(int64), allocatable :: cells(:), nodes(:)
        integer, allocatable :: dofs(:)
        real(real64), allocatable :: rhs(:), b(:), x(:), values(:), reaction(:)
        character(1024) :: filename
        character(:), allocatable :: error
        real(real64) :: exact
        integer :: i, p

        call get_command_argument(1,filename)
        call reader%read(trim(filename),model,error)
        call require(error == '', 'import elasticity mesh: '//error)
        allocate(materials(size(model%cell_ids)))
        call collect_physical_group(model,2,cells,nodes,error, &
            name='low_conductivity')
        call require(error == '' .and. size(cells) == 4, &
            'import first material group')
        do i = 1, size(cells)
            p = findloc(model%cell_ids,cells(i),dim=1)
            materials(p)%young = 1d0
        end do
        call collect_physical_group(model,2,cells,nodes,error, &
            name='high_conductivity')
        call require(error == '' .and. size(cells) == 4, &
            'import second material group')
        do i = 1, size(cells)
            p = findloc(model%cell_ids,cells(i),dim=1)
            materials(p)%young = 3d0
        end do
        call collect_physical_group(model,1,cells,nodes,error,name='left')
        call require(error == '', 'import fixed edge')
        condition%field_name = 'u'
        condition%target_ids = nodes
        condition%value = constant_boundary_value(0d0)
        fixed(1) = condition
        condition%component = 2
        condition%target_ids = [model%node_ids(1)]
        fixed(2) = condition
        call collect_physical_group(model,1,cells,nodes,error,name='right')
        call require(error == '', 'import traction edge')
        load%field_name = 'u'
        load%target_ids = cells
        load%flux = constant_boundary_value(0.015d0)
        natural(1) = load
        call assemble_elasticity_2d(model,materials,plane_stress,1d0, &
            [0d0,0d0],'u',0d0,matrix,rhs,error,traction=natural)
        call require(error == '', 'assemble imported elasticity: '//error)
        call map%initialize(model,2,error)
        call require(error == '', 'initialize imported elasticity map')
        call collect_dirichlet_dofs(model,map,'u',fixed,0d0,dofs,values,error)
        call require(error == '', 'imported displacement constraints')
        call apply_dirichlet_dofs(matrix,rhs,dofs,values,constrained,b,error)
        call require(error == '', 'apply imported constraints')
        solver%relative_tolerance = 1d-12
        solver%absolute_tolerance = 1d-13
        call solver%solve(constrained,b,x,info,error)
        call require(error == '' .and. info%converged, &
            'solve imported material patch: '//error)
        do i = 1, size(model%node_ids)
            exact = min(0.015d0*model%coordinates(1,i), &
                0.0075d0+0.005d0*(model%coordinates(1,i)-0.5d0))
            call require(abs(x(2*i-1)-exact) < 1d-10 .and. &
                abs(x(2*i)) < 1d-10, 'material interface displacement')
        end do
        reaction = matmul(csr_to_dense(matrix),x)-rhs
        call require(abs(sum(reaction(1::2))+0.015d0) < 1d-10 .and. &
            abs(sum(reaction(2::2))) < 1d-10, 'imported force balance')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_uniaxial(formulation)
        !! Solve a uniaxial patch with an exact plane stress or strain state.
        integer, intent(in) :: formulation
            !! Plane stress or plane strain.
        type(mesh) :: model
        type(csr_matrix) :: matrix, constrained
        type(isotropic_elastic_material) :: material(1)
        type(neumann_condition) :: natural(1), load
        type(dirichlet_condition) :: fixed(2), condition
        type(nodal_dof_map) :: map
        type(csr_gmres_solver) :: solver
        type(iterative_solver_info) :: info
        real(real64), allocatable :: rhs(:), b(:), x(:), values(:), dense(:,:)
        real(real64), allocatable :: reaction(:)
        real(real64) :: lateral, stress
        integer, allocatable :: dofs(:)
        integer :: i
        character(:), allocatable :: error

        call square_mesh(model)
        material(1)%young = 100d0
        material(1)%poisson = 0.25d0
        stress = 1d0
        lateral = -0.0025d0
        if (formulation == plane_strain) then
            stress = 1d0/(1d0-0.25d0**2)
            lateral = -0.01d0*0.25d0/(1d0-0.25d0)
        end if
        load%field_name = 'u'
        load%component = 1
        load%target_ids = [12_int64,12_int64]
        load%flux = constant_boundary_value(stress)
        natural(1) = load
        call assemble_elasticity_2d(model,material,formulation,2d0, &
            [0d0,0d0],'u',0d0,matrix,rhs,error,traction=natural)
        call require(error == '', 'assemble uniaxial patch: '//error)
        call require(abs(sum(rhs(1::2))-2d0*stress) < 1d-11 .and. &
            maxval(abs(rhs(2::2))) < 1d-12, 'integrated edge traction')
        condition%field_name = 'u'
        condition%component = 1
        condition%target_ids = [10_int64,40_int64]
        condition%value = constant_boundary_value(0d0)
        fixed(1) = condition
        condition%component = 2
        condition%target_ids = [10_int64]
        fixed(2) = condition
        call map%initialize(model,2,error)
        call require(error == '', 'initialize vector DOF map')
        call collect_dirichlet_dofs(model,map,'u',fixed,0d0,dofs,values,error)
        call require(error == '', 'collect vector constraints: '//error)
        call apply_dirichlet_dofs(matrix,rhs,dofs,values,constrained,b,error)
        call require(error == '', 'apply vector constraints: '//error)
        solver%relative_tolerance = 1d-12
        solver%absolute_tolerance = 1d-13
        call solver%solve(constrained,b,x,info,error)
        call require(error == '' .and. info%converged, &
            'uniaxial solve: '//error)
        do i = 1, size(model%node_ids)
            call require(abs(x(2*i-1)-0.01d0*model%coordinates(1,i)) &
                < 1d-10 .and. abs(x(2*i)-lateral*model%coordinates(2,i)) &
                < 1d-10, 'uniaxial analytical displacement')
        end do
        dense = csr_to_dense(matrix)
        reaction = matmul(dense,x)-rhs
        call require(abs(sum(reaction(1::2))+2d0*stress) < 1d-10 .and. &
            abs(sum(reaction(2::2))) < 1d-10, 'force equilibrium')
        call require(maxval(abs(reaction([3,4,5,6,8]))) < 1d-10, &
            'unconstrained residuals vanish')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_loads_and_errors()
        !! Check vector loads, material indexing and invalid input handling.
        type(mesh) :: model, invalid
        type(csr_matrix) :: matrix
        type(isotropic_elastic_material) :: material(1), per_cell(5)
        type(neumann_condition) :: loads(2), condition
        real(real64), allocatable :: rhs(:), dense(:,:), reference(:,:)
        character(:), allocatable :: error

        call square_mesh(model)
        material(1)%young = 10d0
        material(1)%poisson = 0.25d0
        condition%field_name = 'u'
        condition%target_ids = [12_int64]
        condition%flux = constant_boundary_value(3d0)
        loads(1) = condition
        condition%component = 2
        condition%flux = constant_boundary_value(-4d0)
        loads(2) = condition
        call assemble_elasticity_2d(model,material,plane_stress,2d0, &
            [5d0,6d0],'u',0d0,matrix,rhs,error,traction=loads)
        call require(error == '', 'assemble vector loads: '//error)
        call require(abs(sum(rhs(1::2))-16d0) < 1d-11 .and. &
            abs(sum(rhs(2::2))-4d0) < 1d-11, &
            'body force and traction resultants include thickness')
        reference = csr_to_dense(matrix)
        loads(2) = loads(1)
        call assemble_elasticity_2d(model,material,plane_stress,1d0, &
            [0d0,0d0],'u',0d0,matrix,rhs,error,traction=loads)
        call require(index(error,'overlap') > 0 .and. &
            .not. allocated(rhs), 'reject overlapping traction components')
        per_cell = material(1)
        per_cell(1)%young = 20d0
        call assemble_elasticity_2d(model,per_cell,plane_stress,2d0, &
            [0d0,0d0],'u',0d0,matrix,rhs,error)
        call require(error == '', 'assemble per-cell material')
        dense = csr_to_dense(matrix)
        call require(maxval(abs(dense-reference)) > 1d0, &
            'per-cell material affects stiffness')
        per_cell(1)%poisson = 0.5d0
        call assemble_elasticity_2d(model,per_cell,plane_strain,1d0, &
            [0d0,0d0],'u',0d0,matrix,rhs,error)
        call require(len(error) > 0 .and. .not. allocated(rhs), &
            'reject invalid material without partial output')
        call assemble_elasticity_2d(model,material,plane_stress,0d0, &
            [0d0,0d0],'u',0d0,matrix,rhs,error)
        call require(len(error) > 0 .and. .not. allocated(rhs), &
            'reject zero thickness')
        condition%component = 1
        condition%target_ids = [14_int64]
        loads(1) = condition
        call assemble_elasticity_2d(model,material,plane_stress,1d0, &
            [0d0,0d0],'u',0d0,matrix,rhs,error,traction=loads(:1))
        call require(len(error) > 0 .and. .not. allocated(rhs), &
            'reject traction on interior edge')
        condition%target_ids = [999_int64]
        loads(1) = condition
        call assemble_elasticity_2d(model,material,plane_stress,1d0, &
            [0d0,0d0],'u',0d0,matrix,rhs,error,traction=loads(:1))
        call require(len(error) > 0 .and. .not. allocated(rhs), &
            'reject missing traction target')
        invalid = model
        invalid%connectivity(2:3) = [3,2]
        call assemble_elasticity_2d(invalid,material,plane_stress,1d0, &
            [0d0,0d0],'u',0d0,matrix,rhs,error)
        call require(len(error) > 0 .and. .not. allocated(rhs), &
            'reject inverted element')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_quadratic_traction()
        !! Check quadratic edge loads and midpoint conformity.
        type(mesh) :: model, invalid
        type(csr_matrix) :: matrix
        type(isotropic_elastic_material) :: material(1)
        type(neumann_condition) :: natural(1), condition
        real(real64), allocatable :: rhs(:)
        character(:), allocatable :: error
        integer :: i

        model%coordinates = reshape([0d0,0d0,0d0, 1d0,0d0,0d0, &
            1d0,1d0,0d0, 0d0,1d0,0d0, 0.5d0,0d0,0d0, &
            1d0,0.5d0,0d0, 0.5d0,1d0,0d0, 0d0,0.5d0,0d0],[3,8])
        model%node_ids = [(int(i,int64),i=1,8)]
        model%cell_ids = [10_int64,20_int64]
        model%cell_types = [cell_quadrilateral8,cell_line3]
        model%offsets = [1,9,12]
        model%connectivity = [1,2,3,4,5,6,7,8,2,3,6]
        material(1)%young = 10d0
        material(1)%poisson = 0.25d0
        condition%field_name = 'u'
        condition%target_ids = [20_int64]
        condition%flux = constant_boundary_value(6d0)
        natural(1) = condition
        call assemble_elasticity_2d(model,material,plane_stress,1d0, &
            [0d0,0d0],'u',0d0,matrix,rhs,error,traction=natural)
        call require(error == '', 'quadratic traction: '//error)
        call require(maxval(abs(rhs([3,5,11])-[1d0,1d0,4d0])) < 1d-11, &
            'quadratic consistent edge load')
        invalid = model
        invalid%connectivity(11) = 5
        call assemble_elasticity_2d(invalid,material,plane_stress,1d0, &
            [0d0,0d0],'u',0d0,matrix,rhs,error,traction=natural)
        call require(len(error) > 0 .and. .not. allocated(rhs), &
            'reject mismatched boundary midpoint')
        call assemble_elasticity_2d(model,material,plane_stress,1d0, &
            [0d0,0d0],'u',0d0,matrix,rhs,error,traction=natural, &
            boundary_degree=2)
        call require(len(error) > 0 .and. .not. allocated(rhs), &
            'reject low-order quadratic edge integration')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine square_mesh(model)
        !! Unit square with two triangles, two exterior lines and an interior.
        type(mesh), intent(out) :: model
            !! Mesh with distinct external node and cell IDs.
        model%coordinates = reshape([0d0,0d0,0d0, 1d0,0d0,0d0, &
            1d0,1d0,0d0, 0d0,1d0,0d0],[3,4])
        model%node_ids = [10_int64,20_int64,30_int64,40_int64]
        model%cell_ids = [10_int64,11_int64,12_int64,13_int64,14_int64]
        model%cell_types = [cell_triangle,cell_triangle,cell_line, &
            cell_line,cell_line]
        model%offsets = [1,4,7,9,11,13]
        model%connectivity = [1,2,3, 1,3,4, 2,3, 1,2, 1,3]
    end subroutine
! ------------------------------------------------------------------------------
    subroutine require(condition, message)
        !! Stop the test with a diagnostic when a check fails.
        logical, intent(in) :: condition
            !! Expected true condition.
        character(*), intent(in) :: message
            !! Failure description.
        if (.not. condition) then
            write(*,'(a)') 'FAIL: '//message
            error stop 1
        end if
    end subroutine
end program
