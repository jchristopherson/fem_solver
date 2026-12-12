! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program fem_temperature_transfer_tests
    !! Test thermal transfer and structural thermal loading.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use linalg_sparse, only : csr_matrix, matmul
    use fem_kernel, only : mesh, reference_element, create_element, &
        cell_dimension, cell_line, cell_triangle, cell_triangle6, &
        cell_quadrilateral, cell_quadrilateral8, cell_quadrilateral9, &
        cell_tetrahedron, cell_tetrahedron10, cell_hexahedron, cell_hexahedron20, &
        constraint_manager, csr_gmres_solver, iterative_solver_info
    use fem_physics, only : transfer_temperature_field, beam_section, &
        beam_timoshenko, beam_euler_bernoulli, assemble_beam_3d, &
        isotropic_elastic_material, assemble_shell_3d, assemble_elasticity_3d, &
        thermal_problem, constant_diffusion_data, assemble_thermal_conduction
    implicit none
    integer :: kind
    integer, parameter :: kinds(9) = [cell_triangle,cell_triangle6, &
        cell_quadrilateral,cell_quadrilateral8,cell_quadrilateral9, &
        cell_tetrahedron,cell_tetrahedron10,cell_hexahedron,cell_hexahedron20]

    do kind = 1, size(kinds)
        call test_topology(kinds(kind))
    end do
    call test_structures()
    call test_shared_gradient()
    call test_coordinate_scale()
    call test_heat_solve()
contains
! ------------------------------------------------------------------------------
    subroutine test_coordinate_scale()
        !! Avoid false node matches when another coordinate has a large origin.
        type(mesh) :: source, target
        real(real64), allocatable :: values(:), result(:), gradient(:,:)
        character(:), allocatable :: error

        call setup_source(cell_hexahedron,source)
        source%coordinates(1,:) = source%coordinates(1,:)+1d8
        values = 20d0+2d0*(source%coordinates(1,:)-1d8)+ &
            3d0*source%coordinates(2,:)+4d0*source%coordinates(3,:)
        target = source
        target%coordinates(3,1) = target%coordinates(3,1)+1d-7
        call transfer_temperature_field(source,values,target,result,gradient,error)
        call require(error == '', 'large-origin transfer: '//error)
        call require(abs(result(1)-(values(1)+4d-7)) < 1d-9, &
            'different nodes are not matched across coordinate scales')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_heat_solve()
        !! Transfer a solved three-dimensional conduction field to a beam.
        type(thermal_problem) :: thermal
        type(mesh) :: beam
        type(beam_section) :: section
        type(constraint_manager) :: constraints
        type(csr_gmres_solver) :: solver
        type(iterative_solver_info) :: info
        type(csr_matrix) :: conductivity, reduced, stiffness
        real(real64), allocatable :: rhs(:), offset(:), reduced_rhs(:), free(:)
        real(real64), allocatable :: solution(:), temp(:), gradient(:,:), load(:)
        real(real64), allocatable :: fixed_values(:)
        integer, allocatable :: fixed(:), offsets(:)
        integer :: i, j, nfixed
        character(:), allocatable :: error

        call setup_source(cell_hexahedron20,thermal%model)
        thermal%field_name = 'temperature'
        allocate(thermal%conductivity,source=constant_diffusion_data(1d0))
        allocate(thermal%source,source=constant_diffusion_data(0d0))
        call assemble_thermal_conduction(thermal,0d0,conductivity,rhs,error)
        call require(error == '', 'assemble source heat equation: '//error)
        nfixed = count(abs(thermal%model%coordinates(1,:)) > 0.9d0)
        allocate(fixed(nfixed),fixed_values(nfixed),offsets(nfixed+1))
        j = 0
        do i = 1, size(thermal%model%node_ids)
            if (abs(thermal%model%coordinates(1,i)) < 0.9d0) cycle
            j = j+1
            fixed(j) = i
            fixed_values(j) = 20d0+2d0*thermal%model%coordinates(1,i)
        end do
        offsets = 1
        call constraints%initialize_relations(size(thermal%model%node_ids), &
            fixed,fixed_values,offsets,[integer ::],[real(real64) ::],error)
        call require(error == '', 'heat boundary constraints: '//error)
        allocate(free(constraints%free_size()),source=0d0)
        call constraints%expand(free,offset,error)
        call require(error == '', 'expand heat boundary values: '//error)
        call constraints%reduce_matrix(conductivity,reduced,error)
        call require(error == '', 'reduce heat matrix: '//error)
        call constraints%reduce_vector(rhs-matmul(conductivity,offset),reduced_rhs,error)
        call require(error == '', 'reduce heat load: '//error)
        solver%relative_tolerance = 1d-12
        call solver%solve(reduced,reduced_rhs,free,info,error)
        call require(error == '', 'solve heat equation: '//error)
        call constraints%expand(free,solution,error)
        call require(error == '', 'expand heat solution: '//error)
        call require(maxval(abs(solution-20d0- &
            2d0*thermal%model%coordinates(1,:))) < 1d-9, 'heat solution')
        beam%coordinates = reshape([-0.5d0,0d0,0d0,0.5d0,0d0,0d0],[3,2])
        beam%node_ids = [100_int64,101_int64]
        beam%cell_ids = [1_int64]
        beam%cell_types = [cell_line]
        beam%offsets = [1,3]
        beam%connectivity = [1,2]
        call transfer_temperature_field(thermal%model,solution,beam,temp,gradient,error)
        call require(error == '', 'transfer solved heat field: '//error)
        section%young = 100d0
        section%shear = 40d0
        section%area = 3d0
        section%iy = 2d0
        section%iz = 4d0
        section%torsion_constant = 1d0
        section%orientation = [0d0,1d0,0d0]
        section%expansion = 0.01d0
        section%reference_temperature = 10d0
        call assemble_beam_3d(beam,[section],beam_euler_bernoulli,stiffness, &
            load,error,temperature_nodes=temp,temperature_gradients=gradient)
        call require(error == '' .and. abs(load(7)-30d0) < 1d-9, &
            'beam thermal load from solved heat field')
        load(1) = 0d0
        load(7) = 0d0
        call require(maxval(abs(load)) < 1d-9, 'no spurious beam thermal bending')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine setup_source(kind, model)
        !! Construct an undistorted source cell in its reference coordinates.
        integer, intent(in) :: kind
            !! Thermal cell topology.
        type(mesh), intent(out) :: model
            !! One-cell thermal mesh.
        class(reference_element), allocatable :: element
        real(real64), allocatable :: nodes(:,:)
        integer :: i, dim
        character(:), allocatable :: error

        call create_element(kind,element,error)
        call require(error == '', 'create thermal source element')
        call element%reference_nodes(nodes)
        dim = cell_dimension(kind)
        allocate(model%coordinates(3,size(nodes,2)),source=0d0)
        model%coordinates(:dim,:) = nodes
        model%node_ids = [(int(i,int64),i=1,size(nodes,2))]
        model%cell_ids = [1_int64]
        model%cell_types = [kind]
        model%offsets = [1,size(nodes,2)+1]
        model%connectivity = [(i,i=1,size(nodes,2))]
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_topology(kind)
        !! Check matching and interpolated values for a source topology.
        integer, intent(in) :: kind
            !! Thermal cell topology.
        type(mesh) :: source, target
        real(real64), allocatable :: values(:), result(:), gradient(:,:)
        real(real64) :: expected_gradient(3)
        integer :: i, n, dim
        character(:), allocatable :: error

        call setup_source(kind,source)
        source%coordinates(1,:) = source%coordinates(1,:)* &
            (1d0+0.08d0*source%coordinates(2,:))
        target = source
        n = size(source%node_ids)
        dim = cell_dimension(kind)
        target%coordinates(:,1) = sum(source%coordinates,dim=2)/real(n,real64)
        allocate(values(n))
        values = 20d0+2d0*source%coordinates(1,:)+ &
            3d0*source%coordinates(2,:)+4d0*source%coordinates(3,:)
        expected_gradient = [2d0,3d0,0d0]
        if (dim == 3) expected_gradient(3) = 4d0
        call transfer_temperature_field(source,values,target,result,gradient,error)
        call require(error == '', 'transfer source topology: '//error)
        do i = 1, n
            call require(abs(result(i)-(20d0+dot_product(expected_gradient, &
                target%coordinates(:,i)))) < 1d-9, 'transferred affine temperature')
            call require(maxval(abs(gradient(:,i)-expected_gradient)) < 1d-9, &
                'transferred affine gradient')
        end do
        target%coordinates(1,1) = 10d0
        call transfer_temperature_field(source,values,target,result,gradient,error)
        call require(len(error) > 0 .and. .not. allocated(result) .and. &
            .not. allocated(gradient), 'outside target is rejected')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_shared_gradient()
        !! Average gradients from both source cells at a shared node.
        type(mesh) :: source, target
        real(real64), allocatable :: result(:), gradient(:,:)
        character(:), allocatable :: error

        source%coordinates = reshape([0d0,0d0,0d0, 1d0,0d0,0d0, &
            2d0,0d0,0d0, 0d0,1d0,0d0, 1d0,1d0,0d0, &
            2d0,1d0,0d0],[3,6])
        source%node_ids = [1_int64,2_int64,3_int64,4_int64,5_int64,6_int64]
        source%cell_ids = [1_int64,2_int64]
        source%cell_types = [cell_quadrilateral,cell_quadrilateral]
        source%offsets = [1,5,9]
        source%connectivity = [1,2,5,4,2,3,6,5]
        target = source
        call transfer_temperature_field(source,[0d0,1d0,3d0,0d0,1d0,3d0], &
            target,result,gradient,error)
        call require(error == '', 'shared-node transfer: '//error)
        call require(abs(gradient(1,2)-1.5d0) < 1d-10, &
            'shared-node gradients are averaged')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_structures()
        !! Feed a volumetric thermal field into beam, shell and solid assembly.
        type(mesh) :: source, beam, shell
        type(beam_section) :: section
        type(isotropic_elastic_material) :: material
        type(csr_matrix) :: matrix, other
        class(reference_element), allocatable :: element
        real(real64), allocatable :: nodes(:,:), values(:), temp(:), grad(:,:)
        real(real64), allocatable :: rhs(:), expected(:), shell_gradient(:)
        real(real64) :: directors(3,8), resultants(4,1), expected_beam(12)
        integer :: i, formulation
        character(:), allocatable :: error

        call setup_source(cell_hexahedron20,source)
        values = 20d0+2d0*source%coordinates(1,:)+ &
            3d0*source%coordinates(2,:)+4d0*source%coordinates(3,:)
        call transfer_temperature_field(source,values,source,temp,grad,error)
        call require(error == '', 'solid temperature transfer: '//error)
        material%young = 100d0
        material%poisson = 0.25d0
        material%expansion = 0.01d0
        material%reference_temperature = 10d0
        call assemble_elasticity_3d(source,[material],[0d0,0d0,0d0], &
            'u',0d0,matrix,rhs,error,temperature_nodes=temp)
        call require(error == '', 'solid transferred thermal assembly: '//error)
        call assemble_elasticity_3d(source,[material],[0d0,0d0,0d0], &
            'u',0d0,other,expected,error,temperature_nodes=values)
        call require(error == '' .and. maxval(abs(rhs-expected)) < 1d-10, &
            'solid receives transferred temperature')

        beam%coordinates = reshape([-0.5d0,0d0,0d0,0.5d0,0d0,0d0],[3,2])
        beam%node_ids = [100_int64,101_int64]
        beam%cell_ids = [1_int64]
        beam%cell_types = [cell_line]
        beam%offsets = [1,3]
        beam%connectivity = [1,2]
        section%young = 100d0
        section%shear = 40d0
        section%area = 3d0
        section%iy = 2d0
        section%iz = 4d0
        section%torsion_constant = 1d0
        section%shear_area_y = 2d0
        section%shear_area_z = 2d0
        section%orientation = [0d0,1d0,0d0]
        section%expansion = 0.01d0
        section%reference_temperature = 10d0
        call transfer_temperature_field(source,values,beam,temp,grad,error)
        call require(error == '', 'beam temperature transfer: '//error)
        resultants(:,1) = [30d0,0d0,8d0,-12d0]
        do formulation = beam_timoshenko, beam_euler_bernoulli
            call assemble_beam_3d(beam,[section],formulation,matrix,rhs,error, &
                temperature_nodes=temp,temperature_gradients=grad)
            call require(error == '', 'beam transferred thermal assembly: '//error)
            call assemble_beam_3d(beam,[section],formulation,other,expected,error, &
                thermal_resultants=resultants)
            call require(error == '' .and. maxval(abs(rhs-expected)) < 1d-9, &
                'beam thermal field produces analytical resultants')
        end do
        beam%coordinates = reshape([0d0,-0.5d0,0d0,0d0,0.5d0,0d0],[3,2])
        section%orientation = [-1d0,0d0,0d0]
        grad = spread([-3d0,2d0,4d0],2,2)
        call assemble_beam_3d(beam,[section],beam_euler_bernoulli,matrix,rhs,error, &
            temperature_nodes=temp,temperature_gradients=grad)
        expected_beam = [0d0,-30d0,0d0,8d0,0d0,12d0, &
            0d0,30d0,0d0,-8d0,0d0,-12d0]
        call require(error == '' .and. maxval(abs(rhs-expected_beam)) < 1d-9, &
            'beam thermal gradients follow the rotated section frame')
        beam%coordinates = reshape([-0.5d0,0d0,0d0,0.5d0,0d0,0d0],[3,2])
        section%orientation = [0d0,1d0,0d0]
        values = values+2d0*source%coordinates(1,:)*source%coordinates(2,:)
        call transfer_temperature_field(source,values,beam,temp,grad,error)
        call require(error == '', 'beam varying-gradient transfer: '//error)
        call assemble_beam_3d(beam,[section],beam_euler_bernoulli,matrix,rhs,error, &
            temperature_nodes=temp,temperature_gradients=grad)
        expected_beam = [-30d0,-8d0,0d0,0d0,-8d0,8d0, &
            30d0,8d0,0d0,0d0,8d0,-16d0]
        call require(error == '' .and. maxval(abs(rhs-expected_beam)) < 1d-9, &
            'beam linearly varying thermal gradient gives consistent loads')
        call assemble_beam_3d(beam,[section],beam_euler_bernoulli,matrix,rhs,error, &
            thermal_resultants=resultants,temperature_nodes=temp)
        call require(len(error) > 0 .and. .not. allocated(rhs), &
            'beam rejects simultaneous thermal inputs')
        call assemble_beam_3d(beam,[section],beam_euler_bernoulli,matrix,rhs,error, &
            temperature_gradients=grad)
        call require(len(error) > 0 .and. .not. allocated(rhs), &
            'beam rejects gradient without temperature')
        values = 20d0+2d0*source%coordinates(1,:)+ &
            3d0*source%coordinates(2,:)+4d0*source%coordinates(3,:)
        call create_element(cell_quadrilateral8,element,error)
        call element%reference_nodes(nodes)
        allocate(shell%coordinates(3,8))
        shell%coordinates(1:2,:) = 0.5d0*nodes
        shell%coordinates(3,:) = 0.25d0
        shell%node_ids = [(int(i+100,int64),i=1,8)]
        shell%cell_ids = [1_int64]
        shell%cell_types = [cell_quadrilateral8]
        shell%offsets = [1,9]
        shell%connectivity = [(i,i=1,8)]
        directors = spread([0d0,0d0,1d0],2,8)
        call transfer_temperature_field(source,values,shell,temp,grad,error)
        call require(error == '', 'shell temperature transfer: '//error)
        shell_gradient = grad(3,:)
        call assemble_shell_3d(shell,directors,[0.1d0],[material],matrix,rhs,error, &
            temperature_nodes=temp,temperature_gradient_nodes=shell_gradient)
        call require(error == '', 'shell transferred thermal assembly: '//error)
        call assemble_shell_3d(shell,directors,[0.1d0],[material],other,expected,error, &
            temperature_nodes=21d0+2d0*shell%coordinates(1,:)+ &
            3d0*shell%coordinates(2,:),temperature_gradient_nodes=spread(4d0,1,8))
        call require(error == '' .and. maxval(abs(rhs-expected)) < 1d-9, &
            'shell receives transferred temperature and thickness gradient')
        values(1) = ieee_value(0d0,ieee_quiet_nan)
        call transfer_temperature_field(source,values,shell,temp,grad,error)
        call require(len(error) > 0 .and. .not. allocated(temp) .and. &
            .not. allocated(grad), 'nonfinite source temperature is rejected')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine require(condition, message)
        !! Stop when a test condition fails.
        logical, intent(in) :: condition
            !! Condition expected to be true.
        character(*), intent(in) :: message
            !! Failure diagnostic.
        if (.not. condition) then
            write(*,*) message
            error stop 1
        end if
    end subroutine
end program
