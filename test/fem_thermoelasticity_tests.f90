! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module test_temperatures
    !! Test prescribed temperature callbacks.
    use iso_fortran_env, only : real64, int64
    use fem_physics, only : elasticity_temperature_data
    implicit none
    type, extends(elasticity_temperature_data) :: affine_temperature
        !! Temperature 300+2*x, with optional failure.
        logical :: fail = .false.
            !! Request a callback error.
    contains
        procedure :: evaluate => evaluate_temperature
    end type
contains
    subroutine evaluate_temperature(this, position, time, cell_index, cell_id, &
        value, error)
        !! Evaluate the prescribed test temperature.
        class(affine_temperature), intent(in) :: this
            !! Callback data.
        real(real64), intent(in) :: position(3)
            !! Physical evaluation position.
        real(real64), intent(in) :: time
            !! Evaluation time.
        integer, intent(in) :: cell_index
            !! Mesh cell position.
        integer(int64), intent(in) :: cell_id
            !! External cell ID.
        real(real64), intent(out) :: value
            !! Evaluated temperature.
        character(:), allocatable, intent(out) :: error
            !! Empty on success.
        value = 300d0+2d0*position(1)
        error = ''
        if (this%fail) error = 'Requested temperature failure'
    end subroutine
end module

program fem_thermoelasticity_tests
    !! Verify anisotropic and thermal elasticity in two and three dimensions.
    use iso_fortran_env, only : real64, int64
    use linalg_sparse, only : csr_matrix, csr_to_dense
    use fem_kernel, only : mesh, reference_element, create_element, &
        cell_quadrilateral, cell_tetrahedron, cell_tetrahedron10, &
        cell_hexahedron, cell_hexahedron20, cell_triangle, cell_triangle6, &
        cell_quadrilateral8, neumann_condition, constant_boundary_value
    use fem_physics, only : isotropic_elastic_material, &
        anisotropic_elastic_material, assemble_elasticity_2d, &
        assemble_elasticity_3d, plane_stress, plane_strain, &
        assemble_elasticity_mass, constant_diffusion_data, &
        structural_field_report, recover_solid_fields
    use test_temperatures, only : affine_temperature
    implicit none

    call test_planar_thermal()
    call test_solid_elements()
    call test_solid_faces()
    call test_mass()
contains
! ------------------------------------------------------------------------------
    subroutine test_mass()
        !! Check analytical consistent mass for unit square and cube cells.
        type(mesh) :: model
        type(csr_matrix) :: matrix
        type(constant_diffusion_data) :: density
        real(real64), allocatable :: dense(:,:)
        integer :: i, j
        character(:), allocatable :: error

        model%coordinates = reshape([0d0,0d0,0d0, 1d0,0d0,0d0, &
            1d0,1d0,0d0, 0d0,1d0,0d0],[3,4])
        model%node_ids = [(int(i,int64),i=1,4)]
        model%cell_ids = [1_int64]
        model%cell_types = [cell_quadrilateral]
        model%offsets = [1,5]
        model%connectivity = [1,2,3,4]
        density%value = 3d0
        call assemble_elasticity_mass(model,density,2,0d0,matrix,error, &
            thickness=2d0)
        call require(error == '', 'planar consistent mass: '//error)
        dense = csr_to_dense(matrix)
        call require(abs(dense(1,1)-6d0/9d0) < 1d-12 .and. &
            abs(dense(1,3)-6d0/18d0) < 1d-12, 'planar mass entries')
        do i = 1, 4
            do j = 1, 4
                call require(abs(dense(2*i-1,2*j)) < 1d-14, &
                    'planar mass has no cross-component coupling')
            end do
        end do
        call require(abs(sum(dense(1::2,1::2))-6d0) < 1d-12, &
            'planar total mass')
        model%coordinates = reshape([0d0,0d0,0d0, 1d0,0d0,0d0, &
            1d0,1d0,0d0, 0d0,1d0,0d0, 0d0,0d0,1d0, 1d0,0d0,1d0, &
            1d0,1d0,1d0, 0d0,1d0,1d0],[3,8])
        model%node_ids = [(int(i,int64),i=1,8)]
        model%cell_types = [cell_hexahedron]
        model%offsets = [1,9]
        model%connectivity = [(i,i=1,8)]
        call assemble_elasticity_mass(model,density,3,0d0,matrix,error)
        call require(error == '', 'solid consistent mass: '//error)
        dense = csr_to_dense(matrix)
        call require(abs(dense(1,1)-3d0/27d0) < 1d-12 .and. &
            abs(sum(dense(1::3,1::3))-3d0) < 1d-12, &
            'solid mass entries and total')
        density%value = -1d0
        call assemble_elasticity_mass(model,density,3,0d0,matrix,error)
        call require(len(error) > 0 .and. .not. allocated(matrix%values), &
            'invalid mass density returns no matrix')
        density%value = 1d0
        call assemble_elasticity_mass(model,density,2,0d0,matrix,error)
        call require(len(error) > 0 .and. .not. allocated(matrix%values), &
            'mass dimension must match mesh')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_planar_thermal()
        !! Verify plane stress and plane strain reduction with thermal coupling.
        type(mesh) :: model
        type(csr_matrix) :: matrix, other
        type(anisotropic_elastic_material) :: material(1)
        type(isotropic_elastic_material) :: isotropic(1)
        type(affine_temperature) :: callback
        type(structural_field_report) :: recovered
        real(real64), allocatable :: rhs(:), rhs2(:), u(:), dense(:,:)
        real(real64) :: ex, ey, delta, x, y
        integer :: i, mode
        character(:), allocatable :: error

        model%coordinates = reshape([0d0,0d0,0d0, 1d0,0d0,0d0, &
            1d0,1d0,0d0, 0d0,1d0,0d0],[3,4])
        model%node_ids = [1_int64,2_int64,3_int64,4_int64]
        model%cell_ids = [1_int64]
        model%cell_types = [cell_quadrilateral]
        model%offsets = [1,5]
        model%connectivity = [1,2,3,4]
        call material_data(material(1))
        delta = 2d0
        allocate(u(8))
        do mode = plane_stress, plane_strain
            call assemble_elasticity_2d(model,material,mode,1d0,[0d0,0d0], &
                'u',0d0,matrix,rhs,error,temperature_nodes=[302d0,302d0, &
                302d0,302d0])
            call require(error == '', 'planar thermal assembly: '//error)
            dense = csr_to_dense(matrix)
            ex = material(1)%expansion(1)
            ey = material(1)%expansion(2)
            if (mode == plane_strain) then
                ex = ex+(2d0*material(1)%expansion(3)+ &
                    0.5d0*material(1)%expansion(5))/10d0
                ey = ey+material(1)%expansion(3)/12d0
            end if
            do i = 1, 4
                x = model%coordinates(1,i)
                y = model%coordinates(2,i)
                u(2*i-1) = delta*(ex*x+material(1)%expansion(4)*y)
                u(2*i) = delta*ey*y
            end do
            call require(maxval(abs(matmul(dense,u)-rhs)) < 1d-11, &
                'planar free thermal expansion')
            call recover_solid_fields( &
                model, &
                material, &
                2, &
                mode, &
                u, &
                0d0, &
                recovered, &
                error, &
                temperature_nodes=[302d0,302d0,302d0,302d0] &
            )
            call require(error == '', 'recover planar thermal stress: '//error)
            call require(maxval(abs(recovered%stress([1,2,4],:))) < 1d-11, &
                'planar thermal solution has zero in-plane stress')
            if (mode == plane_stress) then
                call require(maxval(abs(recovered%stress)) < 1d-11, &
                    'plane stress recovers zero out-of-plane stresses')
            end if
        end do
        call assemble_elasticity_2d(model,material,plane_stress,1d0, &
            [0d0,0d0],'u',0d0,matrix,rhs,error, &
            temperature_nodes=[300d0,302d0,302d0,300d0])
        call require(error == '', 'planar nodal temperature')
        call assemble_elasticity_2d(model,material,plane_stress,1d0, &
            [0d0,0d0],'u',0d0,other,rhs2,error,temperature_function=callback)
        call require(error == '' .and. maxval(abs(rhs-rhs2)) < 1d-11, &
            'planar callback matches interpolated nodal temperature')
        callback%fail = .true.
        call assemble_elasticity_2d(model,material,plane_stress,1d0, &
            [0d0,0d0],'u',0d0,other,rhs2,error,temperature_function=callback)
        call require(index(error,'Requested') > 0 .and. .not. allocated(rhs2), &
            'temperature callback failure propagates')
        call assemble_elasticity_2d(model,material,plane_stress,1d0, &
            [0d0,0d0],'u',0d0,other,rhs2,error, &
            temperature_nodes=[300d0,302d0,302d0,300d0], &
            temperature_function=callback)
        call require(index(error,'either') > 0 .and. .not. allocated(rhs2), &
            'reject simultaneous temperature inputs')
        material(1)%stiffness(1,2) = 2d0
        call assemble_elasticity_2d(model,material,plane_stress,1d0, &
            [0d0,0d0],'u',0d0,other,rhs2,error)
        call require(index(error,'symmetric') > 0 .and. .not. allocated(rhs2), &
            'reject nonsymmetric anisotropic material')
        material(1)%stiffness(1,2) = 0d0
        material(1)%stiffness(1,1) = -1d0
        call assemble_elasticity_2d(model,material,plane_stress,1d0, &
            [0d0,0d0],'u',0d0,other,rhs2,error)
        call require(index(error,'positive definite') > 0 .and. &
            .not. allocated(rhs2), 'reject indefinite anisotropic material')
        isotropic(1)%young = 10d0
        isotropic(1)%poisson = 0.5d0-2d0*epsilon(1d0)
        call assemble_elasticity_2d(model,isotropic,plane_stress,1d0, &
            [0d0,0d0],'u',0d0,other,rhs2,error)
        call require(error == '', 'near-incompressible plane stress: '//error)
        u(1::2) = model%coordinates(1,:)
        u(2::2) = 0d0
        dense = csr_to_dense(other)
        call require(abs(dot_product(u,matmul(dense,u))-10d0/ &
            (1d0-isotropic(1)%poisson**2)) < 1d-10, &
            'plane stress remains accurate near incompressibility')
        call recover_solid_fields( &
            model, &
            isotropic, &
            2, &
            plane_stress, &
            u, &
            0d0, &
            recovered, &
            error &
        )
        call require(error == '', 'recover near-incompressible plane stress')
        call require(maxval(abs(recovered%stress(1,:)-10d0/ &
            (1d0-isotropic(1)%poisson**2))) < 1d-10, &
            'near-incompressible plane stress recovery is accurate')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_solid_elements()
        !! Check 3D energy, rigid modes and thermal loads for all solid types.
        integer, parameter :: kinds(4) = [cell_tetrahedron, &
            cell_tetrahedron10,cell_hexahedron,cell_hexahedron20]
        type(mesh) :: model
        type(csr_matrix) :: matrix, other
        type(anisotropic_elastic_material) :: material(1)
        type(isotropic_elastic_material) :: isotropic(1)
        type(affine_temperature) :: callback
        type(structural_field_report) :: recovered
        class(reference_element), allocatable :: element
        real(real64), allocatable :: points(:,:), dense(:,:), rhs(:), rhs2(:)
        real(real64), allocatable :: u(:), temperatures(:)
        real(real64) :: volume, expected, strain(6), x, y, z
        integer :: k, i, nn
        character(:), allocatable :: error

        call material_data(material(1))
        strain = [0.02d0,-0.01d0,0.03d0,0.07d0,0.01d0,0.05d0]
        expected = dot_product(strain,matmul(material(1)%stiffness,strain))
        do k = 1, size(kinds)
            call create_element(kinds(k),element,error)
            call require(error == '', 'create solid element')
            call element%reference_nodes(points)
            volume = 1d0/6d0
            if (kinds(k) == cell_hexahedron .or. &
                kinds(k) == cell_hexahedron20) then
                points = (points+1d0)/2d0
                volume = 1d0
            end if
            nn = size(points,2)
            if (allocated(model%coordinates)) then
                deallocate(model%coordinates,model%node_ids,model%cell_ids, &
                    model%cell_types,model%offsets,model%connectivity)
            end if
            model%coordinates = points
            model%node_ids = [(int(i,int64),i=1,nn)]
            model%cell_ids = [1_int64]
            model%cell_types = [kinds(k)]
            model%offsets = [1,nn+1]
            model%connectivity = [(i,i=1,nn)]
            call assemble_elasticity_3d(model,material,[0d0,0d0,0d0], &
                'u',0d0,matrix,rhs,error)
            call require(error == '', 'solid assembly: '//error)
            dense = csr_to_dense(matrix)
            call require(maxval(abs(dense-transpose(dense))) < 1d-10, &
                'solid stiffness symmetry')
            if (allocated(u)) deallocate(u)
            allocate(u(3*nn))
            u(1::3) = 0.02d0*points(1,:)+0.03d0*points(2,:)+ &
                0.01d0*points(3,:)
            u(2::3) = 0.04d0*points(1,:)-0.01d0*points(2,:)+ &
                0.04d0*points(3,:)
            u(3::3) = 0.04d0*points(1,:)-0.03d0*points(2,:)+ &
                0.03d0*points(3,:)
            call require(abs(dot_product(u,matmul(dense,u))-volume*expected) &
                < 1d-10, 'solid anisotropic affine energy')
            call recover_solid_fields( &
                model, &
                material, &
                3, &
                plane_strain, &
                u, &
                0d0, &
                recovered, &
                error &
            )
            call require(error == '', 'recover anisotropic solid: '//error)
            call require(maxval(abs(recovered%strain- &
                spread(strain,2,size(recovered%weights)))) < 1d-10, &
                'recover affine three-dimensional strains')
            call require(maxval(abs(recovered%stress- &
                spread(matmul(material(1)%stiffness,strain),2, &
                size(recovered%weights)))) < 1d-10, &
                'recover anisotropic three-dimensional stresses')
            u(1::3) = 1d0-points(2,:)
            u(2::3) = 2d0+points(1,:)-points(3,:)
            u(3::3) = 3d0+points(2,:)
            call require(maxval(abs(matmul(dense,u))) < 1d-10, &
                'solid rigid motion')
            temperatures = spread(302d0,1,nn)
            call assemble_elasticity_3d(model,material,[0d0,0d0,0d0], &
                'u',0d0,matrix,rhs,error,temperature_nodes=temperatures)
            call require(error == '', 'solid thermal assembly: '//error)
            do i = 1, nn
                x = points(1,i)
                y = points(2,i)
                z = points(3,i)
                u(3*i-2) = 2d0*(material(1)%expansion(1)*x+ &
                    material(1)%expansion(4)*y+material(1)%expansion(6)*z)
                u(3*i-1) = 2d0*(material(1)%expansion(2)*y+ &
                    material(1)%expansion(5)*z)
                u(3*i) = 2d0*material(1)%expansion(3)*z
            end do
            call require(maxval(abs(matmul(csr_to_dense(matrix),u)-rhs)) &
                < 1d-10, 'solid anisotropic free thermal expansion')
            call recover_solid_fields( &
                model, &
                material, &
                3, &
                plane_strain, &
                u, &
                0d0, &
                recovered, &
                error, &
                temperature_nodes=temperatures &
            )
            call require(error == '', 'recover solid thermal stress: '//error)
            call require(maxval(abs(recovered%stress)) < 1d-10, &
                'free thermal expansion has zero recovered solid stress')
            temperatures = 300d0+2d0*points(1,:)
            call assemble_elasticity_3d(model,material,[0d0,0d0,0d0], &
                'u',0d0,matrix,rhs,error,temperature_nodes=temperatures)
            call require(error == '', 'solid nodal temperature')
            call assemble_elasticity_3d(model,material,[0d0,0d0,0d0], &
                'u',0d0,other,rhs2,error,temperature_function=callback)
            call require(error == '' .and. maxval(abs(rhs-rhs2)) < 1d-10, &
                'solid callback matches nodal temperature')
            callback%fail = .true.
            call assemble_elasticity_3d(model,material,[0d0,0d0,0d0], &
                'u',0d0,other,rhs2,error,temperature_function=callback)
            call require(index(error,'Requested') > 0 .and. &
                .not. allocated(rhs2), 'solid callback failure propagates')
            call recover_solid_fields( &
                model, &
                material, &
                3, &
                plane_strain, &
                u, &
                0d0, &
                recovered, &
                error, &
                temperature_function=callback &
            )
            call require(index(error,'Requested') > 0 .and. &
                .not. allocated(recovered%stress), &
                'solid recovery propagates temperature callback errors')
            callback%fail = .false.
            isotropic(1)%young = 10d0
            isotropic(1)%poisson = 0.25d0
            isotropic(1)%expansion = 0.01d0
            isotropic(1)%reference_temperature = 300d0
            temperatures = 302d0
            call assemble_elasticity_3d(model,isotropic,[0d0,0d0,0d0], &
                'u',0d0,matrix,rhs,error,temperature_nodes=temperatures)
            call require(error == '', 'solid isotropic thermal assembly')
            if (k == 3) then
                call require(maxval(abs(rhs(1::3)- &
                    0.1d0*(2d0*points(1,:)-1d0))) < 1d-11 .and. &
                    maxval(abs(rhs(2::3)- &
                    0.1d0*(2d0*points(2,:)-1d0))) < 1d-11 .and. &
                    maxval(abs(rhs(3::3)- &
                    0.1d0*(2d0*points(3,:)-1d0))) < 1d-11, &
                    'fully restrained thermal reactions')
            end if
            u(1::3) = 0.02d0*points(1,:)
            u(2::3) = 0.02d0*points(2,:)
            u(3::3) = 0.02d0*points(3,:)
            call require(maxval(abs(matmul(csr_to_dense(matrix),u)-rhs)) &
                < 1d-10, 'solid isotropic free expansion')
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine material_data(material)
        !! Supply a positive-definite anisotropic material with coupling.
        type(anisotropic_elastic_material), intent(out) :: material
            !! Material in global engineering Voigt order.
        integer :: i
        do i = 1, 6
            material%stiffness(i,i) = real(8+2*i,real64)
        end do
        material%stiffness(3,3) = 8d0
        material%stiffness(4,4) = 4d0
        material%stiffness(5,5) = 3d0
        material%stiffness(6,6) = 5d0
        material%stiffness(1,3) = 2d0
        material%stiffness(3,1) = 2d0
        material%stiffness(2,3) = 1d0
        material%stiffness(3,2) = 1d0
        material%stiffness(1,5) = 0.5d0
        material%stiffness(5,1) = 0.5d0
        material%expansion = [0.01d0,0.02d0,0.03d0,0.004d0,0.005d0,0.006d0]
        material%reference_temperature = 300d0
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_solid_faces()
        !! Check traction resultants and face validation in 3D.
        integer, parameter :: kinds(4) = [cell_tetrahedron, &
            cell_tetrahedron10,cell_hexahedron,cell_hexahedron20]
        integer, parameter :: face_types(4) = [cell_triangle,cell_triangle6, &
            cell_quadrilateral,cell_quadrilateral8]
        integer, parameter :: face_nodes(8,4) = reshape([ &
            1,2,3,0,0,0,0,0, 1,2,3,5,6,7,0,0, &
            1,2,3,4,0,0,0,0, 1,2,3,4,9,10,11,12],[8,4])
        type(mesh) :: model, invalid
        type(csr_matrix) :: matrix
        type(isotropic_elastic_material) :: material(1)
        type(neumann_condition) :: loads(2), condition
        class(reference_element), allocatable :: element
        real(real64), allocatable :: points(:,:), rhs(:)
        real(real64) :: area
        integer :: k, nn, nf, i
        character(:), allocatable :: error

        material(1)%young = 10d0
        material(1)%poisson = 0.25d0
        condition%field_name = 'u'
        condition%target_ids = [20_int64,20_int64]
        condition%flux = constant_boundary_value(2d0)
        loads(1) = condition
        condition%component = 3
        condition%flux = constant_boundary_value(-3d0)
        loads(2) = condition
        do k = 1, 4
            call create_element(kinds(k),element,error)
            call require(error == '', 'create solid traction element')
            call element%reference_nodes(points)
            area = 0.5d0
            if (k > 2) then
                points = (points+1d0)/2d0
                area = 1d0
            end if
            nn = size(points,2)
            nf = 3
            if (k == 2) nf = 6
            if (k == 3) nf = 4
            if (k == 4) nf = 8
            if (allocated(model%coordinates)) then
                deallocate(model%coordinates,model%node_ids,model%cell_ids, &
                    model%cell_types,model%offsets,model%connectivity)
            end if
            model%coordinates = points
            model%node_ids = [(int(i,int64),i=1,nn)]
            model%cell_ids = [10_int64,20_int64]
            model%cell_types = [kinds(k),face_types(k)]
            model%offsets = [1,nn+1,nn+nf+1]
            model%connectivity = [(i,i=1,nn),face_nodes(:nf,k)]
            call assemble_elasticity_3d(model,material,[1d0,2d0,3d0], &
                'u',0d0,matrix,rhs,error,traction=loads)
            call require(error == '', 'solid face loads: '//error)
            if (k <= 2) then
                call require(abs(sum(rhs(1::3))-1d0/6d0-2d0*area) < &
                    1d-10, 'tetrahedral x resultant')
                call require(abs(sum(rhs(3::3))-0.5d0+3d0*area) < &
                    1d-10, 'tetrahedral z resultant')
            else
                call require(abs(sum(rhs(1::3))-1d0-2d0*area) < 1d-10 &
                    .and. abs(sum(rhs(3::3))-3d0+3d0*area) < 1d-10, &
                    'hexahedral force resultants')
            end if
            if (k == 2 .or. k == 4) then
                invalid = model
                invalid%connectivity(nn+corners_for(k)+1) = nn
                call assemble_elasticity_3d(invalid,material,[0d0,0d0,0d0], &
                    'u',0d0,matrix,rhs,error,traction=loads)
                call require(len(error) > 0 .and. .not. allocated(rhs), &
                    'reject mismatched quadratic face')
            end if
        end do
        deallocate(model%coordinates,model%node_ids,model%cell_ids, &
            model%cell_types,model%offsets,model%connectivity)
        model%coordinates = reshape([0d0,0d0,0d0,1d0,0d0,0d0, &
            0d0,1d0,0d0,0d0,0d0,1d0,0d0,0d0,-1d0],[3,5])
        model%node_ids = [(int(i,int64),i=1,5)]
        model%cell_ids = [10_int64,11_int64,20_int64]
        model%cell_types = [cell_tetrahedron,cell_tetrahedron,cell_triangle]
        model%offsets = [1,5,9,12]
        model%connectivity = [1,2,3,4,1,3,2,5,1,2,3]
        call assemble_elasticity_3d(model,material,[0d0,0d0,0d0], &
            'u',0d0,matrix,rhs,error,traction=loads)
        call require(index(error,'exterior') > 0 .and. &
            .not. allocated(rhs), 'reject solid interior face traction')
    end subroutine
! ------------------------------------------------------------------------------
    integer function corners_for(k) result(n)
        !! Return the number of corners on a test face.
        integer, intent(in) :: k
            !! Index of the solid element.
        n = 3
        if (k > 2) n = 4
    end function
! ------------------------------------------------------------------------------
    subroutine require(condition, message)
        !! Stop the test with a diagnostic on failure.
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
