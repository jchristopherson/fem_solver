! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_structural_fields
    !! Small-strain solid field recovery at integration points.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use fem_mesh, only : mesh, cell_dimension, cell_triangle, cell_triangle6, &
        cell_quadrilateral, cell_quadrilateral8, cell_quadrilateral9, &
        cell_tetrahedron, cell_tetrahedron10, cell_hexahedron, cell_hexahedron20
    use fem_elements, only : reference_element, create_element
    use fem_quadrature, only : quadrature_rule, create_quadrature
    use fem_mapping, only : map_gradients_2d, map_gradients_3d
    use fem_elasticity, only : plane_stress, plane_strain
    use fem_elasticity_materials, only : elastic_coefficients, &
        elasticity_temperature_data, isotropic_elastic_material
    implicit none
    private
    public :: structural_field_report
    public :: recover_solid_fields

    type :: structural_field_report
        !! Global Cartesian small-strain fields at integration points.
        integer(int64), allocatable, dimension(:) :: cell_ids
            !! External cell ID for each integration point.
        real(real64), allocatable, dimension(:,:) :: positions
            !! Physical positions, shape (3, number of points).
        real(real64), allocatable, dimension(:) :: weights
            !! Positive physical integration weights.
        real(real64), allocatable, dimension(:,:) :: stress
            !! Cauchy stress [xx, yy, zz, xy, yz, xz].
        real(real64), allocatable, dimension(:,:) :: strain
            !! Total strain [xx, yy, zz, gamma_xy, gamma_yz, gamma_xz].
    end type
contains
! ------------------------------------------------------------------------------
    subroutine recover_solid_fields(model, materials, dimension, formulation, &
        state, time, report, error, thickness, temperature_nodes, &
        temperature_function, volume_degree)
        !! Recover small-strain solid stress and total strain or report error.
        !! Planar recovery uses plane stress or plane strain; three-dimensional
        !! recovery ignores formulation. Report arrays are unallocated on error.
        type(mesh), intent(in) :: model
            !! Planar XY or spatial solid mesh, including boundary cells.
        class(*), intent(in), dimension(:) :: materials
            !! Isotropic or anisotropic material array, uniform or per cell.
        integer, intent(in) :: dimension
            !! Two for planar cells or three for spatial solids.
        integer, intent(in) :: formulation
            !! plane_stress or plane_strain for two-dimensional recovery.
        real(real64), intent(in), dimension(:) :: state
            !! Interleaved nodal displacements.
        real(real64), intent(in) :: time
            !! Finite evaluation time for prescribed temperature.
        type(structural_field_report), intent(out) :: report
            !! Integration point fields, empty on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), optional, intent(in) :: thickness
            !! Positive planar thickness, default one.
        real(real64), optional, intent(in), dimension(:) :: temperature_nodes
            !! Nodal prescribed temperatures.
        class(elasticity_temperature_data), optional, intent(in) :: &
            temperature_function
            !! Prescribed temperature callback, exclusive with nodal data.
        integer, optional, intent(in) :: volume_degree
            !! Integration degree from 2 through 13; quadratic cells need 4.
        type(structural_field_report) :: result
        class(reference_element), allocatable :: element
        type(quadrature_rule) :: rule
        real(real64), allocatable, dimension(:) :: shape
        real(real64), allocatable, dimension(:,:) :: ref_grad, grad
        integer, allocatable, dimension(:) :: nodes
        real(real64) :: c(6,6), alpha(6), tref, delta, temperature, h, det
        real(real64) :: strain(6), stress(6), displacement_gradient(3,3)
        real(real64) :: position(3), rhs(3), unknown(3)
        real(real64) :: plane_young, plane_poisson, plane_alpha, factor
        integer, parameter :: a(3) = [1,2,4], z(3) = [3,5,6]
        integer :: degree, cell, kind, npoints, i, j, k, p, nn, material
        integer :: first, count_points
        character(:), allocatable :: data_error
        logical :: isotropic_plane

        call model%validate(error)
        if (len(error) /= 0) return
        if (dimension /= 2 .and. dimension /= 3) then
            error = 'Solid recovery dimension must be two or three'
            return
        end if
        if (dimension == 2) then
            if (formulation /= plane_stress .and. &
                formulation /= plane_strain) then
                error = 'Planar recovery requires plane stress or plane strain'
                return
            end if
            if (any(model%coordinates(3,:) /= 0d0)) then
                error = 'Planar solid coordinates must lie in the XY plane'
                return
            end if
        end if
        if (int(size(state),int64) /= &
            int(dimension,int64)*int(size(model%node_ids),int64) .or. &
            .not. all(ieee_is_finite(state)) .or. &
            .not. all(ieee_is_finite(model%coordinates)) .or. &
            .not. ieee_is_finite(time)) then
            error = 'Solid state, coordinates or time are invalid'
            return
        end if
        if (size(materials) /= 1 .and. &
            size(materials) /= size(model%cell_ids)) then
            error = 'Materials must contain one entry or one per mesh cell'
            return
        end if
        if (present(temperature_nodes) .and. present(temperature_function)) then
            error = 'Supply either nodal temperatures or a temperature callback'
            return
        end if
        if (present(temperature_nodes)) then
            if (size(temperature_nodes) /= size(model%node_ids) .or. &
                .not. all(ieee_is_finite(temperature_nodes))) then
                error = 'Solid nodal temperatures must be finite and nodal'
                return
            end if
        end if
        h = 1d0
        if (present(thickness)) then
            if (dimension /= 2) then
                error = 'Thickness applies only to planar solid recovery'
                return
            end if
            h = thickness
        end if
        if (.not. ieee_is_finite(h) .or. h <= 0d0) then
            error = 'Solid recovery thickness must be finite and positive'
            return
        end if
        degree = 2
        if (any(model%cell_types == cell_triangle6) .or. &
            any(model%cell_types == cell_quadrilateral8) .or. &
            any(model%cell_types == cell_quadrilateral9) .or. &
            any(model%cell_types == cell_tetrahedron10) .or. &
            any(model%cell_types == cell_hexahedron20)) degree = 4
        if (present(volume_degree)) degree = volume_degree
        if (degree < 2 .or. degree > 13) then
            error = 'Solid recovery quadrature degree must be 2 through 13'
            return
        end if
        count_points = 0
        do cell = 1, size(model%cell_ids)
            kind = model%cell_types(cell)
            if (cell_dimension(kind) < dimension) cycle
            if (.not. supported_solid(kind,dimension)) then
                error = 'Unsupported cell in solid recovery mesh'
                return
            end if
            if (degree < 4 .and. quadratic_solid(kind)) then
                error = 'Quadratic solid recovery requires degree at least 4'
                return
            end if
            call create_quadrature(kind,degree,rule,error)
            if (len(error) /= 0) return
            npoints = size(rule%weights)
            if (count_points > huge(count_points)-npoints) then
                error = 'Solid recovery sample count exceeds integer range'
                return
            end if
            count_points = count_points+npoints
        end do
        if (count_points == 0) then
            error = 'Solid recovery requires at least one volume cell'
            return
        end if
        allocate(result%cell_ids(count_points), &
            result%positions(3,count_points),result%weights(count_points), &
            result%stress(6,count_points),result%strain(6,count_points))
        p = 0
        do cell = 1, size(model%cell_ids)
            kind = model%cell_types(cell)
            if (cell_dimension(kind) < dimension) cycle
            material = 1
            if (size(materials) /= 1) material = cell
            isotropic_plane = .false.
            if (dimension == 2 .and. formulation == plane_stress) then
                select type (materials)
                type is (isotropic_elastic_material)
                    isotropic_plane = .true.
                    plane_young = materials(material)%young
                    plane_poisson = materials(material)%poisson
                    plane_alpha = materials(material)%expansion
                    tref = materials(material)%reference_temperature
                    if (.not. all(ieee_is_finite([plane_young, &
                        plane_poisson,plane_alpha,tref])) .or. &
                        plane_young <= 0d0 .or. plane_poisson <= -1d0 .or. &
                        plane_poisson >= 0.5d0) then
                        error = 'Invalid isotropic plane stress material'
                        return
                    end if
                end select
            end if
            if (.not. isotropic_plane) then
                call elastic_coefficients(materials,material,c,alpha,tref,error)
                if (len(error) /= 0) return
            end if
            call create_element(kind,element,error)
            if (len(error) /= 0) return
            call create_quadrature(kind,degree,rule,error)
            if (len(error) /= 0) return
            first = model%offsets(cell)
            nn = model%offsets(cell+1)-first
            nodes = model%connectivity(first:first+nn-1)
            do k = 1, size(rule%weights)
                call element%evaluate(rule%points(:,k),shape,error,ref_grad)
                if (len(error) /= 0) return
                if (dimension == 2) then
                    call map_gradients_2d( &
                        model%coordinates(:2,nodes), &
                        ref_grad, &
                        grad, &
                        det, &
                        error &
                    )
                else
                    call map_gradients_3d( &
                        model%coordinates(:,nodes), &
                        ref_grad, &
                        grad, &
                        det, &
                        error &
                    )
                end if
                if (len(error) /= 0) return
                position = matmul(model%coordinates(:,nodes),shape)
                delta = 0d0
                if (present(temperature_nodes)) then
                    delta = dot_product(shape,temperature_nodes(nodes))-tref
                else if (present(temperature_function)) then
                    call temperature_function%evaluate( &
                        position, &
                        time, &
                        cell, &
                        model%cell_ids(cell), &
                        temperature, &
                        data_error &
                    )
                    if (.not. allocated(data_error)) then
                        error = 'Temperature callback did not return status'
                        return
                    else if (len(data_error) /= 0) then
                        error = 'Temperature callback: '//data_error
                        return
                    end if
                    delta = temperature-tref
                end if
                displacement_gradient = 0d0
                do i = 1, nn
                    do j = 1, dimension
                        displacement_gradient(j,:dimension) = &
                            displacement_gradient(j,:dimension) + &
                            state(dimension*(nodes(i)-1)+j)*grad(i,:)
                    end do
                end do
                strain = [displacement_gradient(1,1), &
                    displacement_gradient(2,2),displacement_gradient(3,3), &
                    displacement_gradient(1,2)+displacement_gradient(2,1), &
                    displacement_gradient(2,3)+displacement_gradient(3,2), &
                    displacement_gradient(1,3)+displacement_gradient(3,1)]
                if (isotropic_plane) then
                    strain(3) = plane_alpha*delta - &
                        plane_poisson/(1d0-plane_poisson)* &
                        (strain(1)+strain(2)-2d0*plane_alpha*delta)
                    factor = plane_young/(1d0-plane_poisson**2)
                    stress = 0d0
                    stress(1) = factor*(strain(1)-plane_alpha*delta + &
                        plane_poisson*(strain(2)-plane_alpha*delta))
                    stress(2) = factor*(strain(2)-plane_alpha*delta + &
                        plane_poisson*(strain(1)-plane_alpha*delta))
                    stress(4) = plane_young/(2d0*(1d0+plane_poisson))*strain(4)
                else if (dimension == 2 .and. formulation == plane_stress) then
                    rhs = matmul(c(z,:),alpha)*delta - matmul(c(z,a),strain(a))
                    call solve_spd_three(c(z,z),rhs,unknown,error)
                    if (len(error) /= 0) return
                    strain(z) = unknown
                    stress = matmul(c,strain-alpha*delta)
                else
                    stress = matmul(c,strain-alpha*delta)
                end if
                p = p+1
                result%cell_ids(p) = model%cell_ids(cell)
                result%positions(:,p) = position
                result%weights(p) = det*rule%weights(k)
                if (dimension == 2) result%weights(p) = result%weights(p)*h
                result%stress(:,p) = stress
                result%strain(:,p) = strain
            end do
        end do
        if (.not. all(ieee_is_finite(result%positions)) .or. &
            .not. all(ieee_is_finite(result%weights)) .or. &
            any(result%weights <= 0d0) .or. &
            .not. all(ieee_is_finite(result%stress)) .or. &
            .not. all(ieee_is_finite(result%strain))) then
            error = 'Solid recovery produced nonfinite or invalid samples'
            return
        end if
        report = result
    end subroutine
! ------------------------------------------------------------------------------
    logical function supported_solid(kind, dimension) result(supported)
        !! Identify the solid cell topologies supported by assembly.
        integer, intent(in) :: kind
            !! Kernel cell type.
        integer, intent(in) :: dimension
            !! Solid dimension, two or three.
        if (dimension == 2) then
            supported = kind == cell_triangle .or. &
                kind == cell_triangle6 .or. kind == cell_quadrilateral .or. &
                kind == cell_quadrilateral8 .or. kind == cell_quadrilateral9
        else
            supported = kind == cell_tetrahedron .or. &
                kind == cell_tetrahedron10 .or. kind == cell_hexahedron .or. &
                kind == cell_hexahedron20
        end if
    end function
! ------------------------------------------------------------------------------
    logical function quadratic_solid(kind) result(quadratic)
        !! Identify quadratic solid topologies.
        integer, intent(in) :: kind
            !! Kernel cell type.
        quadratic = kind == cell_triangle6 .or. &
            kind == cell_quadrilateral8 .or. kind == cell_quadrilateral9 .or. &
            kind == cell_tetrahedron10 .or. kind == cell_hexahedron20
    end function
! ------------------------------------------------------------------------------
    subroutine solve_spd_three(matrix, rhs, solution, error)
        !! Solve a positive-definite three-by-three system, or report failure.
        real(real64), intent(in) :: matrix(3,3)
            !! Symmetric positive-definite matrix.
        real(real64), intent(in) :: rhs(3)
            !! Right-hand side.
        real(real64), intent(out) :: solution(3)
            !! System solution.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64) :: lower(3,3), y(3), scale, value
        integer :: i, j

        error = ''
        solution = 0d0
        lower = 0d0
        scale = maxval(abs(matrix))
        if (.not. ieee_is_finite(scale) .or. scale <= 0d0) then
            error = 'Plane stress material block is invalid'
            return
        end if
        do i = 1, 3
            do j = 1, i
                value = matrix(i,j)/scale - &
                    dot_product(lower(i,:j-1),lower(j,:j-1))
                if (i == j) then
                    if (.not. ieee_is_finite(value) .or. value <= 0d0) then
                        error = 'Plane stress material block is not positive'
                        return
                    end if
                    lower(i,j) = sqrt(value)
                else
                    lower(i,j) = value/lower(j,j)
                end if
            end do
        end do
        do i = 1, 3
            y(i) = (rhs(i)/scale-dot_product(lower(i,:i-1),y(:i-1))) &
                /lower(i,i)
        end do
        do i = 3, 1, -1
            solution(i) = (y(i)-dot_product(lower(i+1:3,i), &
                solution(i+1:3)))/lower(i,i)
        end do
        if (.not. all(ieee_is_finite(solution))) &
            error = 'Plane stress strain is not finite'
    end subroutine
end module
