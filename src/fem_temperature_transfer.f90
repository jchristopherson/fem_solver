! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_temperature_transfer
    !! Transfer scalar finite-element temperatures to structural mesh nodes.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use fem_mesh, only : mesh, cell_dimension, cell_triangle, cell_triangle6, &
        cell_quadrilateral, cell_quadrilateral8, cell_quadrilateral9, &
        cell_tetrahedron, cell_tetrahedron10, cell_hexahedron, cell_hexahedron20
    use fem_elements, only : reference_element, create_element
    use fem_mapping, only : map_gradients_2d, map_gradients_3d
    implicit none
    private
    public :: transfer_temperature_field
contains
! ------------------------------------------------------------------------------
    subroutine transfer_temperature_field(source, source_temperature, target, &
        temperature, gradient, error)
        !! Transfer temperatures and recover Cartesian gradients at target nodes.
        type(mesh), intent(in) :: source
            !! Planar or spatial thermal mesh.
        real(real64), intent(in) :: source_temperature(:)
            !! Thermal solution in source node order.
        type(mesh), intent(in) :: target
            !! Structural mesh whose nodes are to be sampled.
        real(real64), allocatable, intent(out) :: temperature(:)
            !! Temperatures in target node order, unallocated on failure.
        real(real64), allocatable, intent(out) :: gradient(:,:)
            !! Cartesian gradients, shape (3, target nodes), unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), allocatable :: result(:), slopes(:,:), x(:,:), t(:)
        real(real64) :: value, slope(3), sum_value, sum_slope(3), tolerance
        real(real64) :: coordinate_tolerance(3), extent
        integer :: dim, cell, kind, i, j, count, first, last, match, local_node
        logical :: found
        character(64) :: number

        call source%validate(error)
        if (len(error) /= 0) return
        call target%validate(error)
        if (len(error) /= 0) return
        if (size(source_temperature) /= size(source%node_ids)) then
            error = 'Thermal transfer source temperature dimensions differ'
            return
        end if
        if (.not. all(ieee_is_finite(source_temperature)) .or. &
            .not. all(ieee_is_finite(source%coordinates)) .or. &
            .not. all(ieee_is_finite(target%coordinates))) then
            error = 'Thermal transfer inputs must be finite'
            return
        end if
        dim = 0
        do cell = 1, size(source%cell_ids)
            dim = max(dim,cell_dimension(source%cell_types(cell)))
        end do
        if (dim /= 2 .and. dim /= 3) then
            error = 'Thermal transfer requires planar or spatial source cells'
            return
        end if
        do cell = 1, size(source%cell_ids)
            if (cell_dimension(source%cell_types(cell)) /= dim) cycle
            kind = source%cell_types(cell)
            select case (kind)
            case (cell_triangle,cell_triangle6,cell_quadrilateral, &
                cell_quadrilateral8,cell_quadrilateral9,cell_tetrahedron, &
                cell_tetrahedron10,cell_hexahedron,cell_hexahedron20)
            case default
                error = 'Unsupported thermal transfer source cell'
                return
            end select
        end do
        if (dim == 2) then
            extent = maxval(maxval(source%coordinates,dim=2)- &
                minval(source%coordinates,dim=2))
            tolerance = 128d0*epsilon(1d0)*max(tiny(1d0),extent, &
                maxval(abs(source%coordinates(3,:))))
            if (any(abs(source%coordinates(3,:)-source%coordinates(3,1)) > tolerance)) then
                error = 'Planar thermal transfer requires constant source Z'
                return
            end if
        end if
        allocate(result(size(target%node_ids)),slopes(3,size(target%node_ids)))
        do i = 1, size(target%node_ids)
            sum_value = 0d0
            sum_slope = 0d0
            count = 0
            match = 0
            do j = 1, size(source%node_ids)
                if (source%node_ids(j) /= target%node_ids(i)) cycle
                coordinate_tolerance = 8d0*epsilon(1d0)*max(tiny(1d0), &
                    abs(source%coordinates(:,j)),abs(target%coordinates(:,i)))
                if (all(abs(source%coordinates(:,j)-target%coordinates(:,i)) <= &
                    coordinate_tolerance)) then
                    if (match /= 0) then
                        error = 'Thermal transfer matching node is ambiguous'
                        return
                    end if
                    match = j
                end if
            end do
            do cell = 1, size(source%cell_ids)
                kind = source%cell_types(cell)
                if (cell_dimension(kind) /= dim) cycle
                first = source%offsets(cell)
                last = source%offsets(cell+1)-1
                local_node = 0
                if (match /= 0) then
                    local_node = findloc(source%connectivity(first:last),match,dim=1)
                    if (local_node == 0) cycle
                end if
                x = source%coordinates(:,source%connectivity(first:last))
                t = source_temperature(source%connectivity(first:last))
                call sample_cell(kind,x,t,target%coordinates(:,i), &
                    found,value,slope,error,local_node)
                if (len(error) /= 0) return
                if (.not. found) cycle
                if (count > 0) then
                    tolerance = 1d-9*max(1d0,abs(value),abs(sum_value/count))
                    if (abs(value-sum_value/count) > tolerance) then
                        error = 'Thermal transfer is ambiguous at overlapping source cells'
                        return
                    end if
                end if
                count = count+1
                sum_value = sum_value+value
                sum_slope = sum_slope+slope
            end do
            if (count == 0) then
                write(number,'(i0)') i
                error = 'Thermal transfer could not locate target node '//trim(number)
                return
            end if
            result(i) = sum_value/count
            if (match /= 0) result(i) = source_temperature(match)
            slopes(:,i) = sum_slope/count
        end do
        if (.not. all(ieee_is_finite(result)) .or. &
            .not. all(ieee_is_finite(slopes))) then
            error = 'Thermal transfer result is not finite'
            return
        end if
        call move_alloc(result,temperature)
        call move_alloc(slopes,gradient)
        error = ''
    end subroutine
! ------------------------------------------------------------------------------
    subroutine sample_cell(kind, x, temperatures, point, found, value, gradient, &
        error, reference_node)
        !! Invert one source element mapping and evaluate its scalar field.
        integer, intent(in) :: kind
            !! Source cell topology.
        real(real64), intent(in) :: x(:,:)
            !! Source cell coordinates.
        real(real64), intent(in) :: temperatures(:)
            !! Source cell nodal temperatures.
        real(real64), intent(in) :: point(3)
            !! Target Cartesian coordinate.
        logical, intent(out) :: found
            !! True when the point lies in the source element.
        real(real64), intent(out) :: value
            !! Interpolated temperature when found.
        real(real64), intent(out) :: gradient(3)
            !! Cartesian temperature gradient when found.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        integer, intent(in) :: reference_node
            !! Matched local node, or zero to invert the cell mapping.
        class(reference_element), allocatable :: element
        real(real64), allocatable :: ref(:,:), shape(:), deriv(:,:), grads(:,:)
        real(real64) :: position(3), residual(3), step(3), mapped(3), det, scale
        real(real64) :: tolerance(3)
        integer :: dim, iteration, j
        character(:), allocatable :: mapping_error

        found = .false.
        value = 0d0
        gradient = 0d0
        call create_element(kind,element,error)
        if (len(error) /= 0) return
        dim = element%dimension()
        call element%reference_nodes(ref)
        position = 0d0
        if (kind == cell_triangle .or. kind == cell_triangle6) position(:2) = 1d0/3d0
        if (kind == cell_tetrahedron .or. kind == cell_tetrahedron10) position = 0.25d0
        if (reference_node /= 0) position(:dim) = ref(:,reference_node)
        scale = maxval(abs(x-spread(x(:,1),2,size(x,2))))
        tolerance = 1d-10*scale+8d0*epsilon(1d0)* &
            max(tiny(1d0),abs(x(:,1)),abs(point))
        if (dim == 2) then
            if (abs(point(3)-x(3,1)) > tolerance(3)) return
        end if
        do iteration = 1, 40
            call element%evaluate(position(:dim),shape,error,deriv)
            if (len(error) /= 0) return
            if (dim == 2) then
                call map_gradients_2d(x(:2,:),deriv,grads,det,mapping_error)
            else
                call map_gradients_3d(x,deriv,grads,det,mapping_error)
            end if
            if (len(mapping_error) /= 0) then
                if (inside_cell(kind,position(:dim))) &
                    error = 'Invalid thermal transfer source cell: '//mapping_error
                return
            end if
            mapped = x(:,1)
            do j = 2, size(shape)
                mapped = mapped+shape(j)*(x(:,j)-x(:,1))
            end do
            residual = point-mapped
            if (all(abs(residual(:dim)) <= tolerance(:dim))) exit
            step = 0d0
            step(:dim) = matmul(matmul(ref,grads),residual(:dim))
            if (.not. all(ieee_is_finite(step))) return
            position(:dim) = position(:dim)+step(:dim)
            if (maxval(abs(position(:dim))) > 1d6) return
        end do
        if (iteration > 40) return
        if (.not. inside_cell(kind,position(:dim))) return
        value = dot_product(shape,temperatures)
        gradient(:dim) = matmul(temperatures,grads)
        found = .true.
        error = ''
    end subroutine
! ------------------------------------------------------------------------------
    pure logical function inside_cell(kind, position)
        !! Check reference-coordinate bounds with a small boundary tolerance.
        integer, intent(in) :: kind
            !! Source cell topology.
        real(real64), intent(in) :: position(:)
            !! Reference coordinates.
        select case (kind)
        case (cell_triangle,cell_triangle6,cell_tetrahedron,cell_tetrahedron10)
            inside_cell = all(position >= -1d-9) .and. sum(position) <= 1d0+1d-9
        case default
            inside_cell = all(abs(position) <= 1d0+1d-9)
        end select
    end function
end module
