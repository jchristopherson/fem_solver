! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_diffusion
    !! Steady scalar diffusion on planar linear triangles.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix
    use fem_mesh, only : mesh, cell_point, cell_line, cell_triangle
    use fem_elements, only : reference_element, create_element
    use fem_mapping, only : map_gradients_2d
    use fem_quadrature, only : quadrature_rule, create_quadrature
    use fem_assembly, only : nodal_dof_map, csr_assembler
    use fem_boundary_conditions, only : boundary_condition, &
        neumann_condition, robin_condition
    implicit none
    private
    public :: assemble_diffusion
contains
! ------------------------------------------------------------------------------
    subroutine assemble_diffusion(model, conductivity, source, field_name, &
        time, matrix, rhs, error, neumann, robin, boundary_degree)
        !! Assemble -div(k grad u) = source in the global XY plane. Natural
        !! data uses q = n dot (k grad u): Neumann contributes +q to the RHS;
        !! a*u + b*q = g contributes a/b to the matrix and g/b to the RHS.
        !! Point and linear line cells are ignored except when a line is
        !! targeted by a natural condition. Every node must belong to a
        !! triangle; other cell types are rejected. Targeted lines must be
        !! exterior triangle edges. Overlapping descriptions are rejected.
        !! Outputs are empty on error; essential conditions are not applied.
        type(mesh), intent(in) :: model
            !! Valid mesh of counterclockwise linear XY triangles, with
            !! optional point and linear line cells. All z coordinates are 0.
        real(real64), intent(in) :: conductivity
            !! Positive finite constant isotropic conductivity.
        real(real64), intent(in) :: source
            !! Finite constant volumetric source per unit planar area.
        character(*), intent(in) :: field_name
            !! Nonempty scalar field name, matched to natural conditions.
        real(real64), intent(in) :: time
            !! Finite time passed to boundary value evaluations.
        type(csr_matrix), intent(out) :: matrix
            !! Assembled square CSR matrix, empty on failure.
        real(real64), allocatable, intent(out), dimension(:) :: rhs
            !! Assembled nodal RHS, unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        type(neumann_condition), optional, intent(in), dimension(:) :: neumann
            !! Prescribed outward flux descriptions, indexed by line-cell ID.
        type(robin_condition), optional, intent(in), dimension(:) :: robin
            !! Robin descriptions indexed by line-cell ID; b must be nonzero
            !! and all evaluated coefficients and ratios must be finite.
        integer, optional, intent(in) :: boundary_degree
            !! Boundary quadrature exactness degree, 2 to 13; defaults to 2.
            !! Increase it for spatially varying or nonpolynomial data.
        type(nodal_dof_map) :: map
        type(csr_assembler) :: assembler
        class(reference_element), allocatable :: triangle, line
        type(quadrature_rule) :: triangle_rule, line_rule
        real(real64), allocatable, dimension(:) :: values
        real(real64), allocatable, dimension(:,:) :: ref_grad, physical_grad
        real(real64), allocatable, dimension(:,:) :: line_values
        integer, allocatable, dimension(:) :: dofs, id_table
        integer, allocatable, dimension(:) :: edge_a, edge_b, edge_count
        integer, allocatable, dimension(:) :: edge_owner, edge_cell
        logical, allocatable, dimension(:) :: used
        real(real64) :: local_matrix(3,3), local_rhs(3), integrated_shape(3)
        real(real64) :: scaled_gradients(3,2)
        real(real64) :: det, area, reference_area
        integer :: i, j, p, k, cell, first, nodes(3), ntri, nt, edge_size
        integer :: table_size, slot, a, b, degree, owner, stat
        character(512) :: message

        call model%validate(error)
        if (len(error) /= 0) return
        if (.not. ieee_is_finite(conductivity) .or. &
            .not. ieee_is_finite(source) .or. .not. ieee_is_finite(time)) then
            error = 'Diffusion coefficients and time must be finite'
            return
        end if
        if (conductivity <= 0d0 .or. len_trim(field_name) == 0) then
            error = 'Conductivity must be positive and field name nonempty'
            return
        end if
        if (.not. all(ieee_is_finite(model%coordinates))) then
            error = 'Diffusion mesh coordinates must be finite'
            return
        end if
        if (any(model%coordinates(3,:) /= 0d0)) then
            error = 'Diffusion mesh must lie in the global XY plane'
            return
        end if
        degree = 2
        if (present(boundary_degree)) degree = boundary_degree
        if (degree < 2 .or. degree > 13) then
            error = 'Boundary quadrature degree must be between 2 and 13'
            return
        end if
        nt = size(model%cell_ids)
        ntri = count(model%cell_types == cell_triangle)
        if (ntri == 0 .or. size(model%node_ids) == 0) then
            error = 'Diffusion mesh must contain triangles and nodes'
            return
        end if
        if (ntri > (huge(ntri)-1)/6 .or. nt > (huge(nt)-1)/2) then
            error = 'Diffusion mesh exceeds lookup capacity'
            return
        end if
        edge_size = 6*ntri+1
        table_size = 2*nt+1
        allocate(used(size(model%node_ids)), id_table(table_size), &
            edge_a(edge_size), edge_b(edge_size), edge_count(edge_size), &
            edge_owner(edge_size), edge_cell(edge_size), &
            stat=stat, errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate diffusion workspace: ' // trim(message)
            return
        end if
        used = .false.
        id_table = 0
        edge_a = 0
        edge_b = 0
        edge_count = 0
        edge_owner = 0
        edge_cell = 0
        do cell = 1, nt
            slot = int(modulo(model%cell_ids(cell), int(table_size,int64)))+1
            do while (id_table(slot) /= 0)
                i = abs(id_table(slot))
                if (model%cell_ids(i) == model%cell_ids(cell)) exit
                slot = mod(slot,table_size)+1
            end do
            if (id_table(slot) == 0) then
                id_table(slot) = cell
            else
                id_table(slot) = -abs(id_table(slot))
            end if
            select case (model%cell_types(cell))
            case (cell_triangle)
                first = model%offsets(cell)
                nodes = model%connectivity(first:first+2)
                used(nodes) = .true.
                do i = 1, 3
                    a = min(nodes(i),nodes(mod(i,3)+1))
                    b = max(nodes(i),nodes(mod(i,3)+1))
                    slot = edge_slot(a,b)
                    edge_a(slot) = a
                    edge_b(slot) = b
                    edge_count(slot) = edge_count(slot)+1
                end do
            case (cell_point, cell_line)
                cycle
            case default
                error = 'Diffusion supports only linear triangles, ' // &
                    'lines and points'
                return
            end select
        end do
        if (.not. all(used)) then
            error = 'Every diffusion node must belong to a triangle'
            return
        end if
        call map%initialize(model, 1, error)
        if (len(error) /= 0) return
        call assembler%initialize(map%size(), error)
        if (len(error) /= 0) return
        call create_element(cell_triangle, triangle, error)
        if (len(error) /= 0) return
        call create_quadrature(cell_triangle, 1, triangle_rule, error)
        if (len(error) /= 0) return
        integrated_shape = 0d0
        reference_area = sum(triangle_rule%weights)
        do p = 1, size(triangle_rule%weights)
            call triangle%evaluate(triangle_rule%points(:,p), values, &
                error, ref_grad)
            if (len(error) /= 0) return
            integrated_shape = integrated_shape + &
                values*triangle_rule%weights(p)
        end do
        do cell = 1, nt
            if (model%cell_types(cell) /= cell_triangle) cycle
            call map%cell_dofs(cell, dofs, error)
            if (len(error) /= 0) return
            call map_gradients_2d(model%coordinates(1:2,dofs), ref_grad, &
                physical_grad, det, error)
            if (len(error) /= 0) then
                error = 'Invalid diffusion triangle: ' // error
                return
            end if
            area = det*reference_area
            if (area <= 0d0 .or. .not. ieee_is_finite(area)) then
                error = 'Diffusion triangle area is not representable'
                return
            end if
            ! Incorporating area before the dot product avoids squaring
            ! extreme physical gradients or underflowing k*area prematurely.
            scaled_gradients = sqrt(area)*physical_grad
            do j = 1, 3
                do i = 1, 3
                    local_matrix(i,j) = conductivity* &
                        dot_product(scaled_gradients(i,:),scaled_gradients(j,:))
                end do
            end do
            local_rhs = source*(det*integrated_shape)
            call assembler%add(dofs, error, local_matrix, local_rhs)
            if (len(error) /= 0) return
        end do
        call create_element(cell_line, line, error)
        if (len(error) /= 0) return
        call create_quadrature(cell_line, degree, line_rule, error)
        if (len(error) /= 0) return
        allocate(line_values(2,size(line_rule%weights)))
        do p = 1, size(line_rule%weights)
            call line%evaluate(line_rule%points(:,p), values, error)
            if (len(error) /= 0) return
            line_values(:,p) = values
        end do
        owner = 0
        if (present(neumann)) then
            do k = 1, size(neumann)
                owner = owner+1
                call add_natural(neumann(k), owner)
                if (len(error) /= 0) return
            end do
        end if
        if (present(robin)) then
            do k = 1, size(robin)
                owner = owner+1
                call add_natural(robin(k), owner)
                if (len(error) /= 0) return
            end do
        end if
        call assembler%finalize(matrix, rhs, error)
    contains
! ------------------------------------------------------------------------------
        integer function edge_slot(first_node, second_node) result(index)
            !! Find the hash slot for an ordered pair of node indices.
            integer, intent(in) :: first_node
                !! Smaller one-based node index.
            integer, intent(in) :: second_node
                !! Larger one-based node index.
            index = int(modulo(int(first_node,int64)*2147483647_int64 + &
                int(second_node,int64), int(edge_size,int64)))+1
            do while (edge_a(index) /= 0)
                if (edge_a(index) == first_node .and. &
                    edge_b(index) == second_node) exit
                index = mod(index,edge_size)+1
            end do
        end function
! ------------------------------------------------------------------------------
        subroutine add_natural(condition, condition_number)
            !! Validate one description and add its exterior edge integrals.
            class(boundary_condition), intent(in) :: condition
                !! Neumann or Robin condition for this scalar field.
            integer, intent(in) :: condition_number
                !! Unique description number for overlap detection.
            real(real64) :: position(3), edge_matrix(2,2), edge_rhs(2)
            real(real64) :: length, weight, flux, coefficient, av, bv, gv
            integer :: target, index, edge, q, m, n, edge_nodes(2)

            call condition%validate(error)
            if (len(error) /= 0) return
            if (trim(condition%field_name) /= trim(field_name) .or. &
                condition%component /= 1) then
                error = 'Natural condition must match the scalar field'
                return
            end if
            do target = 1, size(condition%target_ids)
                index = int(modulo(condition%target_ids(target), &
                    int(table_size,int64)))+1
                do while (id_table(index) /= 0)
                    edge = abs(id_table(index))
                    if (model%cell_ids(edge) == &
                        condition%target_ids(target)) exit
                    index = mod(index,table_size)+1
                end do
                if (id_table(index) <= 0) then
                    error = 'Natural boundary cell ID is missing or ambiguous'
                    return
                end if
                edge = id_table(index)
                if (model%cell_types(edge) /= cell_line) then
                    error = 'Natural boundary target must be a linear line cell'
                    return
                end if
                edge_nodes = model%connectivity( &
                    model%offsets(edge):model%offsets(edge)+1)
                index = edge_slot(minval(edge_nodes),maxval(edge_nodes))
                if (edge_count(index) /= 1) then
                    error = 'Natural boundary target is not an exterior edge'
                    return
                end if
                if (edge_owner(index) /= 0) then
                    if (edge_owner(index) == condition_number .and. &
                        edge_cell(index) == edge) cycle
                    error = 'Natural boundary descriptions overlap on an edge'
                    return
                end if
                edge_owner(index) = condition_number
                edge_cell(index) = edge
                length = norm2(model%coordinates(1:2,edge_nodes(2))- &
                    model%coordinates(1:2,edge_nodes(1)))
                if (.not. ieee_is_finite(length) .or. length <= 0d0) then
                    error = 'Natural boundary edge length must be ' // &
                        'finite and positive'
                    return
                end if
                edge_matrix = 0d0
                edge_rhs = 0d0
                do q = 1, size(line_rule%weights)
                    position = matmul(model%coordinates(:,edge_nodes), &
                        line_values(:,q))
                    weight = (length/2d0)*line_rule%weights(q)
                    if (.not. all(ieee_is_finite(position)) .or. &
                        .not. ieee_is_finite(weight) .or. weight <= 0d0) then
                        error = 'Natural boundary mapping is not representable'
                        return
                    end if
                    coefficient = 0d0
                    select type (condition)
                    type is (neumann_condition)
                        flux = condition%flux%evaluate(position,time)
                    type is (robin_condition)
                        av = condition%a%evaluate(position,time)
                        bv = condition%b%evaluate(position,time)
                        gv = condition%g%evaluate(position,time)
                        if (.not. ieee_is_finite(av) .or. &
                            .not. ieee_is_finite(bv) .or. &
                            .not. ieee_is_finite(gv)) then
                            error = 'Robin coefficients must be finite'
                            return
                        end if
                        if (bv == 0d0) then
                            error = 'Robin coefficient b must be nonzero'
                            return
                        end if
                        if (abs(bv) < 1d0) then
                            if (abs(av) > huge(av)*abs(bv) .or. &
                                abs(gv) > huge(gv)*abs(bv)) then
                                error = 'Robin coefficient ratio is not finite'
                                return
                            end if
                        end if
                        coefficient = av/bv
                        flux = gv/bv
                    class default
                        error = 'Unsupported natural boundary condition'
                        return
                    end select
                    if (.not. ieee_is_finite(flux) .or. &
                        .not. ieee_is_finite(coefficient)) then
                        error = 'Natural boundary data must be finite'
                        return
                    end if
                    do m = 1, 2
                        edge_rhs(m) = edge_rhs(m) + &
                            weight*flux*line_values(m,q)
                        do n = 1, 2
                            edge_matrix(m,n) = edge_matrix(m,n) + &
                                weight*coefficient*line_values(m,q)* &
                                line_values(n,q)
                        end do
                    end do
                end do
                call map%cell_dofs(edge, dofs, error)
                if (len(error) /= 0) return
                call assembler%add(dofs, error, edge_matrix, edge_rhs)
                if (len(error) /= 0) return
            end do
        end subroutine
    end subroutine
end module
