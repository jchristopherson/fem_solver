! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_diffusion_neumann
    !! Gauge handling for steady pure-Neumann diffusion systems.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix, validate_csr_storage, size
    use fem_mesh, only : mesh, cell_triangle, cell_triangle6, &
        cell_quadrilateral, cell_quadrilateral8, cell_quadrilateral9, &
        cell_line, cell_line3, cell_point, cell_tetrahedron, &
        cell_tetrahedron10, cell_hexahedron, cell_hexahedron20
    use fem_mapping, only : map_gradients_2d, map_gradients_3d
    use fem_elements, only : reference_element, create_element
    use fem_quadrature, only : quadrature_rule, create_quadrature
    use fem_dirichlet, only : apply_dirichlet_dofs
    use fem_linear_solvers, only : linear_system_solver, iterative_solver_info
    implicit none
    private
    public :: solve_diffusion_neumann
contains
! ------------------------------------------------------------------------------
    subroutine solve_diffusion_neumann(model, matrix, rhs, solver, solution, &
        info, error, gauge_node_ids, gauge_values, compatibility_tolerance)
        !! Solve a compatible, unconstrained pure-Neumann system. Each
        !! connected component has zero integral mean by default. Supply
        !! one node ID and value per component to override this gauge.
        !! Compatibility and the constant nullspace are checked per component.
        !! The assembled matrix and RHS are preserved; the solution is
        !! unallocated on failure. General Robin or prescribed-value systems
        !! must not be passed to this routine.
        type(mesh), intent(in) :: model
            !! Valid XY triangle/quadrilateral or XYZ tetrahedral/hexahedral
            !! mesh. Every node must belong to a volume cell.
        type(csr_matrix), intent(in) :: matrix
            !! Unconstrained finite CSR diffusion matrix in mesh node order.
        real(real64), intent(in), dimension(:) :: rhs
            !! Finite assembled source and Neumann load in mesh node order.
        class(linear_system_solver), intent(in) :: solver
            !! Kernel solver for the temporarily pinned linear system.
        real(real64), allocatable, intent(out), dimension(:) :: solution
            !! Solution in node order, unallocated on failure.
        type(iterative_solver_info), intent(out) :: info
            !! Diagnostics for the temporarily pinned linear solve.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        integer(int64), optional, intent(in), dimension(:) :: gauge_node_ids
            !! External node IDs, exactly one per component, when overriding
            !! the default mean-zero gauge. Must accompany gauge_values.
        real(real64), optional, intent(in), dimension(:) :: gauge_values
            !! Finite prescribed values corresponding to gauge_node_ids.
        real(real64), optional, intent(in) :: compatibility_tolerance
            !! Relative load compatibility tolerance in [0,1); default 1d-10.
        type(csr_matrix) :: pinned_matrix
        real(real64), allocatable, dimension(:) :: pinned_rhs, x, weights
        real(real64), allocatable, dimension(:) :: max_load, sum_load, sum_abs
        real(real64), allocatable, dimension(:) :: sum_weight, mean, gauges
        real(real64), allocatable, dimension(:,:) :: gradients, ref_grad
        real(real64), allocatable, dimension(:,:) :: volume_values
        real(real64), allocatable, dimension(:,:,:) :: volume_derivatives
        real(real64), allocatable, dimension(:) :: shape
        integer, allocatable, dimension(:) :: parent, rank, component, roots
        integer, allocatable, dimension(:) :: pins, table, nodes
        logical, allocatable, dimension(:) :: used
        class(reference_element), allocatable :: element
        type(quadrature_rule) :: rule
        integer :: n, nc, i, j, k, cell, a, b, root, stat, p, q
        integer :: slot, table_size, node, kind, current_kind, degree
        real(real64) :: det, tol, row_scale, row_sum, row_abs
        logical :: spatial
        character(512) :: message

        error = ''
        info = iterative_solver_info()
        call model%validate(error)
        if (len(error) /= 0) return
        n = size(model%node_ids)
        if (n < 1 .or. n > (huge(n)-1)/2) then
            error = 'Invalid Neumann mesh node count'
            return
        end if
        if (.not. all(ieee_is_finite(model%coordinates))) then
            error = 'Neumann mesh coordinates must be finite'
            return
        end if
        spatial = any(model%cell_types == cell_tetrahedron .or. &
            model%cell_types == cell_tetrahedron10 .or. &
            model%cell_types == cell_hexahedron .or. &
            model%cell_types == cell_hexahedron20)
        if (.not. spatial .and. any(model%coordinates(3,:) /= 0d0)) then
            error = 'Neumann mesh must lie in the global XY plane'
            return
        end if
        if (validate_csr_storage(matrix) /= 0) then
            error = 'Invalid Neumann CSR matrix'
            return
        end if
        if (size(matrix,1) /= n .or. size(matrix,2) /= n .or. &
            size(rhs) /= n) then
            error = 'Neumann system dimensions do not match the mesh'
            return
        end if
        if (.not. all(ieee_is_finite(rhs))) then
            error = 'Neumann loads must be finite'
            return
        end if
        tol = 1d-10
        if (present(compatibility_tolerance)) tol = compatibility_tolerance
        if (.not. ieee_is_finite(tol)) then
            error = 'Compatibility tolerance must be finite'
            return
        end if
        if (tol < 0d0 .or. tol >= 1d0) then
            error = 'Compatibility tolerance must be in [0,1)'
            return
        end if
        if (present(gauge_node_ids) .neqv. present(gauge_values)) then
            error = 'Gauge node IDs and values must be supplied together'
            return
        end if
        allocate(parent(n), rank(n), component(n), roots(n), weights(n), &
            used(n), &
            stat=stat, errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate Neumann workspace: ' // trim(message)
            return
        end if
        parent = [(i,i=1,n)]
        rank = 0
        weights = 0d0
        used = .false.
        current_kind = 0
        do cell = 1, size(model%cell_ids)
            kind = model%cell_types(cell)
            select case (kind)
            case (cell_triangle, cell_triangle6, cell_quadrilateral, &
                cell_quadrilateral8, cell_quadrilateral9, cell_tetrahedron, &
                cell_tetrahedron10, cell_hexahedron, cell_hexahedron20)
                if (spatial .and. (kind == cell_triangle .or. &
                    kind == cell_triangle6 .or. kind == cell_quadrilateral &
                    .or. kind == cell_quadrilateral8)) cycle
                if (spatial .and. kind == cell_quadrilateral9) then
                    error = 'Unsupported boundary cell in 3D Neumann mesh'
                    return
                end if
                nodes = model%connectivity(model%offsets(cell): &
                    model%offsets(cell+1)-1)
                used(nodes) = .true.
                if (kind /= current_kind) then
                    call create_element(kind, element, error)
                    if (len(error) /= 0) return
                    degree = 6
                    if (kind == cell_triangle .or. &
                        kind == cell_tetrahedron) degree = 1
                    call create_quadrature(kind, degree, rule, error)
                    if (len(error) /= 0) return
                    if (allocated(volume_values)) &
                        deallocate(volume_values,volume_derivatives)
                    allocate(volume_values(element%node_count(), &
                        size(rule%weights)), &
                        volume_derivatives(element%node_count(), &
                        element%dimension(),size(rule%weights)))
                    do q = 1, size(rule%weights)
                        call element%evaluate(rule%points(:,q), shape, error, &
                            ref_grad)
                        if (len(error) /= 0) return
                        volume_values(:,q) = shape
                        volume_derivatives(:,:,q) = ref_grad
                    end do
                    current_kind = kind
                end if
                do q = 1, size(rule%weights)
                    if (spatial) then
                        call map_gradients_3d(model%coordinates(:,nodes), &
                            volume_derivatives(:,:,q),gradients,det,error)
                    else
                        call map_gradients_2d(model%coordinates(1:2,nodes), &
                            volume_derivatives(:,:,q),gradients,det,error)
                    end if
                    if (len(error) /= 0) then
                        error = 'Invalid Neumann cell mapping: ' // error
                        return
                    end if
                    weights(nodes) = weights(nodes) + &
                        (det*rule%weights(q))*volume_values(:,q)
                end do
                do i = 2, size(nodes)
                    call merge_nodes(nodes(1),nodes(i))
                end do
            case (cell_point, cell_line, cell_line3)
                cycle
            case default
                error = 'Unsupported cell in Neumann mesh'
                return
            end select
        end do
        if (.not. all(ieee_is_finite(weights)) .or. .not. all(used)) then
            error = 'Every Neumann node must belong to a finite-measure cell'
            return
        end if
        roots = 0
        nc = 0
        do i = 1, n
            root = find_root(i)
            if (roots(root) == 0) then
                nc = nc+1
                roots(root) = nc
            end if
            component(i) = roots(root)
        end do
        allocate(pins(nc), gauges(nc), max_load(nc), sum_load(nc), &
            sum_abs(nc), sum_weight(nc), mean(nc), stat=stat, errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate Neumann component data: ' // trim(message)
            return
        end if
        pins = 0
        gauges = 0d0
        max_load = 0d0
        sum_load = 0d0
        sum_abs = 0d0
        sum_weight = 0d0
        mean = 0d0
        do i = 1, n
            k = component(i)
            if (pins(k) == 0) pins(k) = i
            max_load(k) = max(max_load(k),abs(rhs(i)))
            sum_weight(k) = sum_weight(k)+weights(i)
            row_scale = 0d0
            do p = matrix%row_indices(i), matrix%row_indices(i+1)-1
                j = matrix%column_indices(p)
                if (component(j) /= k .and. matrix%values(p) /= 0d0) then
                    error = 'Neumann matrix couples disconnected components'
                    return
                end if
                row_scale = max(row_scale,abs(matrix%values(p)))
            end do
            if (row_scale == 0d0) then
                error = 'Neumann matrix has a zero row'
                return
            end if
            row_sum = 0d0
            row_abs = 0d0
            do p = matrix%row_indices(i), matrix%row_indices(i+1)-1
                row_sum = row_sum + matrix%values(p)/row_scale
                row_abs = row_abs + abs(matrix%values(p)/row_scale)
            end do
            if (abs(row_sum) > 1024d0*epsilon(1d0)*row_abs) then
                error = 'Neumann matrix does not preserve the constant mode'
                return
            end if
        end do
        if (.not. all(ieee_is_finite(sum_weight)) .or. &
            any(sum_weight <= 0d0)) then
            error = 'Neumann component measure must be finite and positive'
            return
        end if
        do i = 1, n
            k = component(i)
            if (max_load(k) == 0d0) cycle
            sum_load(k) = sum_load(k)+rhs(i)/max_load(k)
            sum_abs(k) = sum_abs(k)+abs(rhs(i)/max_load(k))
        end do
        if (any(abs(sum_load) > tol*sum_abs)) then
            error = 'Neumann loads are incompatible on a connected component'
            return
        end if
        if (present(gauge_node_ids)) then
            if (size(gauge_node_ids) /= nc .or. size(gauge_values) /= nc) then
                error = 'Supply exactly one gauge per connected component'
                return
            end if
            if (.not. all(ieee_is_finite(gauge_values))) then
                error = 'Gauge values must be finite'
                return
            end if
            table_size = 2*n+1
            allocate(table(table_size), stat=stat, errmsg=message)
            if (stat /= 0) then
                error = 'Cannot allocate gauge lookup: ' // trim(message)
                return
            end if
            table = 0
            do i = 1, n
                slot = int(modulo(model%node_ids(i),int(table_size,int64)))+1
                do while (table(slot) /= 0)
                    node = abs(table(slot))
                    if (model%node_ids(node) == model%node_ids(i)) exit
                    slot = mod(slot,table_size)+1
                end do
                if (table(slot) == 0) then
                    table(slot) = i
                else
                    table(slot) = -abs(table(slot))
                end if
            end do
            pins = 0
            do i = 1, nc
                slot = int(modulo(gauge_node_ids(i),int(table_size,int64)))+1
                do while (table(slot) /= 0)
                    node = abs(table(slot))
                    if (model%node_ids(node) == gauge_node_ids(i)) exit
                    slot = mod(slot,table_size)+1
                end do
                if (table(slot) <= 0) then
                    error = 'Gauge node ID is missing or ambiguous'
                    return
                end if
                node = table(slot)
                k = component(node)
                if (pins(k) /= 0) then
                    error = 'More than one gauge targets the same component'
                    return
                end if
                pins(k) = node
                gauges(k) = gauge_values(i)
            end do
        end if
        call apply_dirichlet_dofs(matrix, rhs, pins, gauges, &
            pinned_matrix, pinned_rhs, error)
        if (len(error) /= 0) return
        call solver%solve(pinned_matrix, pinned_rhs, x, info, error)
        if (len(error) /= 0) return
        if (.not. present(gauge_node_ids)) then
            do i = 1, n
                k = component(i)
                mean(k) = mean(k)+(weights(i)/sum_weight(k))*x(i)
            end do
            do i = 1, n
                x(i) = x(i)-mean(component(i))
            end do
            if (.not. all(ieee_is_finite(x))) then
                error = 'Mean-zero Neumann solution is not finite'
                return
            end if
        end if
        call move_alloc(x,solution)
    contains
! ------------------------------------------------------------------------------
        integer function find_root(index) result(root_index)
            !! Find a connected-component representative with path compression.
            integer, intent(in) :: index
                !! One-based node index.
            integer :: cursor, next
            root_index = index
            do while (parent(root_index) /= root_index)
                root_index = parent(root_index)
            end do
            cursor = index
            do while (parent(cursor) /= cursor)
                next = parent(cursor)
                parent(cursor) = root_index
                cursor = next
            end do
        end function
! ------------------------------------------------------------------------------
        subroutine merge_nodes(first, second)
            !! Merge the components containing two volume-cell nodes.
            integer, intent(in) :: first
                !! First node index.
            integer, intent(in) :: second
                !! Second node index.
            a = find_root(first)
            b = find_root(second)
            if (a == b) return
            if (rank(a) < rank(b)) then
                parent(a) = b
            else
                parent(b) = a
                if (rank(a) == rank(b)) rank(a) = rank(a)+1
            end if
        end subroutine
    end subroutine
end module
