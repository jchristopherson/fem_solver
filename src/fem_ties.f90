! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_ties
    !! Perfect bonds between bodies whose meshes do not share nodes.
    !!
    !! Each slave node is projected onto the closest master face, and its
    !! DOFs then follow the master shape functions at that point. The tie is
    !! purely kinematic, so it introduces no penalty stiffness to choose.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use fem_mesh, only : mesh, cell_dimension, cell_line, cell_line3, &
        cell_triangle, cell_triangle6, cell_quadrilateral, &
        cell_quadrilateral8, cell_quadrilateral9
    use fem_elements, only : reference_element, create_element
    use fem_assembly, only : nodal_dof_map
    use fem_constraints, only : constraint_manager
    implicit none
    private
    public :: bonded_tie
    public :: create_bonded_tie
    public :: initialize_tied_constraints

    type :: bonded_tie
        !! Interpolation of tied slave nodes from master-face nodes.
        integer, allocatable, dimension(:) :: slaves
            !! Mesh node index of each tied slave node.
        integer, allocatable, dimension(:) :: offsets
            !! Start of each slave in MASTERS, plus the final end position.
        integer, allocatable, dimension(:) :: masters
            !! Concatenated mesh node indices of the master nodes.
        real(real64), allocatable, dimension(:) :: weights
            !! Master shape-function values; they sum to one for each slave.
        integer, allocatable, dimension(:) :: faces
            !! Mesh cell index of the master face used by each slave.
        real(real64), allocatable, dimension(:) :: gaps
            !! Distance from each slave node to its master face.
        integer, allocatable, dimension(:) :: untied
            !! Candidate node indices with no master face within tolerance.
    end type

    type :: element_holder
        !! Owns one reference element.
        class(reference_element), allocatable :: item
            !! Reference element; unallocated until its type is needed.
    end type

    type :: face_bins
        !! Uniform grid of master-face bounding boxes.
        real(real64), dimension(3) :: origin = 0d0
            !! Lower corner of the grid.
        real(real64) :: width = 1d0
            !! Edge length of every bin.
        integer, dimension(3) :: counts = 1
            !! Number of bins along each axis.
        integer, allocatable, dimension(:) :: offsets
            !! Start of each bin in FACES, plus the final end position.
        integer, allocatable, dimension(:) :: faces
            !! Positions in the master list, grouped by bin.
    end type
contains
! ------------------------------------------------------------------------------
    subroutine create_bonded_tie(model, master_cells, slave_nodes, tolerance, &
        tie, error)
        !! Bond slave nodes to the closest point on a set of master faces.
        !!
        !! Slave nodes farther than TOLERANCE from every master face remain
        !! free, so the surfaces may overlap only partially. Nodes that
        !! already belong to a master face are bonded by the shared mesh and
        !! are skipped. An interface without any tied or shared node is an
        !! error. The components of TIE are unallocated on failure.
        type(mesh), intent(in) :: model
            !! Valid mesh containing both bodies.
        integer(int64), intent(in), dimension(:) :: master_cells
            !! External IDs of the master faces, or edges of a planar mesh.
        integer(int64), intent(in), dimension(:) :: slave_nodes
            !! External IDs of the candidate slave nodes.
        real(real64), intent(in) :: tolerance
            !! Positive largest distance, in mesh units, that is bonded.
        type(bonded_tie), intent(out) :: tie
            !! Tied nodes and their interpolation weights.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        type(element_holder), dimension(cell_quadrilateral9) :: elements
        type(face_bins) :: bins
        real(real64), allocatable, dimension(:,:) :: lower, upper
        real(real64), allocatable, dimension(:) :: weights, values, gaps, &
            best_values
        integer, allocatable, dimension(:) :: cells, nodes, slaves, offsets, &
            masters, faces, untied, best_nodes
        logical, allocatable, dimension(:) :: on_master
        real(real64) :: point(3), distance, best, margin
        integer :: i, j, k, bin, face, cell, kind, first, last, best_cell
        integer :: tied, free, used, shared
        logical :: planar

        call model%validate(error)
        if (len(error) /= 0) return
        if (.not. ieee_is_finite(tolerance) .or. tolerance <= 0d0) then
            error = 'Tie tolerance must be positive and finite'
            return
        end if
        if (size(master_cells) == 0 .or. size(slave_nodes) == 0) then
            error = 'A tie requires master faces and slave nodes'
            return
        end if
        call find_positions(model%cell_ids, master_cells, cells, error)
        if (len(error) /= 0) then
            error = 'Tie master face: '//error
            return
        end if
        call find_positions(model%node_ids, slave_nodes, nodes, error)
        if (len(error) /= 0) then
            error = 'Tie slave node: '//error
            return
        end if

        planar = cell_dimension(model%cell_types(cells(1))) == 1
        allocate(on_master(size(model%node_ids)), source=.false.)
        allocate(lower(3,size(cells)), upper(3,size(cells)))
        do i = 1, size(cells)
            cell = cells(i)
            kind = model%cell_types(cell)
            select case (kind)
            case (cell_line, cell_line3, cell_triangle, cell_triangle6, &
                cell_quadrilateral, cell_quadrilateral8, cell_quadrilateral9)
            case default
                error = 'Tie masters must be line or surface cells'
                return
            end select
            if ((cell_dimension(kind) == 1) .neqv. planar) then
                error = 'Tie masters cannot mix edges and faces'
                return
            end if
            if (.not. allocated(elements(kind)%item)) then
                call create_element(kind, elements(kind)%item, error)
                if (len(error) /= 0) return
            end if
            first = model%offsets(cell)
            last = model%offsets(cell+1)-1
            on_master(model%connectivity(first:last)) = .true.
            lower(:,i) = minval( &
                model%coordinates(:,model%connectivity(first:last)), dim=2)
            upper(:,i) = maxval( &
                model%coordinates(:,model%connectivity(first:last)), dim=2)
            ! A curved quadratic face can bulge beyond its nodes.
            margin = tolerance+0.15d0*norm2(upper(:,i)-lower(:,i))
            lower(:,i) = lower(:,i)-margin
            upper(:,i) = upper(:,i)+margin
        end do
        call build_bins(lower, upper, bins)

        allocate(slaves(size(nodes)), offsets(size(nodes)+1), &
            faces(size(nodes)), gaps(size(nodes)), untied(size(nodes)), &
            masters(9*size(nodes)), weights(9*size(nodes)))
        tied = 0
        free = 0
        shared = 0
        used = 0
        offsets(1) = 1
        do i = 1, size(nodes)
            if (on_master(nodes(i))) then
                shared = shared+1
                cycle
            end if
            point = model%coordinates(:,nodes(i))
            best = huge(best)
            best_cell = 0
            bin = bin_index(bins, point)
            if (bin > 0) then
                do j = bins%offsets(bin), bins%offsets(bin+1)-1
                    face = bins%faces(j)
                    if (any(point < lower(:,face)) .or. &
                        any(point > upper(:,face))) cycle
                    cell = cells(face)
                    first = model%offsets(cell)
                    last = model%offsets(cell+1)-1
                    call project_point( &
                        elements(model%cell_types(cell))%item, &
                        model%coordinates(:,model%connectivity(first:last)), &
                        point, values, distance, error)
                    if (len(error) /= 0) return
                    if (distance >= best) cycle
                    best = distance
                    best_cell = cell
                    best_values = values
                    best_nodes = model%connectivity(first:last)
                end do
            end if
            if (best > tolerance) then
                free = free+1
                untied(free) = nodes(i)
                cycle
            end if
            ! Drop round-off weights, then restore the partition of unity so
            ! that a uniform field is reproduced exactly.
            where (abs(best_values) < 1d-12) best_values = 0d0
            best_values = best_values/sum(best_values)
            tied = tied+1
            slaves(tied) = nodes(i)
            faces(tied) = best_cell
            gaps(tied) = best
            do k = 1, size(best_values)
                if (best_values(k) == 0d0) cycle
                used = used+1
                masters(used) = best_nodes(k)
                weights(used) = best_values(k)
            end do
            offsets(tied+1) = used+1
        end do
        if (tied == 0 .and. shared == 0) then
            error = 'No slave node lies within tolerance of the master faces'
            return
        end if
        tie%slaves = slaves(:tied)
        tie%offsets = offsets(:tied+1)
        tie%masters = masters(:used)
        tie%weights = weights(:used)
        tie%faces = faces(:tied)
        tie%gaps = gaps(:tied)
        tie%untied = untied(:free)
        error = ''
    end subroutine
! ------------------------------------------------------------------------------
    subroutine initialize_tied_constraints(constraints, map, ties, dofs, &
        values, error, overridden)
        !! Combine bonded ties and prescribed values for one nodal field.
        !!
        !! Every component of the field is tied. A prescribed DOF at a slave
        !! node keeps its prescribed value and its tie is dropped, because
        !! enforcing both would overconstrain the node. Failure leaves the
        !! previous manager unchanged.
        type(constraint_manager), intent(inout) :: constraints
            !! Manager to initialize or replace.
        type(nodal_dof_map), intent(in) :: map
            !! DOF numbering of the field on the mesh used to create TIES.
        type(bonded_tie), intent(in), dimension(:) :: ties
            !! Ties to enforce. A node may be a slave in only one of them.
        integer, intent(in), dimension(:) :: dofs
            !! Unique prescribed DOFs, as given by COLLECT_DIRICHLET_DOFS.
        real(real64), intent(in), dimension(:) :: values
            !! Prescribed values corresponding to DOFS.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        integer, optional, intent(out) :: overridden
            !! Number of tied DOFs replaced by a prescribed value.
        logical, allocatable, dimension(:) :: prescribed
        integer, allocatable, dimension(:) :: slaves, row_ptr, masters
        real(real64), allocatable, dimension(:) :: offsets, weights
        integer :: n, components, i, j, k, c, dof, relations, entries, dropped

        if (present(overridden)) overridden = 0
        error = ''
        n = map%size()
        if (n < 1) then
            error = 'Tied constraints require an initialized DOF map'
            return
        end if
        if (size(values) /= size(dofs)) then
            error = 'Prescribed DOFs and values must have equal sizes'
            return
        end if
        if (any(dofs < 1) .or. any(dofs > n)) then
            error = 'Prescribed DOF is out of range'
            return
        end if
        components = 0
        do
            call map%node_dof(1, components+1, dof, error)
            if (len(error) /= 0) exit
            components = components+1
        end do
        error = ''
        relations = size(dofs)
        entries = 0
        do i = 1, size(ties)
            if (.not. allocated(ties(i)%slaves)) then
                error = 'Tie has not been created'
                return
            end if
            relations = relations+components*size(ties(i)%slaves)
            entries = entries+components*size(ties(i)%masters)
        end do
        allocate(prescribed(n), source=.false.)
        prescribed(dofs) = .true.
        allocate(slaves(relations), offsets(relations), &
            row_ptr(relations+1), masters(entries), weights(entries))
        relations = size(dofs)
        slaves(:relations) = dofs
        offsets(:relations) = values
        row_ptr(:relations+1) = 1
        entries = 0
        dropped = 0
        do i = 1, size(ties)
            do j = 1, size(ties(i)%slaves)
                do c = 1, components
                    call map%node_dof(ties(i)%slaves(j), c, dof, error)
                    if (len(error) /= 0) return
                    if (prescribed(dof)) then
                        dropped = dropped+1
                        cycle
                    end if
                    relations = relations+1
                    slaves(relations) = dof
                    offsets(relations) = 0d0
                    do k = ties(i)%offsets(j), ties(i)%offsets(j+1)-1
                        entries = entries+1
                        call map%node_dof(ties(i)%masters(k), c, &
                            masters(entries), error)
                        if (len(error) /= 0) return
                        weights(entries) = ties(i)%weights(k)
                    end do
                    row_ptr(relations+1) = entries+1
                end do
            end do
        end do
        call constraints%initialize_relations(n, slaves(:relations), &
            offsets(:relations), row_ptr(:relations+1), masters(:entries), &
            weights(:entries), error)
        if (len(error) /= 0) return
        if (present(overridden)) overridden = dropped
    end subroutine
! ------------------------------------------------------------------------------
    subroutine find_positions(ids, wanted, positions, error)
        !! Find the array positions of external identifiers.
        integer(int64), intent(in), dimension(:) :: ids
            !! Unique identifiers in mesh order.
        integer(int64), intent(in), dimension(:) :: wanted
            !! Identifiers to find; they must be unique.
        integer, allocatable, intent(out), dimension(:) :: positions
            !! One-based position of each entry of WANTED.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        integer, allocatable, dimension(:) :: table
        logical, allocatable, dimension(:) :: seen
        integer :: i, slot, n
        character(32) :: number

        error = ''
        n = 2*size(ids)+1
        allocate(table(0:n-1), source=0)
        allocate(seen(size(ids)), source=.false.)
        allocate(positions(size(wanted)))
        do i = 1, size(ids)
            slot = int(modulo(ids(i), int(n,int64)))
            do while (table(slot) /= 0)
                slot = modulo(slot+1, n)
            end do
            table(slot) = i
        end do
        do i = 1, size(wanted)
            slot = int(modulo(wanted(i), int(n,int64)))
            do while (table(slot) /= 0)
                if (ids(table(slot)) == wanted(i)) exit
                slot = modulo(slot+1, n)
            end do
            write(number,'(i0)') wanted(i)
            if (table(slot) == 0) then
                error = 'ID '//trim(number)//' is not in the mesh'
                return
            end if
            if (seen(table(slot))) then
                error = 'ID '//trim(number)//' is repeated'
                return
            end if
            seen(table(slot)) = .true.
            positions(i) = table(slot)
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine build_bins(lower, upper, bins)
        !! Group faces by the uniform grid bins that their boxes touch.
        real(real64), intent(in), dimension(:,:) :: lower
            !! Lower corner of each box, shape (3, faces).
        real(real64), intent(in), dimension(:,:) :: upper
            !! Upper corner of each box, shape (3, faces).
        type(face_bins), intent(out) :: bins
            !! Grid and face lists.
        integer, allocatable, dimension(:) :: next
        real(real64) :: extent(3), limit
        integer :: pass, i, ix, iy, iz, bin, low(3), high(3)

        bins%origin = minval(lower, dim=2)
        extent = maxval(upper, dim=2)-bins%origin
        ! Start near the mean box size and coarsen until the grid is small
        ! compared with the face list.
        bins%width = max(maxval(sum(upper-lower, dim=2)/size(lower,2)), &
            maxval(extent)/1024d0)
        limit = 4d0*size(lower,2)+64d0
        do
            bins%counts = max(1, ceiling(extent/bins%width))
            if (product(real(bins%counts,real64)) <= limit) exit
            bins%width = 1.5d0*bins%width
        end do
        allocate(bins%offsets(product(bins%counts)+1), source=0)
        do pass = 1, 2
            do i = 1, size(lower,2)
                low = bin_position(bins, lower(:,i))
                high = bin_position(bins, upper(:,i))
                do iz = low(3), high(3)
                    do iy = low(2), high(2)
                        do ix = low(1), high(1)
                            bin = 1+ix+bins%counts(1)*(iy+bins%counts(2)*iz)
                            if (pass == 1) then
                                bins%offsets(bin+1) = bins%offsets(bin+1)+1
                            else
                                bins%faces(next(bin)) = i
                                next(bin) = next(bin)+1
                            end if
                        end do
                    end do
                end do
            end do
            if (pass == 2) exit
            bins%offsets(1) = 1
            do i = 2, size(bins%offsets)
                bins%offsets(i) = bins%offsets(i)+bins%offsets(i-1)
            end do
            allocate(bins%faces(bins%offsets(size(bins%offsets))-1))
            next = bins%offsets
        end do
    end subroutine
! ------------------------------------------------------------------------------
    pure function bin_position(bins, point) result(position)
        !! Return zero-based grid coordinates, limited to the grid.
        type(face_bins), intent(in) :: bins
            !! Grid definition.
        real(real64), intent(in), dimension(3) :: point
            !! Cartesian position within the grid extent.
        integer, dimension(3) :: position
            !! Zero-based bin coordinates.

        position = min(max(floor((point-bins%origin)/bins%width), 0), &
            bins%counts-1)
    end function
! ------------------------------------------------------------------------------
    pure integer function bin_index(bins, point) result(bin)
        !! Return the bin that contains a point, or zero outside the grid.
        type(face_bins), intent(in) :: bins
            !! Grid definition.
        real(real64), intent(in), dimension(3) :: point
            !! Cartesian position.
        integer :: position(3)

        bin = 0
        if (any(point < bins%origin) .or. &
            any(point > bins%origin+bins%counts*bins%width)) return
        position = bin_position(bins, point)
        bin = 1+position(1)+bins%counts(1)*(position(2)+ &
            bins%counts(2)*position(3))
    end function
! ------------------------------------------------------------------------------
    subroutine project_point(element, x, point, values, distance, error)
        !! Find the closest point on one face by Gauss-Newton iteration.
        !!
        !! The final position is limited to the face, so DISTANCE includes any
        !! in-plane overhang as well as the normal gap.
        class(reference_element), intent(in) :: element
            !! One- or two-dimensional reference element of the face.
        real(real64), intent(in), dimension(:,:) :: x
            !! Face node coordinates, shape (3, nodes).
        real(real64), intent(in), dimension(3) :: point
            !! Point to project.
        real(real64), allocatable, intent(out), dimension(:) :: values
            !! Shape values at the closest point.
        real(real64), intent(out) :: distance
            !! Distance from POINT to the closest point.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        real(real64), allocatable, dimension(:,:) :: gradients, tangents
        real(real64) :: metric(2,2), slope(2), step(2), position(2)
        real(real64) :: residual(3), determinant
        integer :: dim, iteration
        logical :: triangle

        distance = huge(distance)
        dim = element%dimension()
        triangle = element%cell_type() == cell_triangle .or. &
            element%cell_type() == cell_triangle6
        position = 0d0
        if (triangle) position = 1d0/3d0
        do iteration = 1, 50
            call element%evaluate(position(:dim), values, error, gradients)
            if (len(error) /= 0) return
            residual = point-matmul(x, values)
            tangents = matmul(x, gradients)
            metric = 0d0
            metric(2,2) = 1d0
            slope = 0d0
            metric(:dim,:dim) = matmul(transpose(tangents), tangents)
            slope(:dim) = matmul(residual, tangents)
            determinant = metric(1,1)*metric(2,2)-metric(1,2)*metric(2,1)
            if (determinant <= 1d-24*metric(1,1)*metric(2,2)) then
                ! A curved mapping may fold outside the face; only a
                ! singular point on the face itself is a mesh defect.
                if (iteration > 1) exit
                error = 'Tie master face is degenerate'
                return
            end if
            step(1) = (metric(2,2)*slope(1)-metric(1,2)*slope(2))/determinant
            step(2) = (metric(1,1)*slope(2)-metric(2,1)*slope(1))/determinant
            if (dim == 1) step(2) = 0d0
            ! Points well outside the face need not converge there.
            step = min(max(position+step, -2d0), 2d0)-position
            position = position+step
            if (maxval(abs(step)) < 1d-13) exit
        end do
        if (triangle) then
            position = max(position, 0d0)
            if (sum(position) > 1d0) then
                position(1) = min(1d0, max(0d0, &
                    0.5d0*(1d0+position(1)-position(2))))
                position(2) = 1d0-position(1)
            end if
        else
            position = min(max(position, -1d0), 1d0)
        end if
        call element%evaluate(position(:dim), values, error)
        if (len(error) /= 0) return
        distance = norm2(point-matmul(x, values))
    end subroutine
end module
