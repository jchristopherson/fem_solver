! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_gmsh
    !! Reader for ASCII Gmsh MSH 4.1 meshes.
    use iso_fortran_env, only : real64, int64
    use fem_mesh, only : mesh, physical_group, cell_node_count, &
        cell_dimension, &
        cell_point, cell_line, cell_triangle, cell_quadrilateral, &
        cell_tetrahedron, cell_hexahedron, cell_wedge, cell_pyramid, &
        cell_line3, cell_triangle6, cell_quadrilateral8, &
        cell_quadrilateral9, cell_tetrahedron10, cell_hexahedron20
    use fem_mesh_io, only : mesh_reader
    implicit none
    private
    public :: gmsh_reader

    type, extends(mesh_reader) :: gmsh_reader
        !! Import supported cells from an ASCII MSH 4.1 file.
    contains
        procedure :: read => read_gmsh
    end type

    type :: gmsh_entity
        !! Entity-to-physical-group associations from the Entities section.
        integer :: dimension = -1
            !! Entity dimension.
        integer :: tag = 0
            !! Entity tag, unique within its dimension.
        integer(int64), allocatable, dimension(:) :: physical_tags
            !! Physical tags assigned to the entity.
        integer, allocatable, dimension(:) :: group_indices
            !! Corresponding positions in the assembled group array.
    end type
contains
! ------------------------------------------------------------------------------
    subroutine read_gmsh(this, filename, data, error)
        !! On failure, return an unallocated mesh and a nonempty error message.
        !! Parametric nodes and unsupported element types are rejected.
        class(gmsh_reader), intent(in) :: this
            !! Gmsh reader.
        character(*), intent(in) :: filename
            !! Input file path.
        type(mesh), intent(out) :: data
            !! Imported mesh, allocated only on success.
        character(:), allocatable, intent(out) :: error
            !! Empty on success; otherwise describes the failure.
        type(mesh) :: tmp
        character(4096) :: line, closing
        character(512) :: iomsg
        integer :: unit, ios, file_type, data_size, blocks, total, b, count
        integer :: dim, entity, parametric, i, j, k, cell, kind, nn, pos
        integer :: nused, eused, nconn, table_size, slot
        integer, allocatable, dimension(:) :: table, element_table, work
        integer, allocatable, dimension(:) :: element_dimensions
        integer, allocatable, dimension(:) :: element_entities
        type(gmsh_entity), allocatable, dimension(:) :: entities
        type(physical_group), allocatable, dimension(:) :: names
        integer(int64) :: low, high, tag, node_tags(20)
        real(real64) :: version
        logical :: have_nodes, have_cells

        error = ''
        have_nodes = .false.
        have_cells = .false.
        open(newunit=unit, file=filename, status='old', action='read', &
            iostat=ios, iomsg=iomsg)
        if (ios /= 0) then
            error = 'Cannot open Gmsh file: ' // trim(iomsg)
            return
        end if
        parse: block
            read(unit, '(a)', iostat=ios) line
            if (ios /= 0 .or. trim(line) /= '$MeshFormat') then
                error = 'Missing Gmsh MeshFormat section'
                exit parse
            end if
            read(unit, *, iostat=ios) version, file_type, data_size
            if (ios /= 0) then
                error = 'Invalid Gmsh MeshFormat header'
                exit parse
            end if
            if (abs(version - 4.1d0) > 1.0d-12 .or. file_type /= 0 .or. &
                data_size /= 8) then
                error = 'Only ASCII Gmsh MSH 4.1 with 8-byte reals is supported'
                exit parse
            end if
            read(unit, '(a)', iostat=ios) line
            if (ios /= 0 .or. trim(line) /= '$EndMeshFormat') then
                error = 'Missing EndMeshFormat'
                exit parse
            end if
            do
                read(unit, '(a)', iostat=ios) line
                if (ios < 0) exit
                if (ios /= 0) then
                    error = 'Error reading Gmsh section'
                    exit parse
                end if
                if (len_trim(line) == 0) cycle
                select case (trim(line))
                case ('$PhysicalNames')
                    if (allocated(names)) then
                        error = 'Duplicate Gmsh PhysicalNames section'
                        exit parse
                    end if
                    call read_physical_names(unit, names, error)
                    if (len(error) /= 0) exit parse
                case ('$Entities')
                    if (allocated(entities)) then
                        error = 'Duplicate Gmsh Entities section'
                        exit parse
                    end if
                    call read_entities(unit, entities, error)
                    if (len(error) /= 0) exit parse
                case ('$Nodes')
                    if (have_nodes) then
                        error = 'Duplicate Gmsh Nodes section'
                        exit parse
                    end if
                    read(unit, *, iostat=ios) blocks, total, low, high
                    if (ios /= 0) then
                        error = 'Invalid Gmsh Nodes header'
                        exit parse
                    end if
                    if (blocks < 0 .or. total < 0 .or. &
                        total > (huge(total) - 1) / 2) then
                        error = 'Invalid Gmsh node counts'
                        exit parse
                    end if
                    allocate(tmp%coordinates(3, total), tmp%node_ids(total))
                    ! An open-addressed index maps arbitrary 64-bit tags to
                    ! compact node positions without a quadratic search.
                    table_size = max(1, 2 * total + 1)
                    allocate(table(table_size))
                    table = 0
                    nused = 0
                    do b = 1, blocks
                        read(unit, *, iostat=ios) dim, entity, parametric, count
                        if (ios /= 0) then
                            error = 'Invalid Gmsh node block header'
                            exit parse
                        end if
                        if (dim < 0 .or. dim > 3 .or. entity <= 0 .or. &
                            parametric /= 0 .or. count < 0 .or. &
                            count > total - nused) then
                            error = 'Invalid or parametric Gmsh node block'
                            exit parse
                        end if
                        do i = 1, count
                            read(unit, *, iostat=ios) tag
                            if (ios /= 0) then
                                error = 'Invalid Gmsh node tag'
                                exit parse
                            end if
                            if (tag <= 0) then
                                error = 'Gmsh node tags must be positive'
                                exit parse
                            end if
                            slot = int(modulo(tag, int(table_size, int64))) + 1
                            do while (table(slot) /= 0)
                                if (tmp%node_ids(table(slot)) == tag) then
                                    error = 'Duplicate Gmsh node tag'
                                    exit parse
                                end if
                                slot = mod(slot, table_size) + 1
                            end do
                            tmp%node_ids(nused + i) = tag
                            table(slot) = nused + i
                        end do
                        do i = 1, count
                            read(unit, *, iostat=ios) &
                                tmp%coordinates(:, nused+i)
                            if (ios /= 0) then
                                error = 'Invalid Gmsh node coordinates'
                                exit parse
                            end if
                        end do
                        nused = nused + count
                    end do
                    if (nused /= total) then
                        error = 'Gmsh node count does not match blocks'
                        exit parse
                    end if
                    read(unit, '(a)', iostat=ios) line
                    if (ios /= 0 .or. trim(line) /= '$EndNodes') then
                        error = 'Missing EndNodes'
                        exit parse
                    end if
                    have_nodes = .true.
                case ('$Elements')
                    if (.not. have_nodes .or. have_cells) then
                        error = &
                            'Gmsh Elements must follow a single Nodes section'
                        exit parse
                    end if
                    read(unit, *, iostat=ios) blocks, total, low, high
                    if (ios /= 0) then
                        error = 'Invalid Gmsh Elements header'
                        exit parse
                    end if
                    if (blocks < 0 .or. total < 0 .or. &
                        20_int64 * int(total, int64) + 1 > &
                        int(huge(total), int64)) then
                        error = 'Invalid Gmsh element counts'
                        exit parse
                    end if
                    allocate(tmp%cell_ids(total), tmp%cell_types(total))
                    allocate(element_dimensions(total), element_entities(total))
                    allocate(tmp%offsets(total + 1), work(20 * total))
                    allocate(element_table(max(1, 2 * total + 1)))
                    element_table = 0
                    eused = 0
                    nconn = 0
                    tmp%offsets(1) = 1
                    do b = 1, blocks
                        read(unit, *, iostat=ios) dim, entity, kind, count
                        if (ios /= 0) then
                            error = 'Invalid Gmsh element block header'
                            exit parse
                        end if
                        cell = kernel_type(kind)
                        nn = cell_node_count(cell)
                        if (nn == 0) then
                            write(line, '(a,i0)') &
                                'Unsupported Gmsh element type: ', kind
                            error = trim(line)
                            exit parse
                        end if
                        if (dim /= cell_dimension(cell) .or. entity <= 0 .or. &
                            count < 0 .or. count > total - eused) then
                            error = 'Invalid Gmsh element block'
                            exit parse
                        end if
                        do i = 1, count
                            read(unit, *, iostat=ios) tag, node_tags(1:nn)
                            if (ios /= 0) then
                                error = 'Invalid Gmsh element'
                                exit parse
                            end if
                            if (tag <= 0 .or. any(node_tags(1:nn) <= 0)) then
                                error = 'Gmsh tags must be positive'
                                exit parse
                            end if
                            slot = int(modulo(tag, &
                                int(size(element_table), int64))) + 1
                            do while (element_table(slot) /= 0)
                                if (tmp%cell_ids(element_table(slot)) == &
                                    tag) then
                                    error = 'Duplicate Gmsh element tag'
                                    exit parse
                                end if
                                slot = mod(slot, size(element_table)) + 1
                            end do
                            tmp%cell_ids(eused+i) = tag
                            element_dimensions(eused+i) = dim
                            element_entities(eused+i) = entity
                            element_table(slot) = eused + i
                            tmp%cell_types(eused+i) = cell
                            do j = 1, nn
                                tag = node_tags(node_position(kind,j))
                                slot = int(modulo(tag, &
                                    int(table_size, int64))) + 1
                                pos = 0
                                do k = 1, table_size
                                    if (table(slot) == 0) exit
                                    if (tmp%node_ids(table(slot)) == tag) then
                                        pos = table(slot)
                                        exit
                                    end if
                                    slot = mod(slot, table_size) + 1
                                end do
                                if (pos == 0) then
                                    error = &
                                        'Gmsh element references unknown node'
                                    exit parse
                                end if
                                work(nconn+j) = pos
                            end do
                            nconn = nconn + nn
                            tmp%offsets(eused+i+1) = nconn + 1
                        end do
                        eused = eused + count
                    end do
                    if (eused /= total) then
                        error = 'Gmsh element count does not match blocks'
                        exit parse
                    end if
                    allocate(tmp%connectivity(nconn))
                    tmp%connectivity = work(1:nconn)
                    read(unit, '(a)', iostat=ios) line
                    if (ios /= 0 .or. trim(line) /= '$EndElements') then
                        error = 'Missing EndElements'
                        exit parse
                    end if
                    have_cells = .true.
                case default
                    ! Skip optional sections without interpreting contents.
                    if (line(1:1) /= '$' .or. index(line, '$End') == 1) then
                        error = 'Invalid Gmsh section'
                        exit parse
                    end if
                    closing = '$End' // trim(line(2:))
                    do
                        read(unit, '(a)', iostat=ios) line
                        if (ios /= 0) then
                            error = 'Unterminated Gmsh section'
                            exit parse
                        end if
                        if (trim(line) == trim(closing)) exit
                    end do
                end select
            end do
            if (.not. have_nodes .or. .not. have_cells) then
                error = 'Gmsh file must contain Nodes and Elements'
                exit parse
            end if
            call assign_physical_groups(tmp, entities, names, &
                element_dimensions, element_entities, error)
            if (len(error) /= 0) exit parse
            call tmp%validate(error)
        end block parse
        close(unit, iostat=ios, iomsg=iomsg)
        if (ios /= 0 .and. len(error) == 0) then
            error = 'Cannot close Gmsh file: ' // trim(iomsg)
        end if
        if (len(error) == 0) data = tmp
    end subroutine
! ------------------------------------------------------------------------------
    subroutine read_physical_names(unit, groups, error)
        !! Read declared names, retaining groups with no associated elements.
        integer, intent(in) :: unit
            !! Open Gmsh input unit positioned after the section marker.
        type(physical_group), allocatable, intent(out), dimension(:) :: groups
            !! Declared groups, initially with empty membership.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        character(4096) :: line, name
        integer :: n, i, j, ios, dim
        integer(int64) :: tag

        error = ''
        read(unit, *, iostat=ios) n
        if (ios /= 0) then
            error = 'Invalid Gmsh PhysicalNames count'
            return
        end if
        if (n < 0) then
            error = 'Invalid Gmsh PhysicalNames count'
            return
        end if
        allocate(groups(n))
        do i = 1, n
            read(unit, '(a)', iostat=ios) line
            if (ios /= 0) then
                error = 'Invalid Gmsh physical name'
                return
            end if
            if (len_trim(line) == 0) then
                error = 'Invalid Gmsh quoted physical name'
                return
            end if
            if (index(line, '"') == 0 .or. &
                line(len_trim(line):len_trim(line)) /= '"') then
                error = 'Invalid Gmsh quoted physical name'
                return
            end if
            name = ''
            read(line, *, iostat=ios) dim, tag, name
            if (ios /= 0) then
                error = 'Invalid Gmsh physical name'
                return
            end if
            if (dim < 0 .or. dim > 3 .or. tag <= 0_int64) then
                error = 'Invalid Gmsh physical group dimension or tag'
                return
            end if
            do j = 1, i-1
                if (groups(j)%dimension == dim .and. &
                    groups(j)%tag == tag) then
                    error = 'Duplicate Gmsh physical group tag'
                    return
                end if
            end do
            groups(i)%dimension = dim
            groups(i)%tag = tag
            groups(i)%name = trim(name)
            allocate(groups(i)%cell_indices(0))
        end do
        read(unit, '(a)', iostat=ios) line
        if (ios /= 0) then
            error = 'Missing EndPhysicalNames'
        else if (trim(line) /= '$EndPhysicalNames') then
            error = 'Missing EndPhysicalNames'
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine read_entities(unit, entities, error)
        !! Read physical tags for point, curve, surface, and volume entities.
        integer, intent(in) :: unit
            !! Open Gmsh input unit positioned after the section marker.
        type(gmsh_entity), allocatable, intent(out), dimension(:) :: entities
            !! Entities and their physical tags.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        character(4096) :: line
        integer :: counts(4), ios, dim, i, j, k, nphys, nbound, tag
        integer, allocatable :: bounds(:)
        integer(int64), allocatable :: tags(:)
        real(real64) :: coords(6)

        error = ''
        read(unit, *, iostat=ios) counts
        if (ios /= 0) then
            error = 'Invalid Gmsh Entities header'
            return
        end if
        if (any(counts < 0) .or. &
            sum(int(counts, int64)) > int(huge(0), int64)) then
            error = 'Invalid Gmsh entity counts'
            return
        end if
        allocate(entities(sum(counts)))
        k = 0
        do dim = 0, 3
            do i = 1, counts(dim+1)
                k = k+1
                read(unit, '(a)', iostat=ios) line
                if (ios /= 0) then
                    error = 'Invalid Gmsh entity record'
                    return
                end if
                if (dim == 0) then
                    read(line, *, iostat=ios) tag, coords(1:3), nphys
                else
                    read(line, *, iostat=ios) tag, coords, nphys
                end if
                if (ios /= 0) then
                    error = 'Invalid Gmsh entity record'
                    return
                end if
                if (tag <= 0 .or. nphys < 0 .or. &
                    nphys > len_trim(line)) then
                    error = 'Invalid Gmsh entity tag or physical count'
                    return
                end if
                allocate(tags(nphys))
                if (dim == 0) then
                    read(line, *, iostat=ios) tag, coords(1:3), nphys, tags
                else
                    read(line, *, iostat=ios) tag, coords, nphys, tags, nbound
                end if
                if (ios /= 0) then
                    error = 'Invalid Gmsh entity physical tags'
                    return
                end if
                if (any(tags <= 0_int64)) then
                    error = 'Invalid Gmsh entity physical tag'
                    return
                end if
                do j = 1, nphys
                    if (any(tags(:j-1) == tags(j))) then
                        error = 'Duplicate Gmsh entity physical tag'
                        return
                    end if
                end do
                if (dim > 0) then
                    if (nbound < 0 .or. nbound > len_trim(line)) then
                        error = 'Invalid Gmsh entity boundary count'
                        return
                    end if
                    allocate(bounds(nbound))
                    read(line, *, iostat=ios) tag, coords, nphys, tags, &
                        nbound, bounds
                    if (ios /= 0) then
                        error = 'Invalid Gmsh entity boundaries'
                        return
                    end if
                    if (any(bounds == 0)) then
                        error = 'Invalid Gmsh entity boundaries'
                        return
                    end if
                    deallocate(bounds)
                end if
                entities(k)%dimension = dim
                entities(k)%tag = tag
                call move_alloc(tags, entities(k)%physical_tags)
            end do
        end do
        read(unit, '(a)', iostat=ios) line
        if (ios /= 0) then
            error = 'Missing EndEntities'
        else if (trim(line) /= '$EndEntities') then
            error = 'Missing EndEntities'
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assign_physical_groups(model, entities, names, dimensions, &
        entity_tags, error)
        !! Associate element blocks with all physical groups of their entity.
        type(mesh), intent(inout) :: model
            !! Mesh whose group metadata is populated on success.
        type(gmsh_entity), allocatable, intent(inout), dimension(:) :: entities
            !! Optional entity records and temporary group indices.
        type(physical_group), allocatable, intent(in), dimension(:) :: names
            !! Optional declared groups, including any with no elements.
        integer, intent(in), dimension(:) :: dimensions
            !! Entity dimension for each mesh cell.
        integer, intent(in), dimension(:) :: entity_tags
            !! Entity tag for each mesh cell.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        type(physical_group), allocatable :: groups(:), expanded(:)
        integer, allocatable :: table(:), element_entity(:), counts(:)
        integer :: i, j, g, n, slot, entity, table_size

        error = ''
        if (.not. allocated(entities) .and. .not. allocated(names)) return
        if (allocated(names) .and. .not. allocated(entities)) then
            if (size(names) > 0 .and. size(dimensions) > 0) then
                error = 'Gmsh physical names require entity metadata'
                return
            end if
        end if
        if (allocated(names)) then
            groups = names
        else
            allocate(groups(0))
        end if
        if (allocated(entities)) then
            if (size(entities) > (huge(0)-1)/2) then
                error = 'Too many Gmsh entities'
                return
            end if
            table_size = max(1,2*size(entities)+1)
            allocate(table(table_size), element_entity(size(dimensions)))
            table = 0
            do i = 1, size(entities)
                slot = int(modulo(4_int64*entities(i)%tag + &
                    entities(i)%dimension, int(table_size,int64)))+1
                do while (table(slot) /= 0)
                    entity = table(slot)
                    if (entities(entity)%dimension == entities(i)%dimension &
                        .and. entities(entity)%tag == entities(i)%tag) then
                        error = 'Duplicate Gmsh entity'
                        return
                    end if
                    slot = mod(slot,table_size)+1
                end do
                table(slot) = i
                allocate(entities(i)%group_indices( &
                    size(entities(i)%physical_tags)))
                do j = 1, size(entities(i)%physical_tags)
                    g = 0
                    do n = 1, size(groups)
                        if (groups(n)%dimension == entities(i)%dimension &
                            .and. groups(n)%tag == &
                            entities(i)%physical_tags(j)) then
                            g = n
                            exit
                        end if
                    end do
                    if (g == 0) then
                        g = size(groups)+1
                        allocate(expanded(g))
                        expanded(:g-1) = groups
                        expanded(g)%dimension = entities(i)%dimension
                        expanded(g)%tag = entities(i)%physical_tags(j)
                        allocate(expanded(g)%cell_indices(0))
                        call move_alloc(expanded,groups)
                    end if
                    entities(i)%group_indices(j) = g
                end do
            end do
            do i = 1, size(dimensions)
                slot = int(modulo(4_int64*entity_tags(i)+dimensions(i), &
                    int(table_size,int64)))+1
                do
                    entity = table(slot)
                    if (entity == 0) then
                        error = 'Gmsh element references an unknown entity'
                        return
                    end if
                    if (entities(entity)%dimension == dimensions(i) .and. &
                        entities(entity)%tag == entity_tags(i)) exit
                    slot = mod(slot,table_size)+1
                end do
                element_entity(i) = entity
            end do
            allocate(counts(size(groups)))
            counts = 0
            do i = 1, size(dimensions)
                entity = element_entity(i)
                do j = 1, size(entities(entity)%group_indices)
                    g = entities(entity)%group_indices(j)
                    counts(g) = counts(g)+1
                end do
            end do
            do g = 1, size(groups)
                deallocate(groups(g)%cell_indices)
                allocate(groups(g)%cell_indices(counts(g)))
            end do
            counts = 0
            do i = 1, size(dimensions)
                entity = element_entity(i)
                do j = 1, size(entities(entity)%group_indices)
                    g = entities(entity)%group_indices(j)
                    counts(g) = counts(g)+1
                    groups(g)%cell_indices(counts(g)) = i
                end do
            end do
        end if
        call move_alloc(groups,model%physical_groups)
    end subroutine
! ------------------------------------------------------------------------------
    integer function kernel_type(gmsh_type) result(cell)
        !! Map a Gmsh element type to a kernel cell type, or zero if unknown.
        integer, intent(in) :: gmsh_type
            !! Gmsh element type identifier.
        select case (gmsh_type)
        case (15)
            cell = cell_point
        case (1)
            cell = cell_line
        case (2)
            cell = cell_triangle
        case (3)
            cell = cell_quadrilateral
        case (4)
            cell = cell_tetrahedron
        case (5)
            cell = cell_hexahedron
        case (6)
            cell = cell_wedge
        case (7)
            cell = cell_pyramid
        case (8)
            cell = cell_line3
        case (9)
            cell = cell_triangle6
        case (10)
            cell = cell_quadrilateral9
        case (11)
            cell = cell_tetrahedron10
        case (16)
            cell = cell_quadrilateral8
        case (17)
            cell = cell_hexahedron20
        case default
            cell = 0
        end select
    end function
! ------------------------------------------------------------------------------
    integer function node_position(gmsh_type, position) result(source)
        !! Convert Gmsh ordering to the kernel's VTK-compatible ordering.
        integer, intent(in) :: gmsh_type
            !! Supported Gmsh element type identifier.
        integer, intent(in) :: position
            !! One-based destination node position.
        integer, parameter :: wedge_order(6) = [1, 3, 2, 4, 6, 5]
        integer, parameter :: hex_order(20) = [1,2,3,4,5,6,7,8, &
            9,12,14,10,17,19,20,18,11,13,15,16]
        source = position
        ! Wedge corners and quadratic tetrahedral and hexahedral edge nodes
        ! differ between Gmsh and the kernel's VTK-compatible convention.
        if (gmsh_type == 6) source = wedge_order(position)
        if (gmsh_type == 11 .and. position == 9) source = 10
        if (gmsh_type == 11 .and. position == 10) source = 9
        if (gmsh_type == 17) source = hex_order(position)
    end function
end module
