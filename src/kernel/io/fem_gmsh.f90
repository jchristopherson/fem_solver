! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_gmsh
    !! Reader for ASCII Gmsh MSH 4.1 meshes.
    use iso_fortran_env, only : real64, int64
    use fem_mesh, only : mesh, cell_node_count, cell_dimension, &
        cell_point, cell_line, cell_triangle, cell_quadrilateral, &
        cell_tetrahedron, cell_hexahedron, cell_wedge, cell_pyramid, &
        cell_line3, cell_triangle6, cell_quadrilateral8, &
        cell_quadrilateral9, cell_tetrahedron10
    use fem_mesh_io, only : mesh_reader
    implicit none
    private
    public :: gmsh_reader

    type, extends(mesh_reader) :: gmsh_reader
        !! Import supported cells from an ASCII MSH 4.1 file.
    contains
        procedure :: read => read_gmsh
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
        integer(int64) :: low, high, tag, node_tags(10)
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
                        10_int64 * int(total, int64) + 1 > &
                        int(huge(total), int64)) then
                        error = 'Invalid Gmsh element counts'
                        exit parse
                    end if
                    allocate(tmp%cell_ids(total), tmp%cell_types(total))
                    allocate(tmp%offsets(total + 1), work(10 * total))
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
            call tmp%validate(error)
        end block parse
        close(unit, iostat=ios, iomsg=iomsg)
        if (ios /= 0 .and. len(error) == 0) then
            error = 'Cannot close Gmsh file: ' // trim(iomsg)
        end if
        if (len(error) == 0) data = tmp
    end subroutine
! ------------------------------------------------------------------------------
    integer function kernel_type(gmsh_type) result(cell)
        integer, intent(in) :: gmsh_type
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
        case default
            cell = 0
        end select
    end function
! ------------------------------------------------------------------------------
    integer function node_position(gmsh_type, position) result(source)
        !! Convert Gmsh ordering to the kernel's VTK-compatible ordering.
        integer, intent(in) :: gmsh_type
        integer, intent(in) :: position
        integer, parameter :: wedge_order(6) = [1, 3, 2, 4, 6, 5]
        source = position
        ! The wedge face orientation and the last two tetrahedral edge nodes
        ! differ between Gmsh and the kernel convention.
        if (gmsh_type == 6) source = wedge_order(position)
        if (gmsh_type == 11 .and. position == 9) source = 10
        if (gmsh_type == 11 .and. position == 10) source = 9
    end function
end module
