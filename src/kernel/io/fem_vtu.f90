! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_vtu
    !! ASCII VTK XML unstructured-grid output.
    use iso_fortran_env, only : real64
    use fem_mesh, only : mesh, nodal_field, cell_point, cell_line, &
        cell_triangle, cell_quadrilateral, cell_tetrahedron, cell_hexahedron, &
        cell_wedge, cell_pyramid, cell_line3, cell_triangle6, &
        cell_quadrilateral8, cell_quadrilateral9, cell_tetrahedron10, &
        cell_hexahedron20
    use fem_mesh_io, only : mesh_writer, validate_output
    implicit none
    private
    public :: vtu_writer

    type, extends(mesh_writer) :: vtu_writer
        !! Export a mesh and nodal scalar fields as ASCII VTU.
    contains
        procedure :: write => write_vtu
    end type
contains
! ------------------------------------------------------------------------------
    subroutine write_vtu(this, filename, data, error, fields)
        !! Validate before replacing the output file; report all I/O failures.
        class(vtu_writer), intent(in) :: this
            !! VTU writer.
        character(*), intent(in) :: filename
            !! Output file path.
        type(mesh), intent(in) :: data
            !! Mesh to export.
        character(:), allocatable, intent(out) :: error
            !! Empty on success; otherwise describes the failure.
        type(nodal_field), optional, intent(in), dimension(:) :: fields
            !! Scalar nodal fields; names cannot contain control characters.
        integer :: unit, ios, close_ios, i, j
        character(512) :: iomsg, close_msg
        character(128) :: buffer

        call validate_output(data, error, fields)
        if (len(error) /= 0) return
        if (present(fields)) then
            do i = 1, size(fields)
                do j = 1, len(fields(i)%name)
                    if (iachar(fields(i)%name(j:j)) < 32) then
                        error = &
                            'VTU field names cannot contain control characters'
                        return
                    end if
                end do
            end do
        end if
        open(newunit=unit, file=filename, status='replace', action='write', &
            iostat=ios, iomsg=iomsg)
        if (ios /= 0) then
            error = 'Cannot open VTU file: ' // trim(iomsg)
            return
        end if
        call line('<?xml version="1.0"?>')
        call line('<VTKFile type="UnstructuredGrid" version="0.1" ' // &
            'byte_order="LittleEndian">')
        call line('<UnstructuredGrid>')
        write(buffer, '(a,i0,a,i0,a)') '<Piece NumberOfPoints="', &
            size(data%node_ids), '" NumberOfCells="', size(data%cell_ids), '">'
        call line(trim(buffer))
        call line('<Points>')
        call line('<DataArray type="Float64" NumberOfComponents="3" ' // &
            'format="ascii">')
        do i = 1, size(data%node_ids)
            do j = 1, 3
                call real_value(data%coordinates(j,i))
            end do
        end do
        call line('</DataArray>')
        call line('</Points>')
        ! VTK connectivity and offsets are zero-based, unlike the kernel mesh.
        call line('<Cells>')
        call line('<DataArray type="Int32" Name="connectivity" format="ascii">')
        do i = 1, size(data%connectivity)
            call integer_value(data%connectivity(i) - 1)
        end do
        call line('</DataArray>')
        call line('<DataArray type="Int32" Name="offsets" format="ascii">')
        do i = 2, size(data%offsets)
            call integer_value(data%offsets(i) - 1)
        end do
        call line('</DataArray>')
        call line('<DataArray type="UInt8" Name="types" format="ascii">')
        do i = 1, size(data%cell_types)
            call integer_value(vtk_type(data%cell_types(i)))
        end do
        call line('</DataArray>')
        call line('</Cells>')
        call line('<PointData>')
        if (present(fields)) then
            do i = 1, size(fields)
                call line('<DataArray type="Float64" Name="' // &
                    xml_escape(fields(i)%name) // '" format="ascii">')
                do j = 1, size(fields(i)%values)
                    call real_value(fields(i)%values(j))
                end do
                call line('</DataArray>')
            end do
        end if
        call line('</PointData>')
        call line('</Piece>')
        call line('</UnstructuredGrid>')
        call line('</VTKFile>')
        close(unit, iostat=close_ios, iomsg=close_msg)
        if (ios /= 0) then
            error = 'Cannot write VTU file: ' // trim(iomsg)
        else if (close_ios /= 0) then
            error = 'Cannot close VTU file: ' // trim(close_msg)
        end if
    contains
        subroutine line(text)
            !! Write an XML line unless an earlier write failed.
            character(*), intent(in) :: text
                !! XML text to write.
            if (ios == 0) write(unit, '(a)', iostat=ios, iomsg=iomsg) text
        end subroutine
        subroutine integer_value(value)
            !! Write one integer unless an earlier write failed.
            integer, intent(in) :: value
                !! Integer to serialize.
            if (ios == 0) write(unit, '(i0)', iostat=ios, iomsg=iomsg) value
        end subroutine
        subroutine real_value(value)
            !! Write one real number unless an earlier write failed.
            real(real64), intent(in) :: value
                !! Real value to serialize.
            if (ios == 0) then
                write(unit, '(es24.16e3)', iostat=ios, iomsg=iomsg) value
            end if
        end subroutine
    end subroutine
! ------------------------------------------------------------------------------
    integer function vtk_type(cell) result(kind)
        !! Map a supported kernel cell type to its VTK identifier.
        integer, intent(in) :: cell
            !! Supported kernel cell type; unsupported types cause error stop.
        select case (cell)
        case (cell_point)
            kind = 1
        case (cell_line)
            kind = 3
        case (cell_triangle)
            kind = 5
        case (cell_quadrilateral)
            kind = 9
        case (cell_tetrahedron)
            kind = 10
        case (cell_hexahedron)
            kind = 12
        case (cell_wedge)
            kind = 13
        case (cell_pyramid)
            kind = 14
        case (cell_line3)
            kind = 21
        case (cell_triangle6)
            kind = 22
        case (cell_quadrilateral8)
            kind = 23
        case (cell_tetrahedron10)
            kind = 24
        case (cell_hexahedron20)
            kind = 25
        case (cell_quadrilateral9)
            kind = 28
        case default
            error stop 'Invalid cell type passed to VTU writer'
        end select
    end function
! ------------------------------------------------------------------------------
    function xml_escape(text) result(escaped)
        !! Escape XML special characters in a string.
        character(*), intent(in) :: text
            !! Unescaped text.
        character(:), allocatable :: escaped
        integer :: i
        escaped = ''
        do i = 1, len(text)
            select case (text(i:i))
            case ('&')
                escaped = escaped // '&amp;'
            case ('<')
                escaped = escaped // '&lt;'
            case ('>')
                escaped = escaped // '&gt;'
            case ('"')
                escaped = escaped // '&quot;'
            case ("'")
                escaped = escaped // '&apos;'
            case default
                escaped = escaped // text(i:i)
            end select
        end do
    end function
end module
