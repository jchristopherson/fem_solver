! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_vtu
    !! ASCII VTK XML unstructured-grid output.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use fem_mesh, only : mesh, nodal_field, nodal_vector_field, cell_field, &
        cell_vector_field, cell_point, cell_line, &
        cell_triangle, cell_quadrilateral, cell_tetrahedron, cell_hexahedron, &
        cell_wedge, cell_pyramid, cell_line3, cell_triangle6, &
        cell_quadrilateral8, cell_quadrilateral9, cell_tetrahedron10, &
        cell_hexahedron20
    use fem_mesh_io, only : mesh_writer, validate_output
    implicit none
    private
    public :: vtu_writer, vtu_scalar_metadata, write_pvd_collection

    type :: vtu_scalar_metadata
        !! Named scalar metadata associated with an entire VTU dataset.
        character(:), allocatable :: name
            !! Nonempty metadata name.
        real(real64) :: value = 0d0
            !! Finite metadata value.
    end type

    type, extends(mesh_writer) :: vtu_writer
        !! Export a mesh and nodal fields as ASCII VTU.
    contains
        procedure :: write => write_vtu
        procedure :: write_with_vectors => write_vtu_with_vectors
    end type
contains
! ------------------------------------------------------------------------------
    subroutine write_vtu(this, filename, data, error, fields)
        !! Write a mesh and scalar nodal fields.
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
        call this%write_with_vectors(filename,data,error,fields)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine write_vtu_with_vectors(this, filename, data, error, fields, &
        vectors, metadata, cell_fields, cell_vectors)
        !! Write point and cell fields; return a diagnostic on invalid input.
        class(vtu_writer), intent(in) :: this
            !! VTU writer.
        character(*), intent(in) :: filename
            !! Output file path.
        type(mesh), intent(in) :: data
            !! Mesh to export.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(nodal_field), optional, intent(in) :: fields(:)
            !! Scalar nodal fields.
        type(nodal_vector_field), optional, intent(in) :: vectors(:)
            !! Two- or three-component nodal vector fields.
        type(vtu_scalar_metadata), optional, intent(in) :: metadata(:)
            !! Named scalar dataset metadata, such as modal frequencies.
        type(cell_field), optional, intent(in), dimension(:) :: cell_fields
            !! Scalar cell fields in mesh cell order.
        type(cell_vector_field), optional, intent(in), dimension(:) :: &
            cell_vectors
            !! Two- or three-component cell vector fields in mesh cell order.
        integer :: unit, ios, close_ios, i, j, k, component
        real(real64) :: value
        character(512) :: iomsg, close_msg
        character(128) :: buffer
        integer, parameter :: block_size = 1024
        real(real64) :: real_block(block_size)
        integer :: integer_block(block_size), real_count, integer_count
        type(nodal_field), allocatable, dimension(:) :: cell_scalars_check
        type(nodal_vector_field), allocatable, dimension(:) :: &
            cell_vectors_check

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
        if (present(vectors)) then
            call validate_vectors(size(data%node_ids),vectors,error,fields)
            if (len(error) /= 0) return
        end if
        if (present(cell_fields)) then
            allocate(cell_scalars_check(size(cell_fields)))
            do i = 1, size(cell_fields)
                if (.not. allocated(cell_fields(i)%name) .or. &
                    .not. allocated(cell_fields(i)%values)) then
                    error = 'VTU cell field name and values must be allocated'
                    return
                end if
                if (len_trim(cell_fields(i)%name) == 0 .or. &
                    size(cell_fields(i)%values) /= size(data%cell_ids)) then
                    error = 'Invalid VTU cell field name or dimensions'
                    return
                end if
                if (.not. all(ieee_is_finite(cell_fields(i)%values))) then
                    error = 'VTU cell field values must be finite'
                    return
                end if
                do j = 1, len(cell_fields(i)%name)
                    if (iachar(cell_fields(i)%name(j:j)) < 32) then
                        error = &
                            'VTU field names cannot contain control characters'
                        return
                    end if
                end do
                do j = 1, i-1
                    if (cell_fields(i)%name == cell_fields(j)%name) then
                        error = 'VTU cell-data names must be unique'
                        return
                    end if
                end do
                cell_scalars_check(i)%name = cell_fields(i)%name
            end do
        end if
        if (present(cell_vectors)) then
            allocate(cell_vectors_check(size(cell_vectors)))
            do i = 1, size(cell_vectors)
                if (allocated(cell_vectors(i)%name)) &
                    cell_vectors_check(i)%name = cell_vectors(i)%name
                if (allocated(cell_vectors(i)%values)) &
                    cell_vectors_check(i)%values = cell_vectors(i)%values
            end do
            if (allocated(cell_scalars_check)) then
                call validate_vectors( &
                    size(data%cell_ids), &
                    cell_vectors_check, &
                    error, &
                    cell_scalars_check &
                )
            else
                call validate_vectors( &
                    size(data%cell_ids), &
                    cell_vectors_check, &
                    error &
                )
            end if
            if (len(error) /= 0) return
        end if
        if (present(metadata)) then
            do i = 1, size(metadata)
                if (.not. allocated(metadata(i)%name)) then
                    error = 'VTU metadata name must be allocated'
                    return
                end if
                if (len_trim(metadata(i)%name) == 0 .or. &
                    .not. ieee_is_finite(metadata(i)%value)) then
                    error = 'VTU metadata name and value must be valid'
                    return
                end if
                do j = 1, len(metadata(i)%name)
                    if (iachar(metadata(i)%name(j:j)) < 32) then
                        error = 'VTU metadata names cannot contain control characters'
                        return
                    end if
                end do
                do j = 1, i-1
                    if (metadata(i)%name == metadata(j)%name) then
                        error = 'VTU metadata names must be unique'
                        return
                    end if
                end do
            end do
        end if
        real_count = 0
        integer_count = 0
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
        if (present(metadata)) then
            call line('<FieldData>')
            do i = 1, size(metadata)
                call line('<DataArray type="Float64" Name="'// &
                    xml_escape(metadata(i)%name)// &
                    '" NumberOfTuples="1" format="ascii">')
                call real_value(metadata(i)%value)
                call line('</DataArray>')
            end do
            call line('</FieldData>')
        end if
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
        if (present(vectors)) then
            do i = 1, size(vectors)
                call line('<DataArray type="Float64" Name="' // &
                    xml_escape(vectors(i)%name) // &
                    '" NumberOfComponents="3" format="ascii">')
                do j = 1, size(data%node_ids)
                    do k = 1, 3
                        value = 0d0
                        if (k <= size(vectors(i)%values,1)) &
                            value = vectors(i)%values(k,j)
                        call real_value(value)
                    end do
                end do
                call line('</DataArray>')
                do component = 1, 4
                    call line('<DataArray type="Float64" Name="' // &
                        xml_escape(vector_name(vectors(i)%name,component)) // &
                        '" format="ascii">')
                    do j = 1, size(data%node_ids)
                        value = 0d0
                        if (component == 4) then
                            value = vector_magnitude(vectors(i)%values(:,j))
                        else if (component <= size(vectors(i)%values,1)) then
                            value = vectors(i)%values(component,j)
                        end if
                        call real_value(value)
                    end do
                    call line('</DataArray>')
                end do
            end do
        end if
        call line('</PointData>')
        if (present(cell_fields) .or. present(cell_vectors)) then
            call line('<CellData>')
            if (present(cell_fields)) then
                do i = 1, size(cell_fields)
                    call line('<DataArray type="Float64" Name="' // &
                        xml_escape(cell_fields(i)%name) // '" format="ascii">')
                    do j = 1, size(cell_fields(i)%values)
                        call real_value(cell_fields(i)%values(j))
                    end do
                    call line('</DataArray>')
                end do
            end if
            if (present(cell_vectors)) then
                do i = 1, size(cell_vectors)
                    call line('<DataArray type="Float64" Name="' // &
                        xml_escape(cell_vectors(i)%name) // &
                        '" NumberOfComponents="3" format="ascii">')
                    do j = 1, size(data%cell_ids)
                        do k = 1, 3
                            value = 0d0
                            if (k <= size(cell_vectors(i)%values,1)) &
                                value = cell_vectors(i)%values(k,j)
                            call real_value(value)
                        end do
                    end do
                    call line('</DataArray>')
                    do component = 1, 4
                        call line('<DataArray type="Float64" Name="' // &
                            xml_escape(vector_name( &
                                cell_vectors(i)%name,component)) // &
                            '" format="ascii">')
                        do j = 1, size(data%cell_ids)
                            value = 0d0
                            if (component == 4) then
                                value = vector_magnitude( &
                                    cell_vectors(i)%values(:,j))
                            else if (component <= &
                                size(cell_vectors(i)%values,1)) then
                                value = cell_vectors(i)%values(component,j)
                            end if
                            call real_value(value)
                        end do
                        call line('</DataArray>')
                    end do
                end do
            end if
            call line('</CellData>')
        end if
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
            call flush_values()
            if (ios == 0) write(unit, '(a)', iostat=ios, iomsg=iomsg) text
        end subroutine
        subroutine integer_value(value)
            !! Queue one integer for its own line.
            integer, intent(in) :: value
                !! Integer to serialize.
            if (integer_count == block_size) call flush_values()
            integer_count = integer_count+1
            integer_block(integer_count) = value
        end subroutine
        subroutine real_value(value)
            !! Queue one real number for its own line.
            real(real64), intent(in) :: value
                !! Real value to serialize.
            if (real_count == block_size) call flush_values()
            real_count = real_count+1
            real_block(real_count) = value
        end subroutine
        subroutine flush_values()
            !! Write the queued values unless an earlier write failed. One
            !! statement writes the whole block, because starting a formatted
            !! write can cost far more than formatting a number. An XML line
            !! always separates integers from reals.
            if (ios == 0 .and. integer_count > 0) &
                write(unit, '(i0)', iostat=ios, iomsg=iomsg) &
                    integer_block(:integer_count)
            if (ios == 0 .and. real_count > 0) &
                write(unit, '(es24.16e3)', iostat=ios, iomsg=iomsg) &
                    real_block(:real_count)
            integer_count = 0
            real_count = 0
        end subroutine
    end subroutine
! ------------------------------------------------------------------------------
    subroutine validate_vectors(count, vectors, error, fields)
        !! Validate vector values and all generated point-data names.
        integer, intent(in) :: count
            !! Expected number of point or cell values.
        type(nodal_vector_field), intent(in) :: vectors(:)
            !! Vector fields to validate.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(nodal_field), optional, intent(in) :: fields(:)
            !! Scalar fields sharing the point-data namespace.
        integer :: i, j, k, component, other
        character(:), allocatable :: name

        error = ''
        do i = 1, size(vectors)
            if (.not. allocated(vectors(i)%name) .or. &
                .not. allocated(vectors(i)%values)) then
                error = 'VTU vector field name and values must be allocated'
                return
            end if
            if (len_trim(vectors(i)%name) == 0 .or. &
                (size(vectors(i)%values,1) /= 2 .and. &
                size(vectors(i)%values,1) /= 3) .or. &
                size(vectors(i)%values,2) /= count) then
                error = 'Invalid VTU vector field name or dimensions'
                return
            end if
            do j = 1, len(vectors(i)%name)
                if (iachar(vectors(i)%name(j:j)) < 32) then
                    error = 'VTU field names cannot contain control characters'
                    return
                end if
            end do
            if (.not. all(ieee_is_finite(vectors(i)%values))) then
                error = 'VTU vector field values must be finite'
                return
            end if
            do j = 1, count
                if (.not. ieee_is_finite( &
                    vector_magnitude(vectors(i)%values(:,j)))) then
                    error = 'VTU vector magnitude is not representable'
                    return
                end if
            end do
            do component = 0, 4
                name = vector_name(vectors(i)%name,component)
                if (present(fields)) then
                    do j = 1, size(fields)
                        if (name == fields(j)%name) then
                            error = 'VTU point-data names must be unique'
                            return
                        end if
                    end do
                end if
                do k = 1, i-1
                    do other = 0, 4
                        if (name == vector_name(vectors(k)%name,other)) then
                            error = 'VTU point-data names must be unique'
                            return
                        end if
                    end do
                end do
            end do
        end do
    end subroutine
! ------------------------------------------------------------------------------
    pure function vector_magnitude(vector) result(magnitude)
        !! Compute a Euclidean norm without intermediate overflow or underflow.
        !! NORM2 is not used because some compilers square the components
        !! without scaling them first.
        real(real64), intent(in) :: vector(:)
            !! Vector components.
        real(real64) :: magnitude
            !! Euclidean norm, infinite only if it is not representable.
        integer :: i
        magnitude = 0d0
        do i = 1, size(vector)
            magnitude = hypot(magnitude,vector(i))
        end do
    end function
! ------------------------------------------------------------------------------
    function vector_name(base, component) result(name)
        !! Construct a vector or generated scalar field name.
        character(*), intent(in) :: base
            !! Original vector field name.
        integer, intent(in) :: component
            !! Zero for the vector, one to three for components, four for magnitude.
        character(:), allocatable :: name
        select case (component)
        case (0)
            name = base
        case (1)
            name = base//'_x'
        case (2)
            name = base//'_y'
        case (3)
            name = base//'_z'
        case (4)
            name = base//'_magnitude'
        end select
    end function
! ------------------------------------------------------------------------------
    subroutine write_pvd_collection(filename, times, files, error)
        !! Write a ParaView collection referring to existing or future VTU files.
        character(*), intent(in) :: filename
            !! Collection output path.
        real(real64), intent(in) :: times(:)
            !! Finite, strictly increasing physical output times.
        character(*), intent(in) :: files(:)
            !! VTU paths, interpreted relative to the collection file.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        integer :: i, j, unit, ios, close_ios
        character(512) :: iomsg, close_msg
        character(64) :: time_text

        error = ''
        if (size(times) == 0 .or. size(times) /= size(files)) then
            error = 'PVD times and filenames must have the same nonzero length'
            return
        end if
        if (.not. all(ieee_is_finite(times))) then
            error = 'PVD times must be finite'
            return
        end if
        do i = 1, size(times)
            if (i > 1) then
                if (times(i) <= times(i-1)) then
                    error = 'PVD times must be strictly increasing'
                    return
                end if
            end if
            if (len_trim(files(i)) == 0) then
                error = 'PVD filenames must not be empty'
                return
            end if
            do j = 1, len_trim(files(i))
                if (iachar(files(i)(j:j)) < 32) then
                    error = 'PVD filenames cannot contain control characters'
                    return
                end if
            end do
        end do
        open(newunit=unit,file=filename,status='replace',action='write', &
            iostat=ios,iomsg=iomsg)
        if (ios /= 0) then
            error = 'Cannot open PVD file: '//trim(iomsg)
            return
        end if
        call line('<?xml version="1.0"?>')
        call line('<VTKFile type="Collection" version="0.1" byte_order="LittleEndian">')
        call line('<Collection>')
        do i = 1, size(times)
            write(time_text,'(es24.16e3)') times(i)
            call line('<DataSet timestep="'//trim(adjustl(time_text))// &
                '" group="" part="0" file="'//xml_escape(trim(files(i)))//'"/>')
        end do
        call line('</Collection>')
        call line('</VTKFile>')
        close(unit,iostat=close_ios,iomsg=close_msg)
        if (ios /= 0) then
            error = 'Cannot write PVD file: '//trim(iomsg)
        else if (close_ios /= 0) then
            error = 'Cannot close PVD file: '//trim(close_msg)
        end if
    contains
        subroutine line(text)
            !! Write an XML line unless an earlier write failed.
            character(*), intent(in) :: text
                !! XML text to write.
            if (ios == 0) write(unit,'(a)',iostat=ios,iomsg=iomsg) text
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
