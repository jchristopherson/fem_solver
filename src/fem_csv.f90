! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_csv
    !! CSV output of node IDs, coordinates, and scalar nodal fields.
    use fem_mesh, only : mesh, nodal_field
    use fem_mesh_io, only : mesh_writer, validate_output
    implicit none
    private
    public :: csv_writer

    type, extends(mesh_writer) :: csv_writer
        !! Export node IDs, coordinates and nodal scalar fields as CSV.
    contains
        procedure :: write => write_csv
    end type
contains
! ------------------------------------------------------------------------------
    subroutine write_csv(this, filename, data, error, fields)
        !! Validate before replacing the output file; report all I/O failures.
        class(csv_writer), intent(in) :: this
            !! CSV writer.
        character(*), intent(in) :: filename
            !! Output file path.
        type(mesh), intent(in) :: data
            !! Mesh whose nodes are exported.
        character(:), allocatable, intent(out) :: error
            !! Empty on success; otherwise describes the failure.
        type(nodal_field), optional, intent(in), dimension(:) :: fields
            !! Scalar nodal fields, one column per field.
        integer :: unit, ios, close_ios, i, j
        character(512) :: iomsg, close_msg

        call validate_output(data, error, fields)
        if (len(error) /= 0) return
        open(newunit=unit, file=filename, status='replace', action='write', &
            iostat=ios, iomsg=iomsg)
        if (ios /= 0) then
            error = 'Cannot open CSV file: ' // trim(iomsg)
            return
        end if
        write(unit, '(a)', advance='no', iostat=ios, iomsg=iomsg) &
            'node_id,x,y,z'
        if (present(fields)) then
            do j = 1, size(fields)
                if (ios == 0) write(unit, '(a)', advance='no', &
                    iostat=ios, iomsg=iomsg) ',' // csv_quote(fields(j)%name)
            end do
        end if
        if (ios == 0) write(unit, '(a)', iostat=ios, iomsg=iomsg) ''
        do i = 1, size(data%node_ids)
            if (ios /= 0) exit
            write(unit, '(i0,3(",",es24.16e3))', advance='no', &
                iostat=ios, iomsg=iomsg) data%node_ids(i), data%coordinates(:,i)
            if (present(fields)) then
                do j = 1, size(fields)
                    if (ios == 0) write(unit, '(",",es24.16e3)', advance='no', &
                        iostat=ios, iomsg=iomsg) fields(j)%values(i)
                end do
            end if
            if (ios == 0) write(unit, '(a)', iostat=ios, iomsg=iomsg) ''
        end do
        close(unit, iostat=close_ios, iomsg=close_msg)
        if (ios /= 0) then
            error = 'Cannot write CSV file: ' // trim(iomsg)
        else if (close_ios /= 0) then
            error = 'Cannot close CSV file: ' // trim(close_msg)
        end if
    end subroutine
! ------------------------------------------------------------------------------
    function csv_quote(text) result(quoted)
        !! Escape a string as one quoted CSV field.
        character(*), intent(in) :: text
            !! Field text before escaping.
        character(:), allocatable :: quoted
        integer :: i
        quoted = '"'
        do i = 1, len(text)
            if (text(i:i) == '"') quoted = quoted // '"'
            quoted = quoted // text(i:i)
        end do
        quoted = quoted // '"'
    end function
end module
