! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_mesh_io
    !! Extensible mesh reader and output writer contracts.
    use fem_mesh, only : mesh, nodal_field
    implicit none
    private
    public :: mesh_reader
    public :: mesh_writer
    public :: validate_output

    type, abstract :: mesh_reader
        !! Extend this type to import another mesh format.
    contains
        procedure(read_mesh_interface), deferred :: read
    end type

    type, abstract :: mesh_writer
        !! Extend this type to export a mesh and optional nodal fields.
    contains
        procedure(write_mesh_interface), deferred :: write
    end type

    abstract interface
        subroutine read_mesh_interface(this, filename, data, error)
            !! Return an unallocated mesh and a nonempty error on failure.
            import :: mesh_reader, mesh
            class(mesh_reader), intent(in) :: this
                !! Reader implementation.
            character(*), intent(in) :: filename
                !! Path to the input file.
            type(mesh), intent(out) :: data
                !! Imported mesh, allocated only on success.
            character(:), allocatable, intent(out) :: error
                !! Empty on success; otherwise describes the failure.
        end subroutine
        subroutine write_mesh_interface(this, filename, data, error, fields)
            !! Write a mesh and optional scalar nodal fields.
            import :: mesh_writer, mesh, nodal_field
            class(mesh_writer), intent(in) :: this
                !! Writer implementation.
            character(*), intent(in) :: filename
                !! Output file path; existing files may be replaced.
            type(mesh), intent(in) :: data
                !! Mesh to export.
            character(:), allocatable, intent(out) :: error
                !! Empty on success; otherwise describes the failure.
            type(nodal_field), optional, intent(in), dimension(:) :: fields
                !! Scalar nodal fields in mesh node order.
        end subroutine
    end interface
contains
! ------------------------------------------------------------------------------
    subroutine validate_output(data, error, fields)
        !! Validate the mesh and optional fields before opening an output file.
        type(mesh), intent(in) :: data
            !! Mesh to validate.
        character(:), allocatable, intent(out) :: error
            !! Empty on success; otherwise describes the failure.
        type(nodal_field), optional, intent(in), dimension(:) :: fields
            !! Fields must have unique nonempty names and one value per node.
        integer :: i, j

        call data%validate(error)
        if (len(error) /= 0 .or. .not. present(fields)) return
        do i = 1, size(fields)
            if (.not. allocated(fields(i)%name) .or. &
                .not. allocated(fields(i)%values)) then
                error = 'Field name and values must be allocated'
                return
            end if
            if (len_trim(fields(i)%name) == 0 .or. &
                size(fields(i)%values) /= size(data%node_ids)) then
                error = 'Invalid nodal field name or value count'
                return
            end if
            do j = 1, i - 1
                if (fields(i)%name == fields(j)%name) then
                    error = 'Nodal field names must be unique'
                    return
                end if
            end do
        end do
    end subroutine
end module
