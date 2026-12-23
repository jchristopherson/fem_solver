! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_mesh
    !! Format-independent mesh and nodal output data.
    use iso_fortran_env, only : real64, int64
    implicit none
    private
    public :: mesh
    public :: nodal_field
    public :: nodal_vector_field
    public :: cell_field
    public :: cell_vector_field
    public :: physical_group
    public :: cell_node_count
    public :: cell_dimension
    public :: cell_point
    public :: cell_line
    public :: cell_triangle
    public :: cell_quadrilateral
    public :: cell_tetrahedron
    public :: cell_hexahedron
    public :: cell_wedge
    public :: cell_pyramid
    public :: cell_line3
    public :: cell_triangle6
    public :: cell_quadrilateral8
    public :: cell_quadrilateral9
    public :: cell_tetrahedron10
    public :: cell_hexahedron20

    ! Library cell identifiers are independent of any mesh file format; the
    ! suffix, when present, gives the number of nodes in a quadratic cell.
    integer, parameter :: cell_point = 1, cell_line = 2, cell_triangle = 3
    integer, parameter :: cell_quadrilateral = 4, cell_tetrahedron = 5
    integer, parameter :: cell_hexahedron = 6, cell_wedge = 7, cell_pyramid = 8
    integer, parameter :: cell_line3 = 9, cell_triangle6 = 10
    integer, parameter :: cell_quadrilateral8 = 11, cell_quadrilateral9 = 12
    integer, parameter :: cell_tetrahedron10 = 13
    integer, parameter :: cell_hexahedron20 = 14

    type :: physical_group
        !! Named or unnamed mesh region containing cells of one dimension.
        integer :: dimension = -1
            !! Topological dimension, from 0 to 3.
        integer(int64) :: tag = 0_int64
            !! Positive physical tag, unique within the dimension.
        character(:), allocatable :: name
            !! Optional human-readable name; empty when none was provided.
        integer, allocatable, dimension(:) :: cell_indices
            !! One-based positions in the owning mesh cell arrays.
    end type

    type :: mesh
        !! Coordinates are three-dimensional, including for planar meshes.
        !! Connectivity contains one-based indices; offsets start
        !! at one and end at size(connectivity) + 1. Cell types use the
        !! cell_* constants defined by this module. Connectivity within each
        !! cell follows the VTK node ordering convention.
        real(real64), allocatable, dimension(:,:) :: coordinates
            !! Three coordinate components by number of nodes.
        integer(int64), allocatable, dimension(:) :: node_ids
            !! Original node identifiers, in coordinate order.
        integer(int64), allocatable, dimension(:) :: cell_ids
            !! Original cell identifiers, in cell order.
        integer, allocatable, dimension(:) :: cell_types
            !! Kernel topology identifier for each cell.
        integer, allocatable, dimension(:) :: offsets
            !! One-based start for each cell and the final end position.
        integer, allocatable, dimension(:) :: connectivity
            !! Concatenated one-based indices into the node arrays.
        type(physical_group), allocatable, dimension(:) :: physical_groups
            !! Optional physical groups. Cell indices refer to this mesh's
            !! current cell order and must be updated if cells are reordered.
    contains
        procedure :: validate => validate_mesh
    end type

    type :: nodal_field
        !! A scalar value per mesh node.
        character(:), allocatable :: name
            !! Nonempty field name.
        real(real64), allocatable, dimension(:) :: values
            !! Scalar values in mesh node order.
    end type

    type :: nodal_vector_field
        !! A two- or three-component vector per mesh node.
        character(:), allocatable :: name
            !! Nonempty field name.
        real(real64), allocatable :: values(:,:)
            !! Components by node, with two or three components.
    end type

    type :: cell_field
        !! A scalar value per mesh cell.
        character(:), allocatable :: name
            !! Nonempty field name.
        real(real64), allocatable, dimension(:) :: values
            !! Scalar values in mesh cell order.
    end type

    type :: cell_vector_field
        !! A two- or three-component vector per mesh cell.
        character(:), allocatable :: name
            !! Nonempty field name.
        real(real64), allocatable, dimension(:,:) :: values
            !! Components by cell, with two or three components.
    end type

contains
! ------------------------------------------------------------------------------
    integer function cell_node_count(cell_type) result(n)
        !! Return the required node count, or zero for an unknown topology.
        integer, intent(in) :: cell_type
            !! One of the kernel's cell_* constants.
        select case (cell_type)
        case (cell_point)
            n = 1
        case (cell_line)
            n = 2
        case (cell_triangle, cell_line3)
            n = 3
        case (cell_quadrilateral, cell_tetrahedron)
            n = 4
        case (cell_hexahedron, cell_quadrilateral8)
            n = 8
        case (cell_wedge, cell_triangle6)
            n = 6
        case (cell_pyramid)
            n = 5
        case (cell_quadrilateral9)
            n = 9
        case (cell_tetrahedron10)
            n = 10
        case (cell_hexahedron20)
            n = 20
        case default
            n = 0
        end select
    end function
! ------------------------------------------------------------------------------
    integer function cell_dimension(cell_type) result(n)
        !! Return the topological dimension, or -1 for an unknown topology.
        integer, intent(in) :: cell_type
            !! One of the kernel's cell_* constants.
        select case (cell_type)
        case (cell_point)
            n = 0
        case (cell_line, cell_line3)
            n = 1
        case (cell_triangle, cell_quadrilateral, cell_triangle6, &
            cell_quadrilateral8, cell_quadrilateral9)
            n = 2
        case (cell_tetrahedron, cell_hexahedron, cell_wedge, cell_pyramid, &
            cell_tetrahedron10, cell_hexahedron20)
            n = 3
        case default
            n = -1
        end select
    end function
! ------------------------------------------------------------------------------
    subroutine validate_mesh(this, error)
        !! Return an empty error on success, otherwise a description.
        class(mesh), intent(in) :: this
            !! Mesh whose allocations, dimensions and connectivity are checked.
        character(:), allocatable, intent(out) :: error
            !! Empty on success; otherwise describes the invalid mesh.
        integer :: i, j, n, nc, index

        error = ''
        if (.not. allocated(this%coordinates) .or. &
            .not. allocated(this%node_ids) .or. &
            .not. allocated(this%cell_ids) .or. &
            .not. allocated(this%cell_types) .or. &
            .not. allocated(this%offsets) .or. &
            .not. allocated(this%connectivity)) then
            error = 'Mesh arrays must all be allocated'
            return
        end if
        n = size(this%coordinates, 2)
        nc = size(this%cell_types)
        if (size(this%coordinates, 1) /= 3 .or. &
            size(this%node_ids) /= n .or. size(this%cell_ids) /= nc .or. &
            size(this%offsets) /= nc + 1) then
            error = 'Inconsistent mesh array dimensions'
            return
        end if
        if (this%offsets(1) /= 1 .or. &
            this%offsets(nc + 1) /= size(this%connectivity) + 1) then
            error = 'Invalid connectivity offsets'
            return
        end if
        do i = 1, nc
            if (cell_node_count(this%cell_types(i)) == 0) then
                error = 'Unsupported cell type'
                return
            end if
            if (this%offsets(i) < 1 .or. &
                this%offsets(i + 1) > size(this%connectivity) + 1 .or. &
                this%offsets(i + 1) - this%offsets(i) /= &
                cell_node_count(this%cell_types(i))) then
                error = 'Invalid cell connectivity offsets'
                return
            end if
        end do
        if (any(this%connectivity < 1) .or. &
            any(this%connectivity > n)) then
            error = 'Invalid node index'
            return
        end if
        if (allocated(this%physical_groups)) then
            do i = 1, size(this%physical_groups)
                if (this%physical_groups(i)%dimension < 0 .or. &
                    this%physical_groups(i)%dimension > 3 .or. &
                    this%physical_groups(i)%tag <= 0_int64 .or. &
                    .not. allocated(this%physical_groups(i)%cell_indices)) then
                    error = 'Invalid physical group metadata'
                    return
                end if
                do j = 1, i-1
                    if (this%physical_groups(i)%dimension == &
                        this%physical_groups(j)%dimension .and. &
                        this%physical_groups(i)%tag == &
                        this%physical_groups(j)%tag) then
                        error = 'Duplicate physical group tag'
                        return
                    end if
                end do
                do j = 1, size(this%physical_groups(i)%cell_indices)
                    index = this%physical_groups(i)%cell_indices(j)
                    if (index < 1 .or. index > nc) then
                        error = 'Physical group cell index is out of range'
                        return
                    end if
                    if (cell_dimension(this%cell_types(index)) /= &
                        this%physical_groups(i)%dimension) then
                        error = 'Physical group cell dimension does not match'
                        return
                    end if
                end do
            end do
        end if
    end subroutine
end module
