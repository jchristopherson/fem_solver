! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_regions
    !! Resolve physical groups to external cell and node IDs.
    use iso_fortran_env, only : int64
    use fem_mesh, only : mesh
    implicit none
    private
    public :: collect_physical_group
contains
! ------------------------------------------------------------------------------
    subroutine collect_physical_group(model, dimension, cells, nodes, error, &
        tag, name)
        !! Resolve exactly one group by dimension and either tag or name.
        !! Cells and nodes are returned once in mesh array order. An error
        !! leaves both outputs unallocated.
        type(mesh), intent(in) :: model
            !! Valid mesh carrying physical-group metadata.
        integer, intent(in) :: dimension
            !! Topological dimension of the selected group, 0 to 3.
        integer(int64), allocatable, intent(out), dimension(:) :: cells
            !! External cell IDs in mesh cell order.
        integer(int64), allocatable, intent(out), dimension(:) :: nodes
            !! External node IDs of group cells in mesh node order.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        integer(int64), optional, intent(in) :: tag
            !! Positive physical tag; specify exactly one of tag or name.
        character(*), optional, intent(in) :: name
            !! Nonempty physical name; specify exactly one of tag or name.
        logical, allocatable, dimension(:) :: selected_cells, selected_nodes
        integer :: i, j, group, index, matches, stat
        character(512) :: message

        call model%validate(error)
        if (len(error) /= 0) return
        if (dimension < 0 .or. dimension > 3 .or. &
            (present(tag) .eqv. present(name))) then
            error = 'Specify a valid group dimension and exactly one selector'
            return
        end if
        if (present(tag)) then
            if (tag <= 0_int64) then
                error = 'Physical group tag must be positive'
                return
            end if
        end if
        if (present(name)) then
            if (len_trim(name) == 0) then
                error = 'Physical group name must not be empty'
                return
            end if
        end if
        if (.not. allocated(model%physical_groups)) then
            error = 'Mesh has no physical groups'
            return
        end if
        group = 0
        matches = 0
        do i = 1, size(model%physical_groups)
            if (model%physical_groups(i)%dimension /= dimension) cycle
            if (present(tag)) then
                if (model%physical_groups(i)%tag /= tag) cycle
            else
                if (.not. allocated(model%physical_groups(i)%name)) cycle
                if (model%physical_groups(i)%name /= name) cycle
            end if
            group = i
            matches = matches+1
        end do
        if (matches /= 1) then
            error = 'Physical group is missing or ambiguous'
            return
        end if
        allocate(selected_cells(size(model%cell_ids)), &
            selected_nodes(size(model%node_ids)), stat=stat, errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate physical group selection: '//trim(message)
            return
        end if
        selected_cells = .false.
        selected_nodes = .false.
        do i = 1, size(model%physical_groups(group)%cell_indices)
            index = model%physical_groups(group)%cell_indices(i)
            selected_cells(index) = .true.
            do j = model%offsets(index), model%offsets(index+1)-1
                selected_nodes(model%connectivity(j)) = .true.
            end do
        end do
        cells = pack(model%cell_ids,selected_cells)
        nodes = pack(model%node_ids,selected_nodes)
        error = ''
    end subroutine
end module
