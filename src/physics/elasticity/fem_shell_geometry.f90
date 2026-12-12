! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_shell_geometry
    !! Shared input validation for quadratic director shell assembly.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use fem_mesh, only : mesh, cell_quadrilateral8
    implicit none
    private
    public :: validate_shell_geometry
contains
! ------------------------------------------------------------------------------
    subroutine validate_shell_geometry(model, directors, thickness, error)
        !! Validate common shell topology, directors and thickness.
        type(mesh), intent(in) :: model
            !! Spatial mesh consisting only of eight-node quadrilaterals.
        real(real64), intent(in) :: directors(:,:)
            !! Unit nodal directors, shape (3, number of mesh nodes).
        real(real64), intent(in) :: thickness(:)
            !! Positive thickness, one value or one per mesh cell.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        logical, allocatable :: used(:)
        real(real64) :: magnitude
        integer :: i, cell, first, ncell

        call model%validate(error)
        if (len(error) /= 0) return
        ncell = size(model%cell_ids)
        if (size(directors,1) /= 3 .or. &
            size(directors,2) /= size(model%node_ids)) then
            error = 'Shell directors must have shape (3, number of mesh nodes)'
            return
        end if
        if (size(thickness) /= 1 .and. size(thickness) /= ncell) then
            error = 'Shell thickness must be uniform or per cell'
            return
        end if
        if (.not. all(ieee_is_finite(model%coordinates)) .or. &
            .not. all(ieee_is_finite(directors)) .or. &
            .not. all(ieee_is_finite(thickness))) then
            error = 'Shell geometry, directors and thickness must be finite'
            return
        end if
        if (any(thickness <= 0d0)) then
            error = 'Shell thickness must be positive'
            return
        end if
        do i = 1, size(directors,2)
            magnitude = norm2(directors(:,i))
            if (.not. ieee_is_finite(magnitude) .or. &
                abs(magnitude-1d0) > 1d-10) then
                error = 'Shell directors must be unit vectors'
                return
            end if
        end do
        allocate(used(size(model%node_ids)),source=.false.)
        do cell = 1, ncell
            if (model%cell_types(cell) /= cell_quadrilateral8) then
                error = 'Shell assembly requires eight-node quadrilateral cells'
                return
            end if
            first = model%offsets(cell)
            used(model%connectivity(first:first+7)) = .true.
        end do
        if (ncell == 0 .or. .not. all(used)) &
            error = 'Every shell node must belong to a shell cell'
    end subroutine
end module
