! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_structural_post
    !! ParaView output for nodal structural states and modes.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use fem_mesh, only : mesh, nodal_vector_field
    use fem_vtu, only : vtu_writer, vtu_scalar_metadata
    implicit none
    private
    public :: write_structural_vtu
    public :: write_structural_modes_vtu
contains
! ------------------------------------------------------------------------------
    subroutine write_structural_vtu(filename, model, state, dofs, error)
        !! Write displacements and rotations or return a diagnostic.
        character(*), intent(in) :: filename
            !! Output VTU path; existing files are replaced when opened.
        type(mesh), intent(in) :: model
            !! Mesh matching the state.
        real(real64), intent(in), dimension(:) :: state
            !! Nodal state in interleaved mesh node order.
        integer, intent(in) :: dofs
            !! Two or three translations, or three translations and rotations.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(nodal_vector_field), allocatable, dimension(:) :: vectors
        type(vtu_writer) :: writer

        call state_vectors( &
            model, &
            state, &
            dofs, &
            'displacement', &
            'rotation', &
            vectors, &
            error &
        )
        if (len(error) /= 0) return
        call writer%write_with_vectors(filename,model,error,vectors=vectors)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine write_structural_modes_vtu(filename, model, modes, eigenvalues, &
        dofs, error)
        !! Write mode vectors and eigenvalues; frequencies require positivity.
        character(*), intent(in) :: filename
            !! Output VTU path; existing files are replaced when opened.
        type(mesh), intent(in) :: model
            !! Mesh matching the modal DOF ordering.
        real(real64), intent(in), dimension(:,:) :: modes
            !! Full nodal mode vectors as columns.
        real(real64), intent(in), dimension(:) :: eigenvalues
            !! Modal eigenvalues in squared angular-frequency units.
        integer, intent(in) :: dofs
            !! Two or three translations, or three translations and rotations.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(vtu_writer) :: writer
        type(nodal_vector_field), allocatable, dimension(:) :: vectors, one
        type(vtu_scalar_metadata), allocatable, dimension(:) :: metadata
        character(32) :: number
        integer :: i, j, nvec, m

        error = ''
        if (size(eigenvalues) == 0 .or. size(modes,2) /= size(eigenvalues)) then
            error = 'Mode and eigenvalue counts must match and be nonzero'
            return
        end if
        if (.not. all(ieee_is_finite(eigenvalues))) then
            error = 'Mode eigenvalues must be finite'
            return
        end if
        nvec = 1
        if (dofs == 6) nvec = 2
        allocate(vectors(nvec*size(eigenvalues)))
        allocate(metadata(size(eigenvalues)+count(eigenvalues > 0d0)))
        m = 0
        do i = 1, size(eigenvalues)
            write(number,'(i0)') i
            call state_vectors( &
                model, &
                modes(:,i), &
                dofs, &
                'mode_'//trim(number)//'_displacement', &
                'mode_'//trim(number)//'_rotation', &
                one, &
                error &
            )
            if (len(error) /= 0) return
            do j = 1, nvec
                vectors((i-1)*nvec+j) = one(j)
            end do
            m = m+1
            metadata(m)%name = 'mode_'//trim(number)//'_eigenvalue'
            metadata(m)%value = eigenvalues(i)
            if (eigenvalues(i) > 0d0) then
                m = m+1
                metadata(m)%name = 'mode_'//trim(number)//'_frequency_hz'
                metadata(m)%value = sqrt(eigenvalues(i))/(2d0*acos(-1d0))
            end if
        end do
        call writer%write_with_vectors( &
            filename, &
            model, &
            error, &
            vectors=vectors, &
            metadata=metadata &
        )
    end subroutine
! ------------------------------------------------------------------------------
    subroutine state_vectors(model, state, dofs, displacement_name, &
        rotation_name, vectors, error)
        !! Convert supported nodal DOF orderings into vectors, or report error.
        type(mesh), intent(in) :: model
            !! Mesh matching the state.
        real(real64), intent(in), dimension(:) :: state
            !! Interleaved nodal state.
        integer, intent(in) :: dofs
            !! DOFs per node: 2, 3, or 6.
        character(*), intent(in) :: displacement_name
            !! Name of the translational vector.
        character(*), intent(in) :: rotation_name
            !! Name of the rotational vector when dofs is six.
        type(nodal_vector_field), allocatable, intent(out), dimension(:) :: &
            vectors
            !! Output vectors, unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        integer :: n, i, j, components

        call model%validate(error)
        if (len(error) /= 0) return
        if (dofs /= 2 .and. dofs /= 3 .and. dofs /= 6) then
            error = 'Structural DOFs per node must be 2, 3, or 6'
            return
        end if
        n = size(model%node_ids)
        if (int(size(state),int64) /= int(n,int64)*int(dofs,int64) .or. &
            .not. all(ieee_is_finite(state))) then
            error = 'Structural state must be finite and match mesh DOFs'
            return
        end if
        components = min(dofs,3)
        if (dofs == 6) then
            allocate(vectors(2))
            vectors(2)%name = rotation_name
            allocate(vectors(2)%values(3,n))
            do i = 1, n
                do j = 1, 3
                    vectors(2)%values(j,i) = state(dofs*(i-1)+3+j)
                end do
            end do
        else
            allocate(vectors(1))
        end if
        vectors(1)%name = displacement_name
        allocate(vectors(1)%values(components,n))
        do i = 1, n
            do j = 1, components
                vectors(1)%values(j,i) = state(dofs*(i-1)+j)
            end do
        end do
    end subroutine
end module
