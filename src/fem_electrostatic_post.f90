! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_electrostatic_post
    !! ParaView output for dielectric electrostatic solutions.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use fem_mesh, only : mesh, nodal_field, nodal_vector_field, &
        cell_field, cell_vector_field
    use fem_vtu, only : vtu_writer
    use fem_electrostatics, only : electrostatic_field_report
    use fem_post_processing, only : average_quadrature_samples
    implicit none
    private
    public :: write_electrostatic_vtu
contains
! ------------------------------------------------------------------------------
    subroutine write_electrostatic_vtu(filename, model, potential, report, &
        error)
        !! Write potential and averaged electric fields, or return a diagnostic.
        character(*), intent(in) :: filename
            !! Output VTU path; an existing file is replaced when opened.
        type(mesh), intent(in) :: model
            !! Mesh corresponding to the potential and report.
        real(real64), intent(in), dimension(:) :: potential
            !! Finite nodal potential in mesh node order.
        type(electrostatic_field_report), intent(in) :: report
            !! Quadrature electric-field and displacement samples.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(vtu_writer) :: writer
        type(nodal_field) :: fields(2)
        type(nodal_vector_field) :: vectors(2)
        type(cell_field) :: cell_fields(1)
        type(cell_vector_field) :: cell_vectors(2)
        real(real64), allocatable, dimension(:,:) :: samples, cells, nodes
        real(real64), allocatable, dimension(:) :: cell_valid, node_valid
        integer :: n

        call model%validate(error)
        if (len(error) /= 0) return
        if (size(potential) /= size(model%node_ids) .or. &
            .not. all(ieee_is_finite(potential))) then
            error = 'Electrostatic potential must be finite and nodal'
            return
        end if
        if (.not. allocated(report%cell_ids) .or. &
            .not. allocated(report%weights) .or. &
            .not. allocated(report%electric_field) .or. &
            .not. allocated(report%electric_displacement)) then
            error = 'Electrostatic report arrays must be allocated'
            return
        end if
        n = size(report%weights)
        if (size(report%electric_field,1) /= 3 .or. &
            size(report%electric_field,2) /= n .or. &
            size(report%electric_displacement,1) /= 3 .or. &
            size(report%electric_displacement,2) /= n) then
            error = 'Electrostatic report field dimensions are inconsistent'
            return
        end if
        allocate(samples(6,n))
        samples(:3,:) = report%electric_field
        samples(4:,:) = report%electric_displacement
        call average_quadrature_samples( &
            model, &
            report%cell_ids, &
            report%weights, &
            samples, &
            cells, &
            nodes, &
            cell_valid, &
            node_valid, &
            error &
        )
        if (len(error) /= 0) return
        fields(1)%name = 'potential'
        fields(1)%values = potential
        fields(2)%name = 'recovered_field_valid'
        fields(2)%values = node_valid
        cell_fields(1)%name = 'recovered_field_valid'
        cell_fields(1)%values = cell_valid
        vectors(1)%name = 'electric_field'
        vectors(1)%values = nodes(:3,:)
        vectors(2)%name = 'electric_displacement'
        vectors(2)%values = nodes(4:,:)
        cell_vectors(1)%name = 'electric_field'
        cell_vectors(1)%values = cells(:3,:)
        cell_vectors(2)%name = 'electric_displacement'
        cell_vectors(2)%values = cells(4:,:)
        call writer%write_with_vectors( &
            filename, &
            model, &
            error, &
            fields=fields, &
            vectors=vectors, &
            cell_fields=cell_fields, &
            cell_vectors=cell_vectors &
        )
    end subroutine
end module
