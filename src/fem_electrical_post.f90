! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_electrical_post
    !! ParaView output for electrical conduction.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use fem_mesh, only : mesh, nodal_field, nodal_vector_field, &
        cell_field, cell_vector_field
    use fem_vtu, only : vtu_writer
    use fem_electrical, only : electrical_field_report
    use fem_post_processing, only : average_quadrature_samples
    implicit none
    private
    public :: write_electrical_vtu
contains
! ------------------------------------------------------------------------------
    subroutine write_electrical_vtu(filename, model, potential, report, error)
        !! Write potential and averaged electrical quantities or report error.
        character(*), intent(in) :: filename
            !! VTU output path; existing files are replaced when opened.
        type(mesh), intent(in) :: model
            !! Mesh corresponding to the potential and report.
        real(real64), intent(in), dimension(:) :: potential
            !! Finite nodal potential in mesh node order.
        type(electrical_field_report), intent(in) :: report
            !! Electric field, current density and Joule-heating samples.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(vtu_writer) :: writer
        type(nodal_field) :: fields(3)
        type(nodal_vector_field) :: vectors(2)
        type(cell_field) :: cell_fields(2)
        type(cell_vector_field) :: cell_vectors(2)
        real(real64), allocatable, dimension(:,:) :: samples, cells, nodes
        real(real64), allocatable, dimension(:) :: cell_valid, node_valid
        integer :: n

        call model%validate(error)
        if (len(error) /= 0) return
        if (size(potential) /= size(model%node_ids) .or. &
            .not. all(ieee_is_finite(potential))) then
            error = 'Electrical potential must be finite and nodal'
            return
        end if
        if (.not. allocated(report%cell_ids) .or. &
            .not. allocated(report%weights) .or. &
            .not. allocated(report%electric_field) .or. &
            .not. allocated(report%current_density) .or. &
            .not. allocated(report%joule_heating)) then
            error = 'Electrical report arrays must be allocated'
            return
        end if
        n = size(report%weights)
        if (size(report%electric_field,1) /= 3 .or. &
            size(report%electric_field,2) /= n .or. &
            size(report%current_density,1) /= 3 .or. &
            size(report%current_density,2) /= n .or. &
            size(report%joule_heating) /= n) then
            error = 'Electrical report field dimensions are inconsistent'
            return
        end if
        allocate(samples(7,n))
        samples(:3,:) = report%electric_field
        samples(4:6,:) = report%current_density
        samples(7,:) = report%joule_heating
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
        fields(3)%name = 'joule_heating'
        fields(3)%values = nodes(7,:)
        cell_fields(1)%name = 'recovered_field_valid'
        cell_fields(1)%values = cell_valid
        cell_fields(2)%name = 'joule_heating'
        cell_fields(2)%values = cells(7,:)
        vectors(1)%name = 'electric_field'
        vectors(1)%values = nodes(:3,:)
        vectors(2)%name = 'current_density'
        vectors(2)%values = nodes(4:6,:)
        cell_vectors(1)%name = 'electric_field'
        cell_vectors(1)%values = cells(:3,:)
        cell_vectors(2)%name = 'current_density'
        cell_vectors(2)%values = cells(4:6,:)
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
