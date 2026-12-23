! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_thermal_post
    !! ParaView output for thermal conduction solutions.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use fem_mesh, only : mesh, nodal_field, nodal_vector_field, &
        cell_field, cell_vector_field
    use fem_vtu, only : vtu_writer
    use fem_diffusion, only : diffusion_report
    use fem_post_processing, only : average_quadrature_samples
    implicit none
    private
    public :: write_thermal_vtu
contains
! ------------------------------------------------------------------------------
    subroutine write_thermal_vtu(filename, model, temperature, report, error)
        !! Write temperature and averaged heat flux or return a diagnostic.
        character(*), intent(in) :: filename
            !! Output VTU path; an existing file is replaced when opened.
        type(mesh), intent(in) :: model
            !! Mesh corresponding to the temperature and report.
        real(real64), intent(in), dimension(:) :: temperature
            !! Finite nodal temperature in mesh node order.
        type(diffusion_report), intent(in) :: report
            !! Physical heat-flux samples at quadrature points.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(vtu_writer) :: writer
        type(nodal_field) :: fields(2)
        type(nodal_vector_field) :: vectors(1)
        type(cell_field) :: cell_fields(1)
        type(cell_vector_field) :: cell_vectors(1)
        real(real64), allocatable, dimension(:,:) :: cells, nodes
        real(real64), allocatable, dimension(:) :: cell_valid, node_valid

        call model%validate(error)
        if (len(error) /= 0) return
        if (size(temperature) /= size(model%node_ids) .or. &
            .not. all(ieee_is_finite(temperature))) then
            error = 'Temperature must be finite and nodal'
            return
        end if
        if (.not. allocated(report%cell_ids) .or. &
            .not. allocated(report%weights) .or. &
            .not. allocated(report%fluxes)) then
            error = 'Thermal report arrays must be allocated'
            return
        end if
        if (size(report%fluxes,1) /= 3) then
            error = 'Thermal flux samples must have three components'
            return
        end if
        call average_quadrature_samples( &
            model, &
            report%cell_ids, &
            report%weights, &
            report%fluxes, &
            cells, &
            nodes, &
            cell_valid, &
            node_valid, &
            error &
        )
        if (len(error) /= 0) return
        fields(1)%name = 'temperature'
        fields(1)%values = temperature
        fields(2)%name = 'recovered_field_valid'
        fields(2)%values = node_valid
        cell_fields(1)%name = 'recovered_field_valid'
        cell_fields(1)%values = cell_valid
        vectors(1)%name = 'heat_flux'
        vectors(1)%values = nodes
        cell_vectors(1)%name = 'heat_flux'
        cell_vectors(1)%values = cells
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
