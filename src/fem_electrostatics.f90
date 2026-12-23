! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_electrostatics
    !! Linear dielectric electrostatics on planar and spatial meshes.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix
    use fem_mesh, only : mesh
    use fem_boundary_conditions, only : neumann_condition, robin_condition
    use fem_diffusion, only : scalar_diffusion_data, diffusion_report, &
        assemble_diffusion_with_fields, report_diffusion
    implicit none
    private
    public :: electrostatic_problem, electrostatic_field_report
    public :: assemble_electrostatic_potential
    public :: report_electrostatic_fields

    type :: electrostatic_problem
        !! Mesh, dielectric permittivity, and free-charge data.
        type(mesh) :: model
            !! Planar XY or spatial XYZ mesh.
        class(scalar_diffusion_data), allocatable :: permittivity
            !! Absolute dielectric permittivity in F/m.
        class(scalar_diffusion_data), allocatable :: charge_density
            !! Free-charge density in C/m^3; planar results are per unit depth.
        character(:), allocatable :: field_name
            !! Electric-potential field name used by boundary descriptions.
    end type

    type :: electrostatic_field_report
        !! Electric field and displacement at volume quadrature points.
        integer(int64), allocatable :: cell_ids(:)
            !! External ID of the volume cell for each sample.
        real(real64), allocatable :: positions(:,:)
            !! Physical sample positions, shape (3,number of samples).
        real(real64), allocatable :: weights(:)
            !! Physical quadrature weights.
        real(real64), allocatable :: electric_field(:,:)
            !! Electric field in V/m, shape (3,number of samples).
        real(real64), allocatable :: electric_displacement(:,:)
            !! Electric displacement in C/m^2, shape (3,number of samples).
    end type
contains
! ------------------------------------------------------------------------------
    subroutine assemble_electrostatic_potential(problem, time, matrix, rhs, &
        error, neumann, robin, boundary_degree, volume_degree)
        !! Assemble -div(epsilon*grad(phi)) = free charge.
        type(electrostatic_problem), intent(in) :: problem
            !! Dielectric data and mesh.
        real(real64), intent(in) :: time
            !! Finite evaluation time passed to material and boundary data.
        type(csr_matrix), intent(out) :: matrix
            !! Assembled dielectric matrix, empty on failure.
        real(real64), allocatable, intent(out) :: rhs(:)
            !! Assembled free-charge and natural-load vector.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        type(neumann_condition), optional, intent(in) :: neumann(:)
            !! Prescribed outward electric-displacement flux.
        type(robin_condition), optional, intent(in) :: robin(:)
            !! Generalized potential/displacement boundary data.
        integer, optional, intent(in) :: boundary_degree
            !! Boundary quadrature degree, 2 through 13.
        integer, optional, intent(in) :: volume_degree
            !! Volume quadrature degree, 2 through 13.

        call validate_electrostatic_problem(problem,error)
        if (len(error) /= 0) return
        call assemble_diffusion_with_fields(problem%model, &
            problem%permittivity,problem%charge_density,problem%field_name, &
            time,matrix,rhs,error,neumann,robin,boundary_degree,volume_degree)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine report_electrostatic_fields(problem, potential, time, report, &
        error, neumann, robin, boundary_degree, volume_degree)
        !! Evaluate electric field and displacement at volume quadrature points.
        type(electrostatic_problem), intent(in) :: problem
            !! Dielectric data and mesh used for the solution.
        real(real64), intent(in) :: potential(:)
            !! Finite nodal potential in mesh node order.
        real(real64), intent(in) :: time
            !! Finite evaluation time passed to material data.
        type(electrostatic_field_report), intent(out) :: report
            !! Quadrature fields, empty on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        type(neumann_condition), optional, intent(in) :: neumann(:)
            !! Prescribed outward electric-displacement flux.
        type(robin_condition), optional, intent(in) :: robin(:)
            !! Generalized potential/displacement boundary data.
        integer, optional, intent(in) :: boundary_degree
            !! Boundary quadrature degree, 2 through 13.
        integer, optional, intent(in) :: volume_degree
            !! Volume quadrature degree, 2 through 13.
        type(diffusion_report) :: diffusion
        type(electrostatic_field_report) :: result
        integer :: i, cell
        real(real64) :: permittivity
        character(:), allocatable :: data_error

        call validate_electrostatic_problem(problem,error)
        if (len(error) /= 0) return
        if (.not. ieee_is_finite(time)) then
            error = 'Electrostatic evaluation time must be finite'
            return
        end if
        call report_diffusion(problem%model,problem%charge_density,potential, &
            problem%field_name,time,[integer ::],diffusion,error, &
            conductivity=problem%permittivity,neumann=neumann,robin=robin, &
            boundary_degree=boundary_degree,volume_degree=volume_degree)
        if (len(error) /= 0) return
        result%cell_ids = diffusion%cell_ids
        result%positions = diffusion%positions
        result%weights = diffusion%weights
        result%electric_displacement = diffusion%fluxes
        allocate(result%electric_field(3,size(diffusion%weights)))
        do i = 1, size(diffusion%weights)
            cell = findloc(problem%model%cell_ids,diffusion%cell_ids(i),dim=1)
            if (cell == 0) then
                error = 'Electrostatic report references an unknown cell'
                return
            end if
            call problem%permittivity%evaluate(diffusion%positions(:,i),time, &
                cell,diffusion%cell_ids(i),permittivity,data_error)
            if (.not. allocated(data_error)) then
                error = 'Permittivity did not return an error status'
                return
            else if (len(data_error) /= 0) then
                error = 'Permittivity evaluation failed: '//data_error
                return
            end if
            if (.not. ieee_is_finite(permittivity) .or. &
                permittivity <= 0d0) then
                error = 'Permittivity must be finite and positive'
                return
            end if
            result%electric_field(:,i) = &
                diffusion%fluxes(:,i)/permittivity
            if (.not. all(ieee_is_finite(result%electric_field(:,i)))) then
                error = 'Electric-field report contains nonfinite values'
                return
            end if
        end do
        report = result
    end subroutine
! ------------------------------------------------------------------------------
    subroutine validate_electrostatic_problem(problem, error)
        !! Check required electrostatic data before assembly or reporting.
        type(electrostatic_problem), intent(in) :: problem
            !! Data to validate.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.

        error = ''
        if (.not. allocated(problem%permittivity) .or. &
            .not. allocated(problem%charge_density) .or. &
            .not. allocated(problem%field_name)) then
            error = 'Permittivity, charge density, and field name are required'
            return
        end if
        if (len(problem%field_name) == 0) &
            error = 'Electrostatic field name must not be empty'
    end subroutine
end module
