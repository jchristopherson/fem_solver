! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_electrical
    !! Quasistatic electrical conduction and Joule-heating source evaluation.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix
    use fem_mesh, only : mesh, cell_triangle6, cell_quadrilateral8, &
        cell_quadrilateral9, cell_tetrahedron10, cell_hexahedron20
    use fem_boundary_conditions, only : neumann_condition, robin_condition
    use fem_diffusion, only : scalar_diffusion_data, tensor_diffusion_data, &
        tensor_diffusion_data_3d, constant_diffusion_data, &
        cell_diffusion_data, diffusion_report, assemble_diffusion_with_fields, &
        assemble_diffusion_with_tensor, assemble_diffusion_with_tensor_3d, &
        report_diffusion
    implicit none
    private
    public :: electrical_conduction_problem, assemble_electrical_conduction
    public :: compute_joule_heating
    public :: electrical_field_report
    public :: report_electrical_fields

    type :: electrical_conduction_problem
        !! Data for steady conduction, -div(sigma grad(phi)) = source.
        type(mesh) :: model
            !! Reference planar or spatial mesh.
        class(scalar_diffusion_data), allocatable :: conductivity, source
            !! Electrical conductivity and volumetric current source.
        class(tensor_diffusion_data), allocatable :: tensor
            !! Planar anisotropic electrical conductivity.
        class(tensor_diffusion_data_3d), allocatable :: tensor_3d
            !! Spatial anisotropic electrical conductivity.
        character(:), allocatable :: field_name
            !! Electric-potential field name matched to boundary conditions.
    end type

    type :: electrical_field_report
        !! Physical electrical quantities at volume quadrature points.
        integer(int64), allocatable, dimension(:) :: cell_ids
            !! External cell ID for each quadrature point.
        real(real64), allocatable, dimension(:,:) :: positions
            !! Physical positions, shape (3, number of samples).
        real(real64), allocatable, dimension(:) :: weights
            !! Physical quadrature weights.
        real(real64), allocatable, dimension(:,:) :: electric_field
            !! Electric field in V/m, shape (3, number of samples).
        real(real64), allocatable, dimension(:,:) :: current_density
            !! Current density in A/m^2, shape (3, number of samples).
        real(real64), allocatable, dimension(:) :: joule_heating
            !! Joule heat density in W/m^3.
    end type
contains
! ------------------------------------------------------------------------------
    subroutine assemble_electrical_conduction(problem, time, matrix, rhs, &
        error, neumann, robin, boundary_degree, volume_degree)
        !! Assemble quasistatic conduction without essential constraints.
        type(electrical_conduction_problem), intent(in) :: problem
            !! Electrical material, source, and mesh data.
        real(real64), intent(in) :: time
            !! Evaluation time passed to material and boundary data.
        type(csr_matrix), intent(out) :: matrix
            !! Assembled conductivity matrix, empty on failure.
        real(real64), allocatable, intent(out) :: rhs(:)
            !! Assembled current-source and natural-load vector.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(neumann_condition), optional, intent(in) :: neumann(:)
            !! Natural data in the diffusion convention.
        type(robin_condition), optional, intent(in) :: robin(:)
            !! Robin data in the diffusion convention.
        integer, optional, intent(in) :: boundary_degree
            !! Boundary quadrature degree, 2 through 13.
        integer, optional, intent(in) :: volume_degree
            !! Volume quadrature degree, 2 through 13.
        integer :: models

        call validate_electrical_problem(problem,error)
        if (len(error) /= 0) return
        models = count([allocated(problem%conductivity), &
            allocated(problem%tensor),allocated(problem%tensor_3d)])
        if (models /= 1) then
            error = 'Allocate exactly one electrical conductivity model'
            return
        end if
        if (allocated(problem%conductivity)) then
            call assemble_diffusion_with_fields(problem%model, &
                problem%conductivity,problem%source,problem%field_name,time, &
                matrix,rhs,error,neumann,robin,boundary_degree,volume_degree)
        else if (allocated(problem%tensor)) then
            call assemble_diffusion_with_tensor(problem%model,problem%tensor, &
                problem%source,problem%field_name,time,matrix,rhs,error, &
                neumann,robin,boundary_degree,volume_degree)
        else
            call assemble_diffusion_with_tensor_3d(problem%model, &
                problem%tensor_3d,problem%source,problem%field_name,time, &
                matrix,rhs,error,neumann,robin,boundary_degree,volume_degree)
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine compute_joule_heating(problem, potential, time, heating, error, &
        volume_degree)
        !! Return conservative per-cell averages of J dot E for thermal input.
        type(electrical_conduction_problem), intent(in) :: problem
            !! Electrical material and mesh used to obtain POTENTIAL.
        real(real64), intent(in) :: potential(:)
            !! Finite nodal potential in mesh node order.
        real(real64), intent(in) :: time
            !! Evaluation time passed to conductivity data.
        type(cell_diffusion_data), intent(out) :: heating
            !! Per-cell average heat source in W/m^3; boundary entries are zero.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        integer, optional, intent(in) :: volume_degree
            !! Volume quadrature degree used for source integration.
        type(constant_diffusion_data) :: zero_source
        type(cell_diffusion_data) :: result
        type(diffusion_report) :: report
        real(real64), allocatable :: integrated(:), measures(:)
        real(real64) :: density, field(3)
        integer :: cell, i, ncell, degree, stat
        character(512) :: message

        call validate_electrical_problem(problem,error)
        if (len(error) /= 0) return
        call problem%model%validate(error)
        if (len(error) /= 0) return
        if (count([allocated(problem%conductivity), &
            allocated(problem%tensor),allocated(problem%tensor_3d)]) /= 1) then
            error = 'Allocate exactly one electrical conductivity model'
            return
        end if
        zero_source%value = 0d0
        degree = default_volume_degree(problem%model)
        if (present(volume_degree)) degree = volume_degree
        if (allocated(problem%conductivity)) then
            call report_diffusion(problem%model,zero_source,potential, &
                problem%field_name,time,[integer ::],report,error, &
                conductivity=problem%conductivity,volume_degree=degree)
        else if (allocated(problem%tensor)) then
            call report_diffusion(problem%model,zero_source,potential, &
                problem%field_name,time,[integer ::],report,error, &
                tensor=problem%tensor,volume_degree=degree)
        else
            call report_diffusion(problem%model,zero_source,potential, &
                problem%field_name,time,[integer ::],report,error, &
                tensor_3d=problem%tensor_3d,volume_degree=degree)
        end if
        if (len(error) /= 0) return
        ncell = size(problem%model%cell_ids)
        allocate(result%values(ncell),integrated(ncell),measures(ncell), &
            stat=stat,errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate Joule-heating data: '//trim(message)
            return
        end if
        result%values = 0d0
        integrated = 0d0
        measures = 0d0
        cell = 1
        do i = 1, size(report%weights)
            cell = next_cell(problem%model%cell_ids,report%cell_ids(i),cell)
            if (cell == 0) then
                error = 'Joule-heating report references an unknown cell'
                return
            end if
            call electrical_point_response( &
                problem, &
                report%positions(:,i), &
                time, &
                cell, &
                report%cell_ids(i), &
                report%fluxes(:,i), &
                field, &
                density, &
                error &
            )
            if (len(error) /= 0) return
            integrated(cell) = integrated(cell)+density*report%weights(i)
            measures(cell) = measures(cell)+report%weights(i)
        end do
        if (.not. all(ieee_is_finite(integrated)) .or. &
            .not. all(ieee_is_finite(measures))) then
            error = 'Integrated Joule-heating data is nonfinite'
            return
        end if
        do cell = 1, ncell
            if (measures(cell) <= 0d0) cycle
            result%values(cell) = integrated(cell)/measures(cell)
        end do
        if (.not. all(ieee_is_finite(result%values))) then
            error = 'Cell-average Joule-heating data is nonfinite'
            return
        end if
        heating = result
    end subroutine
! ------------------------------------------------------------------------------
    pure integer function next_cell(cell_ids, id, start) result(cell)
        !! Find a cell by ID, searching forward from an earlier position.
        !! Reports list their points in mesh cell order, so a forward search
        !! keeps the whole report linear in the mesh size.
        integer(int64), intent(in) :: cell_ids(:)
            !! External cell IDs in mesh order.
        integer(int64), intent(in) :: id
            !! ID to find.
        integer, intent(in) :: start
            !! Positive position of the previous match.

        do cell = start, size(cell_ids)
            if (cell_ids(cell) == id) return
        end do
        cell = 0
    end function
! ------------------------------------------------------------------------------
    subroutine report_electrical_fields(problem, potential, time, report, &
        error, volume_degree)
        !! Recover electrical quantities at quadrature points or report error.
        type(electrical_conduction_problem), intent(in) :: problem
            !! Electrical mesh and conductivity used for the solution.
        real(real64), intent(in), dimension(:) :: potential
            !! Finite nodal potential in mesh node order.
        real(real64), intent(in) :: time
            !! Finite conductivity evaluation time.
        type(electrical_field_report), intent(out) :: report
            !! Recovered samples, empty on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        integer, optional, intent(in) :: volume_degree
            !! Volume quadrature degree used for recovery.
        type(electrical_field_report) :: result
        type(diffusion_report) :: diffusion
        type(constant_diffusion_data) :: zero_source
        integer :: degree, i, cell, n

        call validate_electrical_problem(problem,error)
        if (len(error) /= 0) return
        call problem%model%validate(error)
        if (len(error) /= 0) return
        if (count([allocated(problem%conductivity), &
            allocated(problem%tensor),allocated(problem%tensor_3d)]) /= 1) then
            error = 'Allocate exactly one electrical conductivity model'
            return
        end if
        degree = default_volume_degree(problem%model)
        if (present(volume_degree)) degree = volume_degree
        zero_source%value = 0d0
        if (allocated(problem%conductivity)) then
            call report_diffusion( &
                problem%model, zero_source, potential, problem%field_name, &
                time, [integer ::], diffusion, error, &
                conductivity=problem%conductivity, volume_degree=degree &
            )
        else if (allocated(problem%tensor)) then
            call report_diffusion( &
                problem%model, zero_source, potential, problem%field_name, &
                time, [integer ::], diffusion, error, &
                tensor=problem%tensor, volume_degree=degree &
            )
        else
            call report_diffusion( &
                problem%model, zero_source, potential, problem%field_name, &
                time, [integer ::], diffusion, error, &
                tensor_3d=problem%tensor_3d, volume_degree=degree &
            )
        end if
        if (len(error) /= 0) return
        n = size(diffusion%weights)
        result%cell_ids = diffusion%cell_ids
        result%positions = diffusion%positions
        result%weights = diffusion%weights
        result%current_density = diffusion%fluxes
        allocate(result%electric_field(3,n),result%joule_heating(n))
        cell = 1
        do i = 1, n
            cell = next_cell(problem%model%cell_ids,diffusion%cell_ids(i), &
                cell)
            if (cell == 0) then
                error = 'Electrical report references an unknown cell'
                return
            end if
            call electrical_point_response( &
                problem, &
                diffusion%positions(:,i), &
                time, &
                cell, &
                diffusion%cell_ids(i), &
                diffusion%fluxes(:,i), &
                result%electric_field(:,i), &
                result%joule_heating(i), &
                error &
            )
            if (len(error) /= 0) return
        end do
        report = result
    end subroutine
! ------------------------------------------------------------------------------
    subroutine electrical_point_response(problem, position, time, cell, &
        cell_id, current, field, density, error)
        !! Recover E and J dot E from the current and conductivity.
        type(electrical_conduction_problem), intent(in) :: problem
            !! Problem containing exactly one conductivity model.
        real(real64), intent(in) :: position(3)
            !! Physical quadrature position.
        real(real64), intent(in) :: time
            !! Conductivity evaluation time.
        integer, intent(in) :: cell
            !! One-based mesh cell index.
        integer(int64), intent(in) :: cell_id
            !! External mesh cell ID.
        real(real64), intent(in) :: current(3)
            !! Physical current density.
        real(real64), intent(out) :: field(3)
            !! Electric field.
        real(real64), intent(out) :: density
            !! Joule heat density.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64) :: conductivity, tensor(3,3), scale
        character(:), allocatable :: data_error
        integer :: dim

        field = 0d0
        density = 0d0
        if (allocated(problem%conductivity)) then
            call problem%conductivity%evaluate( &
                position, time, cell, cell_id, conductivity, data_error &
            )
        else if (allocated(problem%tensor)) then
            tensor = 0d0
            dim = 2
            call problem%tensor%evaluate( &
                position, time, cell, cell_id, tensor(:2,:2), data_error &
            )
        else
            tensor = 0d0
            dim = 3
            call problem%tensor_3d%evaluate( &
                position, time, cell, cell_id, tensor, data_error &
            )
        end if
        if (.not. allocated(data_error)) then
            error = 'Electrical conductivity did not return an error status'
            return
        else if (len(data_error) /= 0) then
            error = 'Electrical conductivity evaluation failed: '//data_error
            return
        end if
        if (allocated(problem%conductivity)) then
            if (.not. ieee_is_finite(conductivity) .or. &
                conductivity <= 0d0) then
                error = 'Electrical conductivity must be finite and positive'
                return
            end if
            field = current/conductivity
        else
            tensor(:dim,:dim) = 0.5d0*(tensor(:dim,:dim)+ &
                transpose(tensor(:dim,:dim)))
            scale = maxval(abs(tensor(:dim,:dim)))
            if (.not. ieee_is_finite(scale) .or. scale <= 0d0) then
                error = 'Electrical conductivity tensor is invalid'
                return
            end if
            call solve_scaled_spd( &
                tensor(:dim,:dim), current(:dim), field(:dim), error &
            )
            if (len(error) /= 0) return
        end if
        density = dot_product(current,field)
        if (.not. all(ieee_is_finite(field)) .or. &
            .not. ieee_is_finite(density) .or. density < 0d0) then
            error = 'Electrical field or Joule-heating density is invalid'
            return
        end if
        error = ''
    end subroutine
! ------------------------------------------------------------------------------
    subroutine validate_electrical_problem(problem, error)
        !! Check required electrical source and field data.
        type(electrical_conduction_problem), intent(in) :: problem
            !! Problem data to validate.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.

        error = ''
        if (.not. allocated(problem%source) .or. &
            .not. allocated(problem%field_name)) then
            error = 'Electrical source and field name must be allocated'
            return
        end if
        if (len(problem%field_name) == 0) &
            error = 'Electrical field name must not be empty'
    end subroutine
! ------------------------------------------------------------------------------
    integer function default_volume_degree(model) result(degree)
        !! Select the field-based diffusion default for the mesh order.
        type(mesh), intent(in) :: model
            !! Mesh whose supported cells determine the default degree.
        integer :: i, kind

        degree = 2
        do i = 1, size(model%cell_types)
            kind = model%cell_types(i)
            if (kind == cell_triangle6 .or. kind == cell_quadrilateral8 .or. &
                kind == cell_quadrilateral9 .or. &
                kind == cell_tetrahedron10 .or. &
                kind == cell_hexahedron20) then
                degree = 4
                return
            end if
        end do
    end function
! ------------------------------------------------------------------------------
    subroutine solve_scaled_spd(matrix, rhs, solution, error)
        !! Solve a small SPD system after scaling its matrix.
        real(real64), intent(in) :: matrix(:,:)
            !! Symmetric positive-definite conductivity tensor.
        real(real64), intent(in) :: rhs(:)
            !! Current-density vector.
        real(real64), intent(out) :: solution(:)
            !! Tensor-inverse times RHS.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64) :: a(3,3), lower(3,3), y(3), scale, value
        integer :: n, i, j

        error = ''
        n = size(rhs)
        if (size(matrix,1) /= n .or. size(matrix,2) /= n .or. &
            size(solution) /= n .or. n < 1 .or. n > 3 .or. &
            .not. all(ieee_is_finite(matrix)) .or. &
            .not. all(ieee_is_finite(rhs))) then
            error = 'Invalid Joule-heating tensor system'
            return
        end if
        scale = maxval(abs(matrix))
        if (scale <= 0d0) then
            error = 'Electrical conductivity tensor is not positive definite'
            return
        end if
        a = 0d0
        a(:n,:n) = matrix/scale
        lower = 0d0
        do i = 1, n
            do j = 1, i
                value = a(i,j)-dot_product(lower(i,:j-1),lower(j,:j-1))
                if (i == j) then
                    if (.not. ieee_is_finite(value) .or. value <= 0d0) then
                        error = 'Electrical conductivity tensor is not positive definite'
                        return
                    end if
                    lower(i,j) = sqrt(value)
                else
                    lower(i,j) = value/lower(j,j)
                end if
            end do
        end do
        y = 0d0
        do i = 1, n
            y(i) = (rhs(i)-dot_product(lower(i,:i-1),y(:i-1)))/lower(i,i)
        end do
        solution = 0d0
        do i = n, 1, -1
            solution(i) = (y(i)-dot_product(lower(i+1:n,i), &
                solution(i+1:n)))/lower(i,i)
        end do
        solution = solution/scale
        if (.not. all(ieee_is_finite(solution))) &
            error = 'Joule-heating tensor solve produced nonfinite data'
    end subroutine
end module
