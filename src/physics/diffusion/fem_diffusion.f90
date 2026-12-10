! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_diffusion
    !! Steady scalar diffusion on planar linear triangles.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix
    use fem_mesh, only : mesh, cell_point, cell_line, cell_triangle
    use fem_elements, only : reference_element, create_element
    use fem_mapping, only : map_gradients_2d
    use fem_quadrature, only : quadrature_rule, create_quadrature
    use fem_assembly, only : nodal_dof_map, csr_assembler
    use fem_boundary_conditions, only : boundary_condition, &
        neumann_condition, robin_condition
    implicit none
    private
    public :: assemble_diffusion
    public :: assemble_diffusion_with_fields
    public :: scalar_diffusion_data
    public :: constant_diffusion_data
    public :: cell_diffusion_data
    public :: assemble_diffusion_with_tensor
    public :: tensor_diffusion_data
    public :: constant_tensor_diffusion_data
    public :: cell_tensor_diffusion_data

    type, abstract :: scalar_diffusion_data
        !! Extend to supply conductivity or source data at a quadrature point.
    contains
        procedure(evaluate_diffusion_data), deferred :: evaluate
    end type

    type, extends(scalar_diffusion_data) :: constant_diffusion_data
        !! Scalar data independent of position, time and cell.
        real(real64) :: value = 0d0
            !! Constant value, in the units required by its use.
    contains
        procedure :: evaluate => evaluate_constant_data
    end type

    type, extends(scalar_diffusion_data) :: cell_diffusion_data
        !! Piecewise constant data indexed by the mesh cell array position.
        real(real64), allocatable, dimension(:) :: values
            !! Values indexed by mesh cell position, including positions
            !! occupied by ignored cells. Only triangle entries are evaluated.
    contains
        procedure :: evaluate => evaluate_cell_data
    end type

    type, abstract :: tensor_diffusion_data
        !! Extend to supply an XY conductivity tensor at a quadrature point.
    contains
        procedure(evaluate_tensor_data), deferred :: evaluate
    end type

    type, extends(tensor_diffusion_data) :: constant_tensor_diffusion_data
        !! Position- and time-independent XY conductivity tensor.
        real(real64) :: value(2,2) = 0d0
            !! Conductivity in global XY coordinates.
    contains
        procedure :: evaluate => evaluate_constant_tensor
    end type

    type, extends(tensor_diffusion_data) :: cell_tensor_diffusion_data
        !! Piecewise constant XY tensors indexed by mesh cell position.
        real(real64), allocatable, dimension(:,:,:) :: values
            !! Array shaped (2,2,n), indexed by the mesh cell array position.
    contains
        procedure :: evaluate => evaluate_cell_tensor
    end type

    abstract interface
        subroutine evaluate_diffusion_data(this, position, time, cell_index, &
            cell_id, value, error)
            !! Evaluate data without modifying the mesh or committed state.
            !! Failure must return a nonempty error.
            import :: scalar_diffusion_data, real64, int64
            class(scalar_diffusion_data), intent(in) :: this
                !! Data implementation.
            real(real64), intent(in) :: position(3)
                !! Physical quadrature point; z is zero.
            real(real64), intent(in) :: time
                !! Finite evaluation time.
            integer, intent(in) :: cell_index
                !! One-based index into mesh cell arrays.
            integer(int64), intent(in) :: cell_id
                !! External ID of the triangle being integrated.
            real(real64), intent(out) :: value
                !! Evaluated scalar on success.
            character(:), allocatable, intent(out) :: error
                !! Allocated empty string on success, diagnostic on failure.
        end subroutine
        subroutine evaluate_tensor_data(this, position, time, cell_index, &
            cell_id, value, error)
            !! Evaluate conductivity without modifying committed state.
            import :: tensor_diffusion_data, real64, int64
            class(tensor_diffusion_data), intent(in) :: this
                !! Tensor data implementation.
            real(real64), intent(in) :: position(3)
                !! Physical quadrature point; z is zero.
            real(real64), intent(in) :: time
                !! Finite evaluation time.
            integer, intent(in) :: cell_index
                !! One-based index into mesh cell arrays.
            integer(int64), intent(in) :: cell_id
                !! External triangle ID.
            real(real64), intent(out) :: value(2,2)
                !! Conductivity tensor in global XY coordinates.
            character(:), allocatable, intent(out) :: error
                !! Allocated empty string on success, diagnostic on failure.
        end subroutine
    end interface
contains
! ------------------------------------------------------------------------------
    subroutine evaluate_constant_tensor(this, position, time, cell_index, &
        cell_id, value, error)
        !! Return the stored conductivity tensor.
        class(constant_tensor_diffusion_data), intent(in) :: this
            !! Constant tensor data.
        real(real64), intent(in) :: position(3)
            !! Physical position; ignored.
        real(real64), intent(in) :: time
            !! Evaluation time; ignored.
        integer, intent(in) :: cell_index
            !! Mesh cell index; ignored.
        integer(int64), intent(in) :: cell_id
            !! External cell ID; ignored.
        real(real64), intent(out) :: value(2,2)
            !! Stored conductivity tensor.
        character(:), allocatable, intent(out) :: error
            !! Empty on success.
        value = this%value
        error = ''
    end subroutine
! ------------------------------------------------------------------------------
    subroutine evaluate_cell_tensor(this, position, time, cell_index, cell_id, &
        value, error)
        !! Return the tensor at the mesh cell index, or an error if missing.
        class(cell_tensor_diffusion_data), intent(in) :: this
            !! Per-cell tensor data.
        real(real64), intent(in) :: position(3)
            !! Physical position; ignored.
        real(real64), intent(in) :: time
            !! Evaluation time; ignored.
        integer, intent(in) :: cell_index
            !! One-based index into the final dimension of values.
        integer(int64), intent(in) :: cell_id
            !! External cell ID; ignored.
        real(real64), intent(out) :: value(2,2)
            !! Cell tensor on success; zero on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        value = 0d0
        error = ''
        if (.not. allocated(this%values)) then
            error = 'Per-cell tensor values must be allocated'
        else if (size(this%values,1) /= 2 .or. size(this%values,2) /= 2) then
            error = 'Per-cell tensors must have shape (2,2,n)'
        else if (cell_index < 1 .or. cell_index > size(this%values,3)) then
            error = 'Per-cell tensor value is missing'
        else
            value = this%values(:,:,cell_index)
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine evaluate_constant_data(this, position, time, cell_index, &
        cell_id, value, error)
        !! Return the constant for any quadrature point and cell.
        class(constant_diffusion_data), intent(in) :: this
            !! Constant scalar data.
        real(real64), intent(in) :: position(3)
            !! Physical position; ignored.
        real(real64), intent(in) :: time
            !! Evaluation time; ignored.
        integer, intent(in) :: cell_index
            !! Mesh cell index; ignored.
        integer(int64), intent(in) :: cell_id
            !! External cell ID; ignored.
        real(real64), intent(out) :: value
            !! Stored value.
        character(:), allocatable, intent(out) :: error
            !! Empty on success.
        value = this%value
        error = ''
    end subroutine
! ------------------------------------------------------------------------------
    subroutine evaluate_cell_data(this, position, time, cell_index, cell_id, &
        value, error)
        !! Return the value at the mesh cell index, or an error if missing.
        class(cell_diffusion_data), intent(in) :: this
            !! Per-cell scalar data.
        real(real64), intent(in) :: position(3)
            !! Physical position; ignored.
        real(real64), intent(in) :: time
            !! Evaluation time; ignored.
        integer, intent(in) :: cell_index
            !! One-based index into values.
        integer(int64), intent(in) :: cell_id
            !! External cell ID; ignored.
        real(real64), intent(out) :: value
            !! Cell value on success; zero on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        value = 0d0
        error = ''
        if (.not. allocated(this%values)) then
            error = 'Per-cell diffusion values must be allocated'
        else if (cell_index < 1 .or. cell_index > size(this%values)) then
            error = 'Per-cell diffusion value is missing'
        else
            value = this%values(cell_index)
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assemble_diffusion(model, conductivity, source, field_name, &
        time, matrix, rhs, error, neumann, robin, boundary_degree)
        !! Assemble -div(k grad u) = source in the global XY plane. Natural
        !! data uses q = n dot (k grad u): Neumann contributes +q to the RHS;
        !! a*u + b*q = g contributes a/b to the matrix and g/b to the RHS.
        !! Point and linear line cells are ignored except when a line is
        !! targeted by a natural condition. Every node must belong to a
        !! triangle; other cell types are rejected. Targeted lines must be
        !! exterior triangle edges. Overlapping descriptions are rejected.
        !! Outputs are empty on error; essential conditions are not applied.
        type(mesh), intent(in) :: model
            !! Valid mesh of counterclockwise linear XY triangles, with
            !! optional point and linear line cells. All z coordinates are 0.
        real(real64), intent(in) :: conductivity
            !! Positive finite constant isotropic conductivity.
        real(real64), intent(in) :: source
            !! Finite constant volumetric source per unit planar area.
        character(*), intent(in) :: field_name
            !! Nonempty scalar field name, matched to natural conditions.
        real(real64), intent(in) :: time
            !! Finite time passed to boundary value evaluations.
        type(csr_matrix), intent(out) :: matrix
            !! Assembled square CSR matrix, empty on failure.
        real(real64), allocatable, intent(out), dimension(:) :: rhs
            !! Assembled nodal RHS, unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        type(neumann_condition), optional, intent(in), dimension(:) :: neumann
            !! Prescribed outward flux descriptions, indexed by line-cell ID.
        type(robin_condition), optional, intent(in), dimension(:) :: robin
            !! Robin descriptions indexed by line-cell ID; b must be nonzero
            !! and all evaluated coefficients and ratios must be finite.
        integer, optional, intent(in) :: boundary_degree
            !! Boundary quadrature exactness degree, 2 to 13; defaults to 2.
            !! Increase it for spatially varying or nonpolynomial data.
        type(constant_diffusion_data) :: conductivity_data, source_data

        conductivity_data%value = conductivity
        source_data%value = source
        call assemble_diffusion_core(model, conductivity_data, source_data, &
            field_name, time, matrix, rhs, error, neumann, robin, &
            boundary_degree, constant_input=.true.)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assemble_diffusion_with_fields(model, conductivity, source, &
        field_name, time, matrix, rhs, error, neumann, robin, boundary_degree, &
        volume_degree)
        !! Assemble steady planar diffusion with data evaluated at triangle
        !! quadrature points. The existing boundary and mesh restrictions of
        !! assemble_diffusion apply. Outputs are empty on error.
        type(mesh), intent(in) :: model
            !! Mesh of positively oriented linear XY triangles, with optional
            !! point and linear line cells.
        class(scalar_diffusion_data), intent(in) :: conductivity
            !! Scalar conductivity; every evaluated value must be finite
            !! and positive.
        class(scalar_diffusion_data), intent(in) :: source
            !! Source per unit planar area; evaluated values must be finite.
        character(*), intent(in) :: field_name
            !! Nonempty scalar field name, matched to natural conditions.
        real(real64), intent(in) :: time
            !! Finite time passed to volume and boundary evaluations.
        type(csr_matrix), intent(out) :: matrix
            !! Assembled square CSR matrix, empty on failure.
        real(real64), allocatable, intent(out), dimension(:) :: rhs
            !! Assembled nodal RHS, unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        type(neumann_condition), optional, intent(in), dimension(:) :: neumann
            !! Prescribed outward flux descriptions, indexed by line-cell ID.
        type(robin_condition), optional, intent(in), dimension(:) :: robin
            !! Robin descriptions indexed by line-cell ID.
        integer, optional, intent(in) :: boundary_degree
            !! Boundary quadrature degree, 2 to 13; defaults to 2.
        integer, optional, intent(in) :: volume_degree
            !! Triangle quadrature degree, 2 to 13; defaults to 2. Increase
            !! for higher-order or nonpolynomial conductivity and source data.

        call assemble_diffusion_core(model, conductivity, source, field_name, &
            time, matrix, rhs, error, neumann, robin, boundary_degree, &
            volume_degree, .false.)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assemble_diffusion_with_tensor(model, conductivity, source, &
        field_name, time, matrix, rhs, error, neumann, robin, boundary_degree, &
        volume_degree)
        !! Assemble planar diffusion with a symmetric positive-definite XY
        !! conductivity tensor evaluated at each volume quadrature point.
        !! The mesh, boundary and output contracts match assemble_diffusion.
        type(mesh), intent(in) :: model
            !! Mesh of positively oriented linear XY triangles, with optional
            !! point and linear line cells.
        class(tensor_diffusion_data), intent(in) :: conductivity
            !! Finite symmetric positive-definite conductivity at every point.
        class(scalar_diffusion_data), intent(in) :: source
            !! Source per unit planar area; evaluated values must be finite.
        character(*), intent(in) :: field_name
            !! Nonempty scalar field name, matched to natural conditions.
        real(real64), intent(in) :: time
            !! Finite time passed to volume and boundary evaluations.
        type(csr_matrix), intent(out) :: matrix
            !! Assembled square CSR matrix, empty on failure.
        real(real64), allocatable, intent(out), dimension(:) :: rhs
            !! Assembled nodal RHS, unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        type(neumann_condition), optional, intent(in), dimension(:) :: neumann
            !! Prescribed outward flux descriptions, indexed by line-cell ID.
        type(robin_condition), optional, intent(in), dimension(:) :: robin
            !! Robin descriptions indexed by line-cell ID.
        integer, optional, intent(in) :: boundary_degree
            !! Boundary quadrature degree, 2 to 13; defaults to 2.
        integer, optional, intent(in) :: volume_degree
            !! Volume quadrature degree, 2 to 13; defaults to 2.
        type(constant_diffusion_data) :: unused_scalar

        call assemble_diffusion_core(model, unused_scalar, source, field_name, &
            time, matrix, rhs, error, neumann, robin, boundary_degree, &
            volume_degree, .false., conductivity)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assemble_diffusion_core(model, conductivity, source, &
        field_name, time, matrix, rhs, error, neumann, robin, &
        boundary_degree, volume_degree, constant_input, tensor)
        !! Assemble shared volume and natural-boundary contributions.
        type(mesh), intent(in) :: model
            !! Mesh of linear XY triangles and optional lower-dimensional cells.
        class(scalar_diffusion_data), intent(in) :: conductivity
            !! Scalar conductivity data.
        class(scalar_diffusion_data), intent(in) :: source
            !! Scalar source data.
        character(*), intent(in) :: field_name
            !! Name of the scalar field.
        real(real64), intent(in) :: time
            !! Evaluation time.
        type(csr_matrix), intent(out) :: matrix
            !! Assembled matrix, empty on failure.
        real(real64), allocatable, intent(out), dimension(:) :: rhs
            !! Assembled vector, unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, diagnostic on failure.
        type(neumann_condition), optional, intent(in), dimension(:) :: neumann
            !! Prescribed natural flux descriptions.
        type(robin_condition), optional, intent(in), dimension(:) :: robin
            !! Robin descriptions.
        integer, optional, intent(in) :: boundary_degree
            !! Boundary quadrature degree.
        integer, optional, intent(in) :: volume_degree
            !! Volume quadrature degree for variable data.
        logical, intent(in) :: constant_input
            !! True only for the constant scalar entry point.
        class(tensor_diffusion_data), optional, intent(in) :: tensor
            !! Tensor conductivity; when present, scalar conductivity is unused.
        type(nodal_dof_map) :: map
        type(csr_assembler) :: assembler
        class(reference_element), allocatable :: triangle, line
        type(quadrature_rule) :: triangle_rule, line_rule
        real(real64), allocatable, dimension(:) :: values
        real(real64), allocatable, dimension(:,:) :: ref_grad, physical_grad
        real(real64), allocatable, dimension(:,:) :: line_values
        real(real64), allocatable, dimension(:,:) :: triangle_values
        integer, allocatable, dimension(:) :: dofs, id_table
        integer, allocatable, dimension(:) :: edge_a, edge_b, edge_count
        integer, allocatable, dimension(:) :: edge_owner, edge_cell
        logical, allocatable, dimension(:) :: used
        real(real64) :: local_matrix(3,3), local_rhs(3), integrated_shape(3)
        real(real64) :: scaled_gradients(3,2)
        real(real64) :: det, area, reference_area, position(3)
        real(real64) :: conductivity_value, source_value, average_k, weight
        real(real64) :: tensor_value(2,2), average_tensor(2,2), scaled(2,2)
        real(real64) :: tensor_scale, offdiag
        integer :: i, j, p, k, cell, first, nodes(3), ntri, nt, edge_size
        integer :: table_size, slot, a, b, degree, vdegree, owner, stat
        character(512) :: message
        character(32) :: cell_text
        character(:), allocatable :: data_error

        call model%validate(error)
        if (len(error) /= 0) return
        if (.not. ieee_is_finite(time)) then
            error = 'Diffusion evaluation time must be finite'
            return
        end if
        if (len_trim(field_name) == 0) then
            error = 'Diffusion field name must be nonempty'
            return
        end if
        if (constant_input) then
            select type (conductivity)
            type is (constant_diffusion_data)
                conductivity_value = conductivity%value
            class default
                error = 'Constant conductivity data is required'
                return
            end select
            select type (source)
            type is (constant_diffusion_data)
                source_value = source%value
            class default
                error = 'Constant source data is required'
                return
            end select
            if (.not. ieee_is_finite(conductivity_value) .or. &
                .not. ieee_is_finite(source_value)) then
                error = 'Diffusion coefficients must be finite'
                return
            end if
            if (conductivity_value <= 0d0) then
                error = 'Conductivity must be positive'
                return
            end if
        end if
        if (.not. all(ieee_is_finite(model%coordinates))) then
            error = 'Diffusion mesh coordinates must be finite'
            return
        end if
        if (any(model%coordinates(3,:) /= 0d0)) then
            error = 'Diffusion mesh must lie in the global XY plane'
            return
        end if
        degree = 2
        if (present(boundary_degree)) degree = boundary_degree
        if (degree < 2 .or. degree > 13) then
            error = 'Boundary quadrature degree must be between 2 and 13'
            return
        end if
        vdegree = 1
        if (.not. constant_input) vdegree = 2
        if (present(volume_degree)) vdegree = volume_degree
        if (vdegree < 1 .or. vdegree > 13 .or. &
            (.not. constant_input .and. vdegree < 2)) then
            error = 'Volume quadrature degree must be between 2 and 13'
            return
        end if
        nt = size(model%cell_ids)
        ntri = count(model%cell_types == cell_triangle)
        if (ntri == 0 .or. size(model%node_ids) == 0) then
            error = 'Diffusion mesh must contain triangles and nodes'
            return
        end if
        if (ntri > (huge(ntri)-1)/6 .or. nt > (huge(nt)-1)/2) then
            error = 'Diffusion mesh exceeds lookup capacity'
            return
        end if
        edge_size = 6*ntri+1
        table_size = 2*nt+1
        allocate(used(size(model%node_ids)), id_table(table_size), &
            edge_a(edge_size), edge_b(edge_size), edge_count(edge_size), &
            edge_owner(edge_size), edge_cell(edge_size), &
            stat=stat, errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate diffusion workspace: ' // trim(message)
            return
        end if
        used = .false.
        id_table = 0
        edge_a = 0
        edge_b = 0
        edge_count = 0
        edge_owner = 0
        edge_cell = 0
        do cell = 1, nt
            slot = int(modulo(model%cell_ids(cell), int(table_size,int64)))+1
            do while (id_table(slot) /= 0)
                i = abs(id_table(slot))
                if (model%cell_ids(i) == model%cell_ids(cell)) exit
                slot = mod(slot,table_size)+1
            end do
            if (id_table(slot) == 0) then
                id_table(slot) = cell
            else
                id_table(slot) = -abs(id_table(slot))
            end if
            select case (model%cell_types(cell))
            case (cell_triangle)
                first = model%offsets(cell)
                nodes = model%connectivity(first:first+2)
                used(nodes) = .true.
                do i = 1, 3
                    a = min(nodes(i),nodes(mod(i,3)+1))
                    b = max(nodes(i),nodes(mod(i,3)+1))
                    slot = edge_slot(a,b)
                    edge_a(slot) = a
                    edge_b(slot) = b
                    edge_count(slot) = edge_count(slot)+1
                end do
            case (cell_point, cell_line)
                cycle
            case default
                error = 'Diffusion supports only linear triangles, ' // &
                    'lines and points'
                return
            end select
        end do
        if (.not. all(used)) then
            error = 'Every diffusion node must belong to a triangle'
            return
        end if
        call map%initialize(model, 1, error)
        if (len(error) /= 0) return
        call assembler%initialize(map%size(), error)
        if (len(error) /= 0) return
        call create_element(cell_triangle, triangle, error)
        if (len(error) /= 0) return
        call create_quadrature(cell_triangle, vdegree, triangle_rule, error)
        if (len(error) /= 0) return
        integrated_shape = 0d0
        reference_area = sum(triangle_rule%weights)
        allocate(triangle_values(3,size(triangle_rule%weights)))
        do p = 1, size(triangle_rule%weights)
            call triangle%evaluate(triangle_rule%points(:,p), values, &
                error, ref_grad)
            if (len(error) /= 0) return
            triangle_values(:,p) = values
            integrated_shape = integrated_shape + &
                values*triangle_rule%weights(p)
        end do
        do cell = 1, nt
            if (model%cell_types(cell) /= cell_triangle) cycle
            call map%cell_dofs(cell, dofs, error)
            if (len(error) /= 0) return
            call map_gradients_2d(model%coordinates(1:2,dofs), ref_grad, &
                physical_grad, det, error)
            if (len(error) /= 0) then
                error = 'Invalid diffusion triangle: ' // error
                return
            end if
            area = det*reference_area
            if (area <= 0d0 .or. .not. ieee_is_finite(area)) then
                error = 'Diffusion triangle area is not representable'
                return
            end if
            ! Incorporating area before the dot product avoids squaring
            ! extreme physical gradients or underflowing k*area prematurely.
            scaled_gradients = sqrt(area)*physical_grad
            if (constant_input) then
                average_k = conductivity_value
                local_rhs = source_value*(det*integrated_shape)
            else
                average_k = 0d0
                average_tensor = 0d0
                local_rhs = 0d0
                do p = 1, size(triangle_rule%weights)
                    position = matmul(model%coordinates(:,dofs), &
                        triangle_values(:,p))
                    if (.not. all(ieee_is_finite(position))) then
                        error = 'Volume quadrature position is not finite'
                        return
                    end if
                    if (present(tensor)) then
                        call evaluate_tensor()
                        if (len(error) /= 0) return
                    else
                        call evaluate_volume_data(conductivity, &
                            'Conductivity', conductivity_value)
                        if (len(error) /= 0) return
                        if (conductivity_value <= 0d0) then
                            error = 'Conductivity must be positive at every ' // &
                                'volume quadrature point on cell ' // &
                                trim(cell_text)
                            return
                        end if
                    end if
                    call evaluate_volume_data(source, 'Source', source_value)
                    if (len(error) /= 0) return
                    weight = triangle_rule%weights(p)/reference_area
                    if (present(tensor)) then
                        average_tensor = average_tensor + tensor_value*weight
                    else
                        average_k = average_k + conductivity_value*weight
                    end if
                    local_rhs = local_rhs + source_value* &
                        (det*(triangle_values(:,p)*triangle_rule%weights(p)))
                end do
                if (.not. ieee_is_finite(average_k) .or. &
                    .not. all(ieee_is_finite(average_tensor)) .or. &
                    .not. all(ieee_is_finite(local_rhs))) then
                    error = 'Volume quadrature produced nonfinite contributions'
                    return
                end if
            end if
            do j = 1, 3
                do i = 1, 3
                    if (present(tensor)) then
                        local_matrix(i,j) = dot_product(scaled_gradients(i,:), &
                            matmul(average_tensor,scaled_gradients(j,:)))
                    else
                        local_matrix(i,j) = average_k* &
                            dot_product(scaled_gradients(i,:), &
                                scaled_gradients(j,:))
                    end if
                end do
            end do
            call assembler%add(dofs, error, local_matrix, local_rhs)
            if (len(error) /= 0) return
        end do
        call create_element(cell_line, line, error)
        if (len(error) /= 0) return
        call create_quadrature(cell_line, degree, line_rule, error)
        if (len(error) /= 0) return
        allocate(line_values(2,size(line_rule%weights)))
        do p = 1, size(line_rule%weights)
            call line%evaluate(line_rule%points(:,p), values, error)
            if (len(error) /= 0) return
            line_values(:,p) = values
        end do
        owner = 0
        if (present(neumann)) then
            do k = 1, size(neumann)
                owner = owner+1
                call add_natural(neumann(k), owner)
                if (len(error) /= 0) return
            end do
        end if
        if (present(robin)) then
            do k = 1, size(robin)
                owner = owner+1
                call add_natural(robin(k), owner)
                if (len(error) /= 0) return
            end do
        end if
        call assembler%finalize(matrix, rhs, error)
    contains
! ------------------------------------------------------------------------------
        subroutine evaluate_tensor()
            !! Evaluate and validate an XY tensor at the current point.
            call tensor%evaluate(position, time, cell, model%cell_ids(cell), &
                tensor_value, data_error)
            write(cell_text, '(i0)') model%cell_ids(cell)
            if (.not. allocated(data_error)) then
                error = 'Tensor evaluation did not return an error status'
                return
            else if (len(data_error) /= 0) then
                error = 'Tensor evaluation failed on cell ' // &
                    trim(cell_text) // ': ' // data_error
                return
            end if
            if (.not. all(ieee_is_finite(tensor_value))) then
                error = 'Conductivity tensor must be finite on cell ' // &
                    trim(cell_text)
                return
            end if
            tensor_scale = maxval(abs(tensor_value))
            if (tensor_scale <= 0d0) then
                error = 'Conductivity tensor must be positive definite'
                return
            end if
            scaled = tensor_value/tensor_scale
            if (abs(scaled(1,2)-scaled(2,1)) > 64d0*epsilon(1d0)) then
                error = 'Conductivity tensor must be symmetric'
                return
            end if
            offdiag = 0.5d0*scaled(1,2)+0.5d0*scaled(2,1)
            if (scaled(1,1) <= 0d0 .or. scaled(2,2) <= 0d0 .or. &
                scaled(1,1)*scaled(2,2)-offdiag*offdiag <= 0d0) then
                error = 'Conductivity tensor must be positive definite'
                return
            end if
            tensor_value(1,2) = 0.5d0*tensor_value(1,2) + &
                0.5d0*tensor_value(2,1)
            tensor_value(2,1) = tensor_value(1,2)
        end subroutine
! ------------------------------------------------------------------------------
        subroutine evaluate_volume_data(data, label, value)
            !! Evaluate one scalar field and attach the cell ID to failures.
            class(scalar_diffusion_data), intent(in) :: data
                !! Conductivity or source data to evaluate.
            character(*), intent(in) :: label
                !! Data name used in diagnostics.
            real(real64), intent(out) :: value
                !! Finite value on success.

            call data%evaluate(position, time, cell, model%cell_ids(cell), &
                value, data_error)
            write(cell_text, '(i0)') model%cell_ids(cell)
            if (.not. allocated(data_error)) then
                error = label // ' evaluation did not return an error ' // &
                    'status on cell ' // trim(cell_text)
            else if (len(data_error) /= 0) then
                error = label // ' evaluation failed on cell ' // &
                    trim(cell_text) // ': ' // data_error
            else if (.not. ieee_is_finite(value)) then
                error = label // ' must be finite on cell ' // trim(cell_text)
            end if
        end subroutine
! ------------------------------------------------------------------------------
        integer function edge_slot(first_node, second_node) result(index)
            !! Find the hash slot for an ordered pair of node indices.
            integer, intent(in) :: first_node
                !! Smaller one-based node index.
            integer, intent(in) :: second_node
                !! Larger one-based node index.
            index = int(modulo(int(first_node,int64)*2147483647_int64 + &
                int(second_node,int64), int(edge_size,int64)))+1
            do while (edge_a(index) /= 0)
                if (edge_a(index) == first_node .and. &
                    edge_b(index) == second_node) exit
                index = mod(index,edge_size)+1
            end do
        end function
! ------------------------------------------------------------------------------
        subroutine add_natural(condition, condition_number)
            !! Validate one description and add its exterior edge integrals.
            class(boundary_condition), intent(in) :: condition
                !! Neumann or Robin condition for this scalar field.
            integer, intent(in) :: condition_number
                !! Unique description number for overlap detection.
            real(real64) :: position(3), edge_matrix(2,2), edge_rhs(2)
            real(real64) :: length, weight, flux, coefficient, av, bv, gv
            integer :: target, index, edge, q, m, n, edge_nodes(2)

            call condition%validate(error)
            if (len(error) /= 0) return
            if (trim(condition%field_name) /= trim(field_name) .or. &
                condition%component /= 1) then
                error = 'Natural condition must match the scalar field'
                return
            end if
            do target = 1, size(condition%target_ids)
                index = int(modulo(condition%target_ids(target), &
                    int(table_size,int64)))+1
                do while (id_table(index) /= 0)
                    edge = abs(id_table(index))
                    if (model%cell_ids(edge) == &
                        condition%target_ids(target)) exit
                    index = mod(index,table_size)+1
                end do
                if (id_table(index) <= 0) then
                    error = 'Natural boundary cell ID is missing or ambiguous'
                    return
                end if
                edge = id_table(index)
                if (model%cell_types(edge) /= cell_line) then
                    error = 'Natural boundary target must be a linear line cell'
                    return
                end if
                edge_nodes = model%connectivity( &
                    model%offsets(edge):model%offsets(edge)+1)
                index = edge_slot(minval(edge_nodes),maxval(edge_nodes))
                if (edge_count(index) /= 1) then
                    error = 'Natural boundary target is not an exterior edge'
                    return
                end if
                if (edge_owner(index) /= 0) then
                    if (edge_owner(index) == condition_number .and. &
                        edge_cell(index) == edge) cycle
                    error = 'Natural boundary descriptions overlap on an edge'
                    return
                end if
                edge_owner(index) = condition_number
                edge_cell(index) = edge
                length = norm2(model%coordinates(1:2,edge_nodes(2))- &
                    model%coordinates(1:2,edge_nodes(1)))
                if (.not. ieee_is_finite(length) .or. length <= 0d0) then
                    error = 'Natural boundary edge length must be ' // &
                        'finite and positive'
                    return
                end if
                edge_matrix = 0d0
                edge_rhs = 0d0
                do q = 1, size(line_rule%weights)
                    position = matmul(model%coordinates(:,edge_nodes), &
                        line_values(:,q))
                    weight = (length/2d0)*line_rule%weights(q)
                    if (.not. all(ieee_is_finite(position)) .or. &
                        .not. ieee_is_finite(weight) .or. weight <= 0d0) then
                        error = 'Natural boundary mapping is not representable'
                        return
                    end if
                    coefficient = 0d0
                    select type (condition)
                    type is (neumann_condition)
                        flux = condition%flux%evaluate(position,time)
                    type is (robin_condition)
                        av = condition%a%evaluate(position,time)
                        bv = condition%b%evaluate(position,time)
                        gv = condition%g%evaluate(position,time)
                        if (.not. ieee_is_finite(av) .or. &
                            .not. ieee_is_finite(bv) .or. &
                            .not. ieee_is_finite(gv)) then
                            error = 'Robin coefficients must be finite'
                            return
                        end if
                        if (bv == 0d0) then
                            error = 'Robin coefficient b must be nonzero'
                            return
                        end if
                        if (abs(bv) < 1d0) then
                            if (abs(av) > huge(av)*abs(bv) .or. &
                                abs(gv) > huge(gv)*abs(bv)) then
                                error = 'Robin coefficient ratio is not finite'
                                return
                            end if
                        end if
                        coefficient = av/bv
                        flux = gv/bv
                    class default
                        error = 'Unsupported natural boundary condition'
                        return
                    end select
                    if (.not. ieee_is_finite(flux) .or. &
                        .not. ieee_is_finite(coefficient)) then
                        error = 'Natural boundary data must be finite'
                        return
                    end if
                    do m = 1, 2
                        edge_rhs(m) = edge_rhs(m) + &
                            weight*flux*line_values(m,q)
                        do n = 1, 2
                            edge_matrix(m,n) = edge_matrix(m,n) + &
                                weight*coefficient*line_values(m,q)* &
                                line_values(n,q)
                        end do
                    end do
                end do
                call map%cell_dofs(edge, dofs, error)
                if (len(error) /= 0) return
                call assembler%add(dofs, error, edge_matrix, edge_rhs)
                if (len(error) /= 0) return
            end do
        end subroutine
    end subroutine
end module
