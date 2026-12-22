! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_diffusion
    !! Steady scalar diffusion on planar and spatial isoparametric cells.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix, matmul
    use fem_mesh, only : mesh, cell_point, cell_line, cell_line3, &
        cell_triangle, cell_triangle6, cell_quadrilateral, &
        cell_quadrilateral8, cell_quadrilateral9, cell_tetrahedron, &
        cell_tetrahedron10, cell_hexahedron, cell_hexahedron20
    use fem_elements, only : reference_element, create_element
    use fem_mapping, only : map_gradients_2d, map_gradients_3d
    use fem_quadrature, only : quadrature_rule, create_quadrature
    use fem_assembly, only : nodal_dof_map, csr_assembler, csr_pattern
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
    public :: assemble_diffusion_with_tensor_3d
    public :: tensor_diffusion_data_3d
    public :: constant_tensor_diffusion_data_3d
    public :: cell_tensor_diffusion_data_3d
    public :: nonlinear_diffusion_data
    public :: assemble_nonlinear_diffusion
    public :: assemble_nonlinear_diffusion_residual
    public :: assemble_diffusion_capacity
    public :: diffusion_report
    public :: report_diffusion

    type :: diffusion_report
        !! Steady volume flux samples and weak-form conservation quantities.
        integer, private :: boundary_count = 0
            !! Number of natural boundary entries populated during assembly.
        integer(int64), allocatable :: cell_ids(:)
            !! Volume cell ID for each quadrature point.
        real(real64), allocatable :: positions(:,:)
            !! Physical quadrature positions, shape (3,number of points).
        real(real64), allocatable :: fluxes(:,:)
            !! Physical flux -K grad(u), shape (3,number of points).
        real(real64), allocatable :: weights(:)
            !! Physical quadrature weights.
        integer(int64), allocatable :: boundary_ids(:)
            !! Targeted natural boundary cell IDs.
        real(real64), allocatable :: boundary_fluxes(:)
            !! Integrated outward physical flux for each boundary ID.
        integer(int64), allocatable :: reaction_node_ids(:)
            !! External node IDs corresponding to the requested fixed DOFs.
        real(real64), allocatable :: reactions(:)
            !! Outward physical flux reactions at those fixed DOFs.
        real(real64) :: source = 0d0
            !! Integrated volumetric source.
        real(real64) :: balance = 0d0
            !! Source minus natural and reaction outward physical fluxes.
    end type

    type, abstract :: scalar_diffusion_data
        !! Extend to supply conductivity or source data at a quadrature point.
    contains
        procedure(evaluate_diffusion_data), deferred :: evaluate
    end type

    type, abstract :: nonlinear_diffusion_data
        !! Memoryless scalar conductivity and its derivative with respect to u.
    contains
        procedure(evaluate_nonlinear_data), deferred :: evaluate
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
            !! occupied by ignored cells. Only volume entries are evaluated.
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

    type, abstract :: tensor_diffusion_data_3d
        !! Extend to supply an XYZ conductivity tensor at a quadrature point.
    contains
        procedure(evaluate_tensor_data_3d), deferred :: evaluate
    end type

    type, extends(tensor_diffusion_data_3d) :: constant_tensor_diffusion_data_3d
        !! Position- and time-independent XYZ conductivity tensor.
        real(real64) :: value(3,3) = 0d0
            !! Conductivity in global XYZ coordinates.
    contains
        procedure :: evaluate => evaluate_constant_tensor_3d
    end type

    type, extends(tensor_diffusion_data_3d) :: cell_tensor_diffusion_data_3d
        !! Piecewise constant XYZ tensors indexed by mesh cell position.
        real(real64), allocatable, dimension(:,:,:) :: values
            !! Array shaped (3,3,n), indexed by the mesh cell array position.
    contains
        procedure :: evaluate => evaluate_cell_tensor_3d
    end type

    abstract interface
        subroutine evaluate_nonlinear_data(this, position, time, cell_index, &
            cell_id, state, value, derivative, error)
            !! Evaluate conductivity and its state derivative without mutation.
            import :: nonlinear_diffusion_data, real64, int64
            class(nonlinear_diffusion_data), intent(in) :: this
                !! Conductivity implementation.
            real(real64), intent(in) :: position(3)
                !! Physical quadrature point.
            real(real64), intent(in) :: time
                !! Evaluation time.
            integer, intent(in) :: cell_index
                !! One-based mesh cell position.
            integer(int64), intent(in) :: cell_id
                !! External cell identifier.
            real(real64), intent(in) :: state
                !! Interpolated solution at the quadrature point.
            real(real64), intent(out) :: value
                !! Positive conductivity on success.
            real(real64), intent(out) :: derivative
                !! Derivative of conductivity with respect to state.
            character(:), allocatable, intent(out) :: error
                !! Allocated empty string on success, diagnostic otherwise.
        end subroutine
        subroutine evaluate_diffusion_data(this, position, time, cell_index, &
            cell_id, value, error)
            !! Evaluate data without modifying the mesh or committed state.
            !! Failure must return a nonempty error.
            import :: scalar_diffusion_data, real64, int64
            class(scalar_diffusion_data), intent(in) :: this
                !! Data implementation.
            real(real64), intent(in) :: position(3)
                !! Physical quadrature point in global coordinates.
            real(real64), intent(in) :: time
                !! Finite evaluation time.
            integer, intent(in) :: cell_index
                !! One-based index into mesh cell arrays.
            integer(int64), intent(in) :: cell_id
                !! External ID of the volume cell being integrated.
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
        subroutine evaluate_tensor_data_3d(this, position, time, cell_index, &
            cell_id, value, error)
            !! Evaluate 3D conductivity without modifying committed state.
            import :: tensor_diffusion_data_3d, real64, int64
            class(tensor_diffusion_data_3d), intent(in) :: this
                !! Tensor data implementation.
            real(real64), intent(in) :: position(3)
                !! Physical quadrature point in global XYZ coordinates.
            real(real64), intent(in) :: time
                !! Finite evaluation time.
            integer, intent(in) :: cell_index
                !! One-based index into mesh cell arrays.
            integer(int64), intent(in) :: cell_id
                !! External volume-cell ID.
            real(real64), intent(out) :: value(3,3)
                !! Conductivity tensor in global XYZ coordinates.
            character(:), allocatable, intent(out) :: error
                !! Allocated empty string on success, diagnostic on failure.
        end subroutine
    end interface
contains
! ------------------------------------------------------------------------------
    subroutine evaluate_constant_tensor_3d(this, position, time, cell_index, &
        cell_id, value, error)
        !! Return the stored three-dimensional conductivity tensor.
        class(constant_tensor_diffusion_data_3d), intent(in) :: this
            !! Constant tensor data.
        real(real64), intent(in) :: position(3)
            !! Physical position; ignored.
        real(real64), intent(in) :: time
            !! Evaluation time; ignored.
        integer, intent(in) :: cell_index
            !! Mesh cell index; ignored.
        integer(int64), intent(in) :: cell_id
            !! External cell ID; ignored.
        real(real64), intent(out) :: value(3,3)
            !! Stored conductivity tensor.
        character(:), allocatable, intent(out) :: error
            !! Empty on success.
        value = this%value
        error = ''
    end subroutine
! ------------------------------------------------------------------------------
    subroutine evaluate_cell_tensor_3d(this, position, time, cell_index, &
        cell_id, value, error)
        !! Return the XYZ tensor at the mesh cell index, or an error.
        class(cell_tensor_diffusion_data_3d), intent(in) :: this
            !! Per-cell tensor data.
        real(real64), intent(in) :: position(3)
            !! Physical position; ignored.
        real(real64), intent(in) :: time
            !! Evaluation time; ignored.
        integer, intent(in) :: cell_index
            !! One-based index into the final dimension of values.
        integer(int64), intent(in) :: cell_id
            !! External cell ID; ignored.
        real(real64), intent(out) :: value(3,3)
            !! Cell tensor on success; zero on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        value = 0d0
        error = ''
        if (.not. allocated(this%values)) then
            error = 'Per-cell tensor values must be allocated'
        else if (size(this%values,1) /= 3 .or. size(this%values,2) /= 3) then
            error = 'Per-cell tensors must have shape (3,3,n)'
        else if (cell_index < 1 .or. cell_index > size(this%values,3)) then
            error = 'Per-cell tensor value is missing'
        else
            value = this%values(:,:,cell_index)
        end if
    end subroutine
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
        !! Assemble -div(k grad u) = source in 2D or 3D. Natural
        !! data uses q = n dot (k grad u): Neumann contributes +q to the RHS;
        !! a*u + b*q = g contributes a/b to the matrix and g/b to the RHS.
        !! Point and lower-dimensional cells are ignored except when targeted
        !! by a natural condition. Every node must belong to a volume cell.
        !! Natural targets must be exterior edges in 2D or faces in 3D.
        !! Overlapping descriptions are rejected.
        !! Outputs are empty on error; essential conditions are not applied.
        type(mesh), intent(in) :: model
            !! Valid XY triangle/quadrilateral or XYZ tetrahedral/hexahedral
            !! mesh, with supported lower-dimensional boundary cells.
            !! Planar cells must be positively oriented with z coordinates 0.
        real(real64), intent(in) :: conductivity
            !! Positive finite constant isotropic conductivity.
        real(real64), intent(in) :: source
            !! Finite constant source per unit area (2D) or volume (3D).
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
            !! Prescribed natural flux descriptions, indexed by boundary ID.
        type(robin_condition), optional, intent(in), dimension(:) :: robin
            !! Robin descriptions indexed by boundary ID; b must be nonzero
            !! and all evaluated coefficients and ratios must be finite.
        integer, optional, intent(in) :: boundary_degree
            !! Boundary quadrature degree, 2 to 13. Defaults to 4 for
            !! quadratic cells, otherwise 2. Quadratic boundary cells require
            !! at least degree 4. Increase for varying or nonpolynomial data.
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
        volume_degree, load_only)
        !! Assemble steady diffusion with data evaluated at volume quadrature
        !! points. The boundary and mesh rules of assemble_diffusion apply.
        !! Outputs are empty on error.
        type(mesh), intent(in) :: model
            !! Valid XY triangle/quadrilateral or XYZ tetrahedral/hexahedral
            !! mesh, with supported lower-dimensional boundary cells.
        class(scalar_diffusion_data), intent(in) :: conductivity
            !! Scalar conductivity; every evaluated value must be finite
            !! and positive.
        class(scalar_diffusion_data), intent(in) :: source
            !! Source per unit area (2D) or volume (3D); values must be finite.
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
            !! Prescribed natural flux descriptions indexed by boundary ID.
        type(robin_condition), optional, intent(in), dimension(:) :: robin
            !! Robin descriptions indexed by boundary ID.
        integer, optional, intent(in) :: boundary_degree
            !! Boundary quadrature degree; see assemble_diffusion.
        integer, optional, intent(in) :: volume_degree
            !! Volume quadrature degree, 2 to 13; defaults to 4 for
            !! quadratic cells, otherwise 2. Quadratic cells require at least
            !! degree 4. Increase for nonpolynomial data.
        logical, optional, intent(in) :: load_only
            !! Skip the conductivity matrix and leave MATRIX empty when true.
            !! The conductivity data is then neither evaluated nor checked.

        call assemble_diffusion_core(model, conductivity, source, field_name, &
            time, matrix, rhs, error, neumann, robin, boundary_degree, &
            volume_degree, .false., residual_only=load_only)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assemble_diffusion_with_tensor(model, conductivity, source, &
        field_name, time, matrix, rhs, error, neumann, robin, boundary_degree, &
        volume_degree, load_only)
        !! Assemble planar diffusion with a symmetric positive-definite XY
        !! conductivity tensor evaluated at each volume quadrature point.
        !! The mesh, boundary and output contracts match assemble_diffusion.
        type(mesh), intent(in) :: model
            !! Valid XY triangle/quadrilateral mesh, with optional line cells.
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
            !! Boundary quadrature degree; see assemble_diffusion.
        integer, optional, intent(in) :: volume_degree
            !! Volume quadrature degree; see assemble_diffusion_with_fields.
        logical, optional, intent(in) :: load_only
            !! Skip the conductivity matrix and leave MATRIX empty when true.
            !! The conductivity data is then neither evaluated nor checked.
        type(constant_diffusion_data) :: unused_scalar

        call assemble_diffusion_core(model, unused_scalar, source, field_name, &
            time, matrix, rhs, error, neumann, robin, boundary_degree, &
            volume_degree, .false., conductivity, residual_only=load_only)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assemble_diffusion_with_tensor_3d(model, conductivity, source, &
        field_name, time, matrix, rhs, error, neumann, robin, boundary_degree, &
        volume_degree, load_only)
        !! Assemble 3D diffusion with an XYZ conductivity tensor.
        !! The tensor must be symmetric positive definite at every volume
        !! quadrature point. Natural conditions target supported face cells.
        type(mesh), intent(in) :: model
            !! Positively oriented tetrahedral or hexahedral volume cells
            !! and optional compatible face cells.
        class(tensor_diffusion_data_3d), intent(in) :: conductivity
            !! Finite symmetric positive-definite XYZ conductivity data.
        class(scalar_diffusion_data), intent(in) :: source
            !! Finite volumetric source data.
        character(*), intent(in) :: field_name
            !! Nonempty scalar field name, matched to natural conditions.
        real(real64), intent(in) :: time
            !! Finite evaluation time.
        type(csr_matrix), intent(out) :: matrix
            !! Assembled square CSR matrix, empty on failure.
        real(real64), allocatable, intent(out), dimension(:) :: rhs
            !! Assembled nodal RHS, unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        type(neumann_condition), optional, intent(in), dimension(:) :: neumann
            !! Prescribed natural flux descriptions indexed by face-cell ID.
        type(robin_condition), optional, intent(in), dimension(:) :: robin
            !! Robin descriptions indexed by face-cell ID.
        integer, optional, intent(in) :: boundary_degree
            !! Face quadrature degree; see assemble_diffusion.
        integer, optional, intent(in) :: volume_degree
            !! Volume quadrature degree; see assemble_diffusion_with_fields.
        logical, optional, intent(in) :: load_only
            !! Skip the conductivity matrix and leave MATRIX empty when true.
            !! The conductivity data is then neither evaluated nor checked.
        type(constant_diffusion_data) :: unused_scalar

        call assemble_diffusion_core(model,unused_scalar,source,field_name, &
            time,matrix,rhs,error,neumann,robin,boundary_degree, &
            volume_degree,.false.,tensor_3d=conductivity, &
            residual_only=load_only)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assemble_nonlinear_diffusion(model, conductivity, source, &
        state, field_name, time, tangent, residual, error, neumann, robin, &
        boundary_degree, volume_degree, retry, pattern)
        !! Assemble the full residual and consistent tangent for -div(k(u)
        !! grad u) = source. Essential constraints are not applied. The mesh,
        !! boundary, quadrature and failure contracts match field assembly.
        type(mesh), intent(in) :: model
            !! Supported planar or spatial mesh.
        class(nonlinear_diffusion_data), intent(in) :: conductivity
            !! Memoryless scalar conductivity and its state derivative.
        class(scalar_diffusion_data), intent(in) :: source
            !! Finite state-independent source data.
        real(real64), intent(in), dimension(:) :: state
            !! Finite nodal values in mesh node order.
        character(*), intent(in) :: field_name
            !! Nonempty scalar field name.
        real(real64), intent(in) :: time
            !! Finite data evaluation time.
        type(csr_matrix), intent(out) :: tangent
            !! Full residual Jacobian, empty on failure.
        real(real64), allocatable, intent(out), dimension(:) :: residual
            !! Full residual, including reactions; unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(neumann_condition), optional, intent(in), dimension(:) :: neumann
            !! Applied natural flux descriptions.
        type(robin_condition), optional, intent(in), dimension(:) :: robin
            !! Robin boundary descriptions.
        integer, optional, intent(in) :: boundary_degree
            !! Boundary quadrature degree; see assemble_diffusion.
        integer, optional, intent(in) :: volume_degree
            !! Volume quadrature degree; see assemble_diffusion_with_fields.
        logical, optional, intent(out) :: retry
            !! True for a finite nonpositive trial conductivity.
        type(csr_pattern), optional, intent(inout) :: pattern
            !! Sparsity structure to reuse between assemblies of one mesh.
        type(constant_diffusion_data) :: unused_scalar

        call assemble_diffusion_core(model,unused_scalar,source,field_name, &
            time,tangent,residual,error,neumann,robin,boundary_degree, &
            volume_degree,.false.,nonlinear=conductivity,state=state, &
            retry=retry,pattern=pattern)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine report_diffusion(model, source, state, field_name, time, &
        fixed_dofs, report, error, conductivity, tensor, tensor_3d, nonlinear, &
        neumann, robin, boundary_degree, volume_degree)
        !! Evaluate physical volume flux samples and weak-form conservation.
        !! Supply exactly one conductivity model. Natural boundary totals use
        !! the prescribed Neumann or Robin data, not gradient-derived fluxes.
        !! Fixed DOF reactions come from the original unconstrained residual.
        !! The report is empty on failure and does not enforce constraints.
        type(mesh), intent(in) :: model
            !! Supported diffusion mesh.
        class(scalar_diffusion_data), intent(in) :: source
            !! Finite state-independent source data.
        real(real64), intent(in), dimension(:) :: state
            !! Finite solution in mesh node order.
        character(*), intent(in) :: field_name
            !! Name matched to natural boundary descriptions.
        real(real64), intent(in) :: time
            !! Finite data evaluation time.
        integer, intent(in), dimension(:) :: fixed_dofs
            !! Unique one-based prescribed DOFs for reaction reporting.
        type(diffusion_report), intent(out) :: report
            !! Samples and balance on success, empty on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        class(scalar_diffusion_data), optional, intent(in) :: conductivity
            !! Scalar conductivity.
        class(tensor_diffusion_data), optional, intent(in) :: tensor
            !! Planar tensor conductivity.
        class(tensor_diffusion_data_3d), optional, intent(in) :: tensor_3d
            !! Spatial tensor conductivity.
        class(nonlinear_diffusion_data), optional, intent(in) :: nonlinear
            !! State-dependent scalar conductivity.
        type(neumann_condition), optional, intent(in), dimension(:) :: neumann
            !! Applied natural flux descriptions.
        type(robin_condition), optional, intent(in), dimension(:) :: robin
            !! Applied Robin descriptions.
        integer, optional, intent(in) :: boundary_degree
            !! Boundary quadrature degree.
        integer, optional, intent(in) :: volume_degree
            !! Volume quadrature degree.
        type(diffusion_report) :: temporary
        type(constant_diffusion_data) :: unused_scalar
        type(csr_matrix) :: matrix
        real(real64), allocatable :: rhs(:), residual(:)
        logical, allocatable :: seen(:)
        integer :: i, n, nb

        error = ''
        if (count([present(conductivity),present(tensor), &
            present(tensor_3d),present(nonlinear)]) /= 1) then
            error = 'Supply exactly one diffusion conductivity model'
            return
        end if
        call model%validate(error)
        if (len(error) /= 0) return
        n = size(model%node_ids)
        if (size(state) /= n .or. .not. all(ieee_is_finite(state))) then
            error = 'Report state must contain one finite value per node'
            return
        end if
        allocate(seen(n))
        seen = .false.
        do i = 1, size(fixed_dofs)
            if (fixed_dofs(i) < 1 .or. fixed_dofs(i) > n) then
                error = 'Reaction DOF is outside the mesh'
                return
            end if
            if (seen(fixed_dofs(i))) then
                error = 'Reaction DOFs must be unique'
                return
            end if
            seen(fixed_dofs(i)) = .true.
        end do
        if (present(conductivity)) then
            call assemble_diffusion_core(model,conductivity,source,field_name, &
                time,matrix,rhs,error,neumann,robin,boundary_degree, &
                volume_degree,.false.,state=state,postprocess=temporary)
        else
            call assemble_diffusion_core(model,unused_scalar,source, &
                field_name,time,matrix,rhs,error,neumann,robin, &
                boundary_degree,volume_degree,.false.,tensor,tensor_3d, &
                nonlinear,state,residual_only=present(nonlinear), &
                postprocess=temporary)
        end if
        if (len(error) /= 0) return
        if (present(nonlinear)) then
            residual = rhs
        else
            residual = matmul(matrix,state)-rhs
        end if
        if (.not. all(ieee_is_finite(residual))) then
            error = 'Diffusion report residual is nonfinite'
            return
        end if
        temporary%reaction_node_ids = model%node_ids(fixed_dofs)
        temporary%reactions = -residual(fixed_dofs)
        nb = temporary%boundary_count
        temporary%boundary_ids = temporary%boundary_ids(:nb)
        temporary%boundary_fluxes = temporary%boundary_fluxes(:nb)
        temporary%balance = temporary%source-sum(temporary%boundary_fluxes) &
            -sum(temporary%reactions)
        if (.not. ieee_is_finite(temporary%balance)) then
            error = 'Diffusion report balance is nonfinite'
            return
        end if
        report = temporary
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assemble_nonlinear_diffusion_residual(model, conductivity, &
        source, state, field_name, time, residual, error, neumann, robin, &
        boundary_degree, volume_degree, retry)
        !! Assemble only the nonlinear residual, without a global tangent.
        !! Other arguments and failure behavior match nonlinear assembly.
        type(mesh), intent(in) :: model
            !! Supported planar or spatial mesh.
        class(nonlinear_diffusion_data), intent(in) :: conductivity
            !! Memoryless scalar conductivity.
        class(scalar_diffusion_data), intent(in) :: source
            !! State-independent source.
        real(real64), intent(in), dimension(:) :: state
            !! Finite nodal trial values.
        character(*), intent(in) :: field_name
            !! Scalar field name.
        real(real64), intent(in) :: time
            !! Finite evaluation time.
        real(real64), allocatable, intent(out), dimension(:) :: residual
            !! Full residual, unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(neumann_condition), optional, intent(in), dimension(:) :: neumann
            !! Applied natural flux descriptions.
        type(robin_condition), optional, intent(in), dimension(:) :: robin
            !! Robin boundary descriptions.
        integer, optional, intent(in) :: boundary_degree
            !! Boundary quadrature degree.
        integer, optional, intent(in) :: volume_degree
            !! Volume quadrature degree.
        logical, optional, intent(out) :: retry
            !! True for a finite nonpositive trial conductivity.
        type(constant_diffusion_data) :: unused_scalar
        type(csr_matrix) :: unused_matrix

        call assemble_diffusion_core(model,unused_scalar,source,field_name, &
            time,unused_matrix,residual,error,neumann,robin,boundary_degree, &
            volume_degree,.false.,nonlinear=conductivity,state=state, &
            residual_only=.true.,retry=retry)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assemble_diffusion_capacity(model, capacity, time, matrix, &
        error, volume_degree)
        !! Assemble the consistent capacity matrix integral(c*N_i*N_j).
        !! Mesh validation and supported cells match field-based diffusion.
        !! No essential constraints are applied. The matrix is empty on error.
        type(mesh), intent(in) :: model
            !! Supported planar or spatial diffusion mesh.
        class(scalar_diffusion_data), intent(in) :: capacity
            !! Positive finite storage coefficient at each quadrature point.
        real(real64), intent(in) :: time
            !! Finite time passed to the coefficient evaluator.
        type(csr_matrix), intent(out) :: matrix
            !! Consistent square CSR capacity matrix, empty on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        integer, optional, intent(in) :: volume_degree
            !! Integration degree from 2 to 13, at least 4 for quadratic
            !! cells. Defaults to 2 for linear and 4 for quadratic cells.
        type(constant_diffusion_data) :: unused_data
        real(real64), allocatable :: unused_rhs(:)

        call assemble_diffusion_core(model,unused_data,unused_data,'capacity', &
            time,matrix,unused_rhs,error,volume_degree=volume_degree, &
            constant_input=.false.,capacity=capacity)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assemble_diffusion_core(model, conductivity, source, &
        field_name, time, matrix, rhs, error, neumann, robin, &
        boundary_degree, volume_degree, constant_input, tensor, tensor_3d, &
        nonlinear, state, capacity, residual_only, retry, postprocess, &
        pattern)
        !! Assemble shared volume and natural-boundary contributions.
        type(mesh), intent(in) :: model
            !! Valid planar or spatial mesh and lower-dimensional cells.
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
        class(tensor_diffusion_data_3d), optional, intent(in) :: tensor_3d
            !! XYZ tensor conductivity for a spatial mesh.
        class(nonlinear_diffusion_data), optional, intent(in) :: nonlinear
            !! Memoryless nonlinear scalar conductivity.
        real(real64), optional, intent(in), dimension(:) :: state
            !! Nodal trial state, present with NONLINEAR.
        class(scalar_diffusion_data), optional, intent(in) :: capacity
            !! When present, assemble a consistent capacity matrix instead.
        logical, optional, intent(in) :: residual_only
            !! Skip the global matrix and return only the vector when true.
        logical, optional, intent(out) :: retry
            !! True when a finite trial conductivity is nonpositive.
        type(diffusion_report), optional, intent(out) :: postprocess
            !! Optional quadrature fluxes and integrated natural data.
        type(csr_pattern), optional, intent(inout) :: pattern
            !! Sparsity structure to reuse between assemblies of one mesh.
        type(nodal_dof_map) :: map
        type(csr_assembler) :: assembler
        class(reference_element), allocatable :: element, line
        type(quadrature_rule) :: volume_rule, line_rule
        real(real64), allocatable, dimension(:) :: values
        real(real64), allocatable, dimension(:,:) :: ref_grad, physical_grad
        real(real64) :: points(3,20)
        real(real64), allocatable, dimension(:,:) :: volume_values
        real(real64), allocatable, dimension(:,:,:) :: volume_derivatives
        real(real64), allocatable, dimension(:,:) :: local_matrix
        real(real64), allocatable, dimension(:) :: local_rhs
        real(real64), allocatable, dimension(:) :: assembled_rhs
        type(diffusion_report) :: post
        integer, allocatable, dimension(:) :: dofs, id_table
        integer, allocatable, dimension(:) :: edge_a, edge_b, edge_count
        integer, allocatable, dimension(:) :: edge_owner, edge_cell, edge_mid
        integer, allocatable, dimension(:) :: face_count, face_owner, face_cell
        integer, allocatable, dimension(:,:) :: face_keys
        integer, allocatable, dimension(:,:,:) :: face_edges
        logical, allocatable, dimension(:) :: used
        real(real64), allocatable, dimension(:,:) :: scaled_gradients
        real(real64) :: det, position(3)
        real(real64) :: conductivity_value, source_value, weight, derivative
        real(real64) :: capacity_value
        real(real64) :: trial_value, trial_gradient(3), gradient_product
        real(real64) :: tensor_value(2,2), scaled(2,2), tensor_xyz(3,3)
        real(real64) :: tensor_scale, offdiag
        integer :: i, j, p, k, cell, first, nodes(20), nvolume, nt, edge_size
        integer :: table_size, slot, a, b, degree, vdegree, owner, stat, nn
        integer :: sample_count, sample_index
        integer(int64) :: total_samples
        integer :: corners, mid, kind, current_kind, face_size, face_nodes(8)
        integer :: face_key(4), face_edge(3,4), nface, nface_nodes, nf, cface
        integer, parameter :: tetra_faces(6,4) = reshape([ &
            1,2,3,5,6,7, 1,2,4,5,9,8, &
            1,3,4,7,10,8, 2,3,4,6,10,9], [6,4])
        integer, parameter :: hex_faces(8,6) = reshape([ &
            1,2,3,4,9,10,11,12, 5,6,7,8,13,14,15,16, &
            1,2,6,5,9,18,13,17, 2,3,7,6,10,19,14,18, &
            3,4,8,7,11,20,15,19, 4,1,5,8,12,17,16,20], [8,6])
        logical :: higher_order, has_quadrilateral, spatial, vector_only
        character(512) :: message
        character(:), allocatable :: data_error

        vector_only = .false.
        if (present(residual_only)) vector_only = residual_only
        if (present(retry)) retry = .false.
        call model%validate(error)
        if (len(error) /= 0) return
        if (present(nonlinear) .or. present(postprocess)) then
            if (.not. present(state)) then
                error = 'Nonlinear diffusion requires a trial state'
                return
            end if
            if (size(state) /= size(model%node_ids)) then
                error = 'Nonlinear state must have one value per node'
                return
            end if
            if (.not. all(ieee_is_finite(state))) then
                error = 'Nonlinear state must be finite'
                return
            end if
        end if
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
        spatial = any(model%cell_types == cell_tetrahedron .or. &
            model%cell_types == cell_tetrahedron10 .or. &
            model%cell_types == cell_hexahedron .or. &
            model%cell_types == cell_hexahedron20)
        if (spatial .and. present(tensor)) then
            error = 'XY conductivity tensors are not supported in 3D'
            return
        end if
        if (.not. spatial .and. present(tensor_3d)) then
            error = 'XYZ conductivity tensors require a 3D mesh'
            return
        end if
        if (.not. spatial .and. any(model%coordinates(3,:) /= 0d0)) then
            error = 'Diffusion mesh must lie in the global XY plane'
            return
        end if
        higher_order = (.not. spatial .and. ( &
            any(model%cell_types == cell_triangle6) .or. &
            any(model%cell_types == cell_quadrilateral8) .or. &
            any(model%cell_types == cell_quadrilateral9))) .or. &
            (spatial .and. (any(model%cell_types == cell_tetrahedron10) .or. &
            any(model%cell_types == cell_hexahedron20)))
        has_quadrilateral = .not. spatial .and. ( &
            any(model%cell_types == cell_quadrilateral) .or. &
            any(model%cell_types == cell_quadrilateral8) .or. &
            any(model%cell_types == cell_quadrilateral9))
        degree = 2
        if (higher_order) degree = 4
        if (present(boundary_degree)) degree = boundary_degree
        if (degree < 2 .or. degree > 13) then
            error = 'Boundary quadrature degree must be between 2 and 13'
            return
        end if
        vdegree = 1
        if (.not. constant_input .or. has_quadrilateral .or. &
            any(model%cell_types == cell_hexahedron)) vdegree = 2
        if (higher_order) vdegree = 4
        if (present(volume_degree)) vdegree = volume_degree
        if (vdegree < 1 .or. vdegree > 13 .or. &
            ((.not. constant_input .or. has_quadrilateral) .and. &
            vdegree < 2) .or. &
            (higher_order .and. vdegree < 4)) then
            error = 'Volume quadrature degree must be between 2 and 13'
            if (higher_order) &
                error = 'Higher-order cells need volume degree 4 to 13'
            return
        end if
        nt = size(model%cell_ids)
        nvolume = count(model%cell_types == cell_triangle .or. &
            model%cell_types == cell_triangle6 .or. &
            model%cell_types == cell_quadrilateral .or. &
            model%cell_types == cell_quadrilateral8 .or. &
            model%cell_types == cell_quadrilateral9)
        if (spatial) nvolume = count(model%cell_types == cell_tetrahedron .or. &
            model%cell_types == cell_tetrahedron10 .or. &
            model%cell_types == cell_hexahedron .or. &
            model%cell_types == cell_hexahedron20)
        if (nvolume == 0 .or. size(model%node_ids) == 0) then
            error = 'Diffusion mesh must contain planar cells and nodes'
            return
        end if
        if (present(postprocess)) then
            total_samples = 0_int64
            current_kind = 0
            do cell = 1, nt
                kind = model%cell_types(cell)
                if (kind == cell_point .or. kind == cell_line .or. &
                    kind == cell_line3) cycle
                if (spatial .and. (kind == cell_triangle .or. &
                    kind == cell_triangle6 .or. kind == cell_quadrilateral &
                    .or. kind == cell_quadrilateral8)) cycle
                if (kind /= current_kind) then
                    call create_quadrature(kind,vdegree,volume_rule,error)
                    if (len(error) /= 0) return
                    current_kind = kind
                end if
                total_samples = total_samples+size(volume_rule%weights)
                if (total_samples > huge(sample_count)) then
                    error = 'Diffusion report exceeds supported sample count'
                    return
                end if
            end do
            sample_count = int(total_samples)
            allocate(post%cell_ids(sample_count),post%weights(sample_count), &
                post%positions(3,sample_count),post%fluxes(3,sample_count), &
                post%boundary_ids(nt),post%boundary_fluxes(nt), &
                stat=stat,errmsg=message)
            if (stat /= 0) then
                error = 'Cannot allocate diffusion report: '//trim(message)
                return
            end if
            post%boundary_ids = 0_int64
            post%boundary_fluxes = 0d0
            sample_index = 0
        end if
        if (nvolume > (huge(nvolume)-1)/12 .or. nt > (huge(nt)-1)/2) then
            error = 'Diffusion mesh exceeds lookup capacity'
            return
        end if
        edge_size = 8*nvolume+1
        table_size = 2*nt+1
        allocate(used(size(model%node_ids)), id_table(table_size), &
            edge_a(edge_size), edge_b(edge_size), edge_count(edge_size), &
            edge_owner(edge_size), edge_cell(edge_size), edge_mid(edge_size), &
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
        edge_mid = 0
        if (spatial) then
            face_size = 12*nvolume+1
            allocate(face_keys(4,face_size),face_edges(3,4,face_size), &
                face_count(face_size),face_owner(face_size), &
                face_cell(face_size),stat=stat,errmsg=message)
            if (stat /= 0) then
                error = 'Cannot allocate diffusion face lookup: '//trim(message)
                return
            end if
            face_keys = 0
            face_edges = 0
            face_count = 0
            face_owner = 0
            face_cell = 0
        end if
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
            case (cell_triangle, cell_triangle6, cell_quadrilateral, &
                cell_quadrilateral8, cell_quadrilateral9)
                if (spatial) then
                    if (model%cell_types(cell) /= cell_quadrilateral9) cycle
                    error = 'Unsupported boundary cell in 3D diffusion mesh'
                    return
                end if
                first = model%offsets(cell)
                nn = model%offsets(cell+1)-first
                nodes(:nn) = model%connectivity(first:first+nn-1)
                used(nodes(:nn)) = .true.
                corners = 3
                if (model%cell_types(cell) == cell_quadrilateral .or. &
                    model%cell_types(cell) == cell_quadrilateral8 .or. &
                    model%cell_types(cell) == cell_quadrilateral9) corners = 4
                do i = 1, corners
                    a = min(nodes(i),nodes(mod(i,corners)+1))
                    b = max(nodes(i),nodes(mod(i,corners)+1))
                    mid = 0
                    if (nn >= 2*corners) mid = nodes(corners+i)
                    slot = edge_slot(a,b)
                    if (edge_count(slot) > 0) then
                        if (edge_mid(slot) /= mid) then
                            error = 'Diffusion cells have nonconforming edges'
                            return
                        end if
                    end if
                    edge_a(slot) = a
                    edge_b(slot) = b
                    edge_mid(slot) = mid
                    edge_count(slot) = edge_count(slot)+1
                end do
            case (cell_point, cell_line, cell_line3)
                cycle
            case (cell_tetrahedron, cell_tetrahedron10, &
                cell_hexahedron, cell_hexahedron20)
                first = model%offsets(cell)
                nn = model%offsets(cell+1)-first
                nodes(:nn) = model%connectivity(first:first+nn-1)
                used(nodes(:nn)) = .true.
                cface = 3
                nf = 4
                if (model%cell_types(cell) == cell_hexahedron .or. &
                    model%cell_types(cell) == cell_hexahedron20) then
                    cface = 4
                    nf = 6
                end if
                nface_nodes = cface
                if (model%cell_types(cell) == cell_tetrahedron10 .or. &
                    model%cell_types(cell) == cell_hexahedron20) &
                    nface_nodes = 2*cface
                do i = 1, nf
                    if (cface == 3) then
                        face_nodes(:nface_nodes) = &
                            nodes(tetra_faces(:nface_nodes,i))
                    else
                        face_nodes(:nface_nodes) = &
                            nodes(hex_faces(:nface_nodes,i))
                    end if
                    call face_signature(face_nodes(:nface_nodes),cface, &
                        face_key,face_edge)
                    slot = face_slot(face_key)
                    if (face_count(slot) > 0) then
                        if (any(face_edges(:,:,slot) /= face_edge)) then
                            error = 'Diffusion cells have nonconforming faces'
                            return
                        end if
                    end if
                    face_keys(:,slot) = face_key
                    face_edges(:,:,slot) = face_edge
                    face_count(slot) = face_count(slot)+1
                end do
            case default
                error = 'Unsupported cell in planar diffusion mesh'
                return
            end select
        end do
        if (.not. all(used)) then
            error = 'Every diffusion node must belong to a volume cell'
            return
        end if
        call map%initialize(model, 1, error)
        if (len(error) /= 0) return
        if (vector_only) then
            allocate(assembled_rhs(map%size()))
            assembled_rhs = 0d0
        else
            if (present(pattern)) then
                call map%update_pattern(model,merge(3,2,spatial),pattern,error)
                if (len(error) /= 0) return
                call assembler%initialize_with_pattern(pattern,error)
            else
                call assembler%initialize(map%size(), error)
            end if
            if (len(error) /= 0) return
        end if
        current_kind = 0
        do cell = 1, nt
            kind = model%cell_types(cell)
            if (kind == cell_point .or. kind == cell_line .or. &
                kind == cell_line3) cycle
            if (spatial .and. (kind == cell_triangle .or. &
                kind == cell_triangle6 .or. kind == cell_quadrilateral .or. &
                kind == cell_quadrilateral8)) cycle
            if (kind /= current_kind) then
                call create_element(kind, element, error)
                if (len(error) /= 0) return
                call create_quadrature(kind, vdegree, volume_rule, error)
                if (len(error) /= 0) return
                if (allocated(volume_values)) &
                    deallocate(volume_values,volume_derivatives)
                allocate(volume_values(element%node_count(), &
                    size(volume_rule%weights)), &
                    volume_derivatives(element%node_count(), &
                    element%dimension(),size(volume_rule%weights)))
                do p = 1, size(volume_rule%weights)
                    call element%evaluate(volume_rule%points(:,p), values, &
                        error, ref_grad)
                    if (len(error) /= 0) return
                    volume_values(:,p) = values
                    volume_derivatives(:,:,p) = ref_grad
                end do
                current_kind = kind
            end if
            call map%cell_dofs(cell, dofs, error)
            if (len(error) /= 0) return
            nn = size(dofs)
            points(:,:nn) = model%coordinates(:,dofs)
            if (allocated(local_matrix)) deallocate(local_matrix,local_rhs)
            allocate(local_matrix(nn,nn),local_rhs(nn))
            local_matrix = 0d0
            local_rhs = 0d0
            do p = 1, size(volume_rule%weights)
                if (spatial) then
                    call map_gradients_3d(points(:,:nn), &
                        volume_derivatives(:,:,p),physical_grad,det,error)
                else
                    call map_gradients_2d(points(:2,:nn), &
                        volume_derivatives(:,:,p),physical_grad,det,error)
                end if
                if (len(error) /= 0) then
                    error = 'Invalid diffusion cell mapping: ' // error
                    return
                end if
                weight = det*volume_rule%weights(p)
                if (.not. ieee_is_finite(weight) .or. weight <= 0d0) then
                    error = 'Diffusion integration weight is not representable'
                    return
                end if
                if (present(capacity)) then
                    position = matmul(points(:,:nn), &
                        volume_values(:,p))
                    if (.not. all(ieee_is_finite(position))) then
                        error = 'Volume quadrature position is not finite'
                        return
                    end if
                    call evaluate_volume_data(capacity, 'Capacity', &
                        capacity_value)
                    if (len(error) /= 0) return
                    if (capacity_value <= 0d0) then
                        error = 'Capacity must be positive on cell ' // &
                            trim(cell_text())
                        return
                    end if
                    do j = 1, nn
                        do i = 1, nn
                            local_matrix(i,j) = local_matrix(i,j) + &
                                ((weight*volume_values(i,p))* &
                                volume_values(j,p))*capacity_value
                        end do
                    end do
                    cycle
                end if
                ! Scale before dot products to avoid squaring huge gradients.
                if (.not. vector_only) &
                    scaled_gradients = sqrt(weight)*physical_grad
                if (.not. constant_input) then
                    position = matmul(points(:,:nn), &
                        volume_values(:,p))
                    if (.not. all(ieee_is_finite(position))) then
                        error = 'Volume quadrature position is not finite'
                        return
                    end if
                    if (vector_only .and. .not. present(nonlinear) .and. &
                        .not. present(postprocess)) then
                        continue
                    else if (present(tensor)) then
                        call evaluate_tensor()
                        if (len(error) /= 0) return
                    else if (present(tensor_3d)) then
                        call evaluate_tensor_3d()
                        if (len(error) /= 0) return
                    else if (present(nonlinear)) then
                        trial_value = dot_product(state(dofs), &
                            volume_values(:,p))
                        if (.not. ieee_is_finite(trial_value)) then
                            error = 'Nonlinear state interpolation is nonfinite'
                            return
                        end if
                        call nonlinear%evaluate(position,time,cell, &
                            model%cell_ids(cell),trial_value, &
                            conductivity_value,derivative,data_error)
                        if (.not. allocated(data_error)) then
                            error = 'Nonlinear conductivity did not return ' &
                                // 'an error status on cell '//trim(cell_text())
                            return
                        else if (len(data_error) /= 0) then
                            error = 'Nonlinear conductivity failed on cell ' &
                                // trim(cell_text())//': '//data_error
                            return
                        end if
                        if (.not. ieee_is_finite(conductivity_value) .or. &
                            conductivity_value <= 0d0 .or. &
                            .not. ieee_is_finite(derivative)) then
                            if (present(retry)) then
                                if (ieee_is_finite(conductivity_value) .and. &
                                    ieee_is_finite(derivative)) &
                                    retry = conductivity_value <= 0d0
                            end if
                            error = 'Invalid nonlinear conductivity on cell ' &
                                // trim(cell_text())
                            return
                        end if
                        trial_gradient = 0d0
                        trial_gradient(:size(physical_grad,2)) = &
                            matmul(transpose(physical_grad),state(dofs))
                        if (.not. all(ieee_is_finite(trial_gradient))) then
                            error = 'Nonlinear state gradient is nonfinite'
                            return
                        end if
                    else
                        call evaluate_volume_data(conductivity, &
                            'Conductivity', conductivity_value)
                        if (len(error) /= 0) return
                        if (conductivity_value <= 0d0) then
                            error = 'Conductivity must be positive at ' // &
                                'every volume point on cell ' // &
                                trim(cell_text())
                            return
                        end if
                    end if
                    call evaluate_volume_data(source, 'Source', source_value)
                    if (len(error) /= 0) return
                end if
                if (present(postprocess)) then
                    trial_gradient = 0d0
                    trial_gradient(:size(physical_grad,2)) = &
                        matmul(transpose(physical_grad),state(dofs))
                    sample_index = sample_index+1
                    post%cell_ids(sample_index) = model%cell_ids(cell)
                    post%positions(:,sample_index) = position
                    post%weights(sample_index) = weight
                    post%fluxes(:,sample_index) = 0d0
                    if (present(tensor)) then
                        post%fluxes(:2,sample_index) = &
                            -matmul(tensor_value,trial_gradient(:2))
                    else if (present(tensor_3d)) then
                        post%fluxes(:,sample_index) = &
                            -matmul(tensor_xyz,trial_gradient)
                    else
                        post%fluxes(:,sample_index) = &
                            -conductivity_value*trial_gradient
                    end if
                    post%source = post%source+weight*source_value
                    if (.not. all(ieee_is_finite( &
                        post%fluxes(:,sample_index))) .or. &
                        .not. ieee_is_finite(post%source)) then
                        error = 'Diffusion report volume data is nonfinite'
                        return
                    end if
                end if
                local_rhs = local_rhs + source_value* &
                    (weight*volume_values(:,p))
                if (.not. vector_only) then
                    do j = 1, nn
                        do i = 1, nn
                            if (present(tensor)) then
                                local_matrix(i,j) = local_matrix(i,j) + &
                                    dot_product(scaled_gradients(i,:), &
                                    matmul(tensor_value,scaled_gradients(j,:)))
                            else if (present(tensor_3d)) then
                                local_matrix(i,j) = local_matrix(i,j) + &
                                    dot_product(scaled_gradients(i,:), &
                                    matmul(tensor_xyz,scaled_gradients(j,:)))
                            else
                                local_matrix(i,j) = local_matrix(i,j) + &
                                    conductivity_value*dot_product( &
                                    scaled_gradients(i,:),scaled_gradients(j,:))
                                if (present(nonlinear)) then
                                    gradient_product = dot_product( &
                                        physical_grad(i,:), &
                                        trial_gradient(:size(physical_grad,2)))
                                    local_matrix(i,j) = local_matrix(i,j) + &
                                        weight*derivative*gradient_product* &
                                        volume_values(j,p)
                                end if
                            end if
                        end do
                    end do
                end if
                if (present(nonlinear)) then
                    do i = 1, nn
                        local_rhs(i) = local_rhs(i) - &
                            weight*conductivity_value*dot_product( &
                            physical_grad(i,:), &
                            trial_gradient(:size(physical_grad,2)))
                    end do
                end if
            end do
            if (.not. all(ieee_is_finite(local_matrix)) .or. &
                .not. all(ieee_is_finite(local_rhs))) then
                error = 'Volume quadrature produced nonfinite contributions'
                return
            end if
            if (vector_only) then
                do i = 1, nn
                    assembled_rhs(dofs(i)) = assembled_rhs(dofs(i)) + &
                        local_rhs(i)
                end do
            else
                call assembler%add(dofs, error, local_matrix, local_rhs)
                if (len(error) /= 0) return
            end if
        end do
        current_kind = 0
        owner = 0
        if (present(neumann)) then
            do k = 1, size(neumann)
                owner = owner+1
                if (spatial) then
                    call add_natural_face(neumann(k), owner)
                else
                    call add_natural(neumann(k), owner)
                end if
                if (len(error) /= 0) return
            end do
        end if
        if (present(robin)) then
            do k = 1, size(robin)
                owner = owner+1
                if (spatial) then
                    call add_natural_face(robin(k), owner)
                else
                    call add_natural(robin(k), owner)
                end if
                if (len(error) /= 0) return
            end do
        end if
        if (vector_only) then
            if (.not. all(ieee_is_finite(assembled_rhs))) then
                error = 'Residual accumulation is nonfinite'
                return
            end if
            call move_alloc(assembled_rhs,rhs)
        else
            call assembler%finalize(matrix, rhs, error)
        end if
        if (len(error) == 0 .and. present(nonlinear)) rhs = -rhs
        if (len(error) == 0 .and. present(postprocess)) postprocess = post
    contains
! ------------------------------------------------------------------------------
        function cell_text() result(text)
            !! Format the current cell ID for a diagnostic. Formatting is slow,
            !! so call this only on failure.
            character(20) :: text
                !! External ID of the current cell, padded with blanks.

            write(text, '(i0)') model%cell_ids(cell)
        end function
! ------------------------------------------------------------------------------
        subroutine evaluate_tensor()
            !! Evaluate and validate an XY tensor at the current point.
            call tensor%evaluate(position, time, cell, model%cell_ids(cell), &
                tensor_value, data_error)
            if (.not. allocated(data_error)) then
                error = 'Tensor evaluation did not return an error status'
                return
            else if (len(data_error) /= 0) then
                error = 'Tensor evaluation failed on cell ' // &
                    trim(cell_text()) // ': ' // data_error
                return
            end if
            if (.not. all(ieee_is_finite(tensor_value))) then
                error = 'Conductivity tensor must be finite on cell ' // &
                    trim(cell_text())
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
        subroutine evaluate_tensor_3d()
            !! Evaluate and validate an XYZ tensor at the current point.
            real(real64) :: s(3,3), a, b, d2, d3, cross
            integer :: m, n

            call tensor_3d%evaluate(position,time,cell,model%cell_ids(cell), &
                tensor_xyz,data_error)
            if (.not. allocated(data_error)) then
                error = 'Tensor evaluation did not return an error status'
                return
            else if (len(data_error) /= 0) then
                error = 'Tensor evaluation failed on cell ' // &
                    trim(cell_text()) // ': ' // data_error
                return
            end if
            if (.not. all(ieee_is_finite(tensor_xyz))) then
                error = 'Conductivity tensor must be finite on cell ' // &
                    trim(cell_text())
                return
            end if
            tensor_scale = maxval(abs(tensor_xyz))
            if (tensor_scale <= 0d0) then
                error = 'Conductivity tensor must be positive definite'
                return
            end if
            s = tensor_xyz/tensor_scale
            if (maxval(abs(s-transpose(s))) > 64d0*epsilon(1d0)) then
                error = 'Conductivity tensor must be symmetric'
                return
            end if
            s = 0.5d0*s+0.5d0*transpose(s)
            if (any([s(1,1),s(2,2),s(3,3)] <= 0d0)) then
                error = 'Conductivity tensor must be positive definite'
                return
            end if
            if (abs(s(1,2)) >= sqrt(s(1,1))*sqrt(s(2,2)) .or. &
                abs(s(1,3)) >= sqrt(s(1,1))*sqrt(s(3,3))) then
                error = 'Conductivity tensor must be positive definite'
                return
            end if
            a = s(1,2)/sqrt(s(1,1))
            b = s(1,3)/sqrt(s(1,1))
            d2 = s(2,2)-a*a
            d3 = s(3,3)-b*b
            if (d2 <= 0d0 .or. d3 <= 0d0) then
                error = 'Conductivity tensor must be positive definite'
                return
            end if
            cross = s(2,3)-a*b
            if (abs(cross) >= sqrt(d2)*sqrt(d3)) then
                error = 'Conductivity tensor must be positive definite'
                return
            end if
            do n = 2, 3
                do m = 1, n-1
                    tensor_xyz(m,n) = 0.5d0*tensor_xyz(m,n) + &
                        0.5d0*tensor_xyz(n,m)
                    tensor_xyz(n,m) = tensor_xyz(m,n)
                end do
            end do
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
            if (.not. allocated(data_error)) then
                error = label // ' evaluation did not return an error ' // &
                    'status on cell ' // trim(cell_text())
            else if (len(data_error) /= 0) then
                error = label // ' evaluation failed on cell ' // &
                    trim(cell_text()) // ': ' // data_error
            else if (.not. ieee_is_finite(value)) then
                error = label // ' must be finite on cell ' // trim(cell_text())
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
        subroutine face_signature(face, count, key, edges)
            !! Canonicalize corners and edge-to-midpoint relationships.
            integer, intent(in), dimension(:) :: face
                !! Face nodes, corners followed by optional edge midpoints.
            integer, intent(in) :: count
                !! Number of corners, three or four.
            integer, intent(out) :: key(4)
                !! Sorted corners, padded with zero for triangular faces.
            integer, intent(out) :: edges(3,4)
                !! Sorted endpoint pairs and their midpoint indices, if present.
            integer :: tmp, m, n, next, swap(3)
            key = 0
            edges = 0
            key(:count) = face(:count)
            do m = 1, count
                next = mod(m,count)+1
                edges(1,m) = min(face(m),face(next))
                edges(2,m) = max(face(m),face(next))
                if (size(face) == 2*count) edges(3,m) = face(count+m)
            end do
            do m = 1, count-1
                do n = m+1, count
                    if (key(m) > key(n)) then
                        tmp = key(m)
                        key(m) = key(n)
                        key(n) = tmp
                    end if
                    if (edges(1,m) > edges(1,n) .or. &
                        (edges(1,m) == edges(1,n) .and. &
                        edges(2,m) > edges(2,n))) then
                        swap = edges(:,m)
                        edges(:,m) = edges(:,n)
                        edges(:,n) = swap
                    end if
                end do
            end do
        end subroutine
! ------------------------------------------------------------------------------
        integer function face_slot(face) result(index)
            !! Find the hash slot of a face's sorted corner indices.
            integer, intent(in) :: face(4)
                !! Ascending corner indices, zero-padded for triangles.
            integer(int64) :: hash
            integer :: m
            hash = modulo(int(face(1),int64)*2147483647_int64+face(2), &
                int(face_size,int64))
            do m = 3, 4
                hash = modulo(hash*2147483647_int64+face(m), &
                    int(face_size,int64))
            end do
            index = int(hash)+1
            do while (face_keys(1,index) /= 0)
                if (all(face_keys(:,index) == face)) exit
                index = mod(index,face_size)+1
            end do
        end function
! ------------------------------------------------------------------------------
        subroutine boundary_data(condition, location, flux, coefficient)
            !! Evaluate finite Neumann or Robin coefficients at one point.
            class(boundary_condition), intent(in) :: condition
                !! Natural condition to evaluate.
            real(real64), intent(in) :: location(3)
                !! Physical boundary position.
            real(real64), intent(out) :: flux
                !! Right-hand-side flux contribution.
            real(real64), intent(out) :: coefficient
                !! Matrix coefficient contribution.
            real(real64) :: av, bv, gv
            coefficient = 0d0
            flux = 0d0
            select type (condition)
            type is (neumann_condition)
                flux = condition%flux%evaluate(location,time)
            type is (robin_condition)
                av = condition%a%evaluate(location,time)
                bv = condition%b%evaluate(location,time)
                gv = condition%g%evaluate(location,time)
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
                .not. ieee_is_finite(coefficient)) &
                error = 'Natural boundary data must be finite'
        end subroutine
! ------------------------------------------------------------------------------
        subroutine add_natural(condition, condition_number)
            !! Validate one description and add its exterior edge integrals.
            class(boundary_condition), intent(in) :: condition
                !! Neumann or Robin condition for this scalar field.
            integer, intent(in) :: condition_number
                !! Unique description number for overlap detection.
            real(real64) :: position(3), tangent(2)
            real(real64) :: weight, flux, coefficient
            real(real64), allocatable :: edge_matrix(:,:), edge_rhs(:)
            real(real64), allocatable :: shape(:), derivatives(:,:)
            integer :: target, index, edge, q, m, n, edge_nodes(3), nedge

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
                kind = model%cell_types(edge)
                if (kind /= cell_line .and. kind /= cell_line3) then
                    error = 'Natural boundary target must be a line cell'
                    return
                end if
                nedge = 2
                if (kind == cell_line3) nedge = 3
                if (nedge == 3 .and. degree < 4) then
                    error = 'Quadratic boundaries need degree 4 to 13'
                    return
                end if
                edge_nodes(:nedge) = model%connectivity( &
                    model%offsets(edge):model%offsets(edge)+nedge-1)
                index = edge_slot(minval(edge_nodes(:2)), &
                    maxval(edge_nodes(:2)))
                if (edge_count(index) /= 1) then
                    error = 'Natural boundary target is not an exterior edge'
                    return
                end if
                mid = 0
                if (nedge == 3) mid = edge_nodes(3)
                if (edge_mid(index) /= mid) then
                    error = 'Natural boundary does not match the cell edge'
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
                if (present(postprocess)) then
                    post%boundary_count = post%boundary_count+1
                    post%boundary_ids(post%boundary_count) = &
                        model%cell_ids(edge)
                end if
                if (kind /= current_kind) then
                    call create_element(kind, line, error)
                    if (len(error) /= 0) return
                    call create_quadrature(kind, degree, line_rule, error)
                    if (len(error) /= 0) return
                    current_kind = kind
                end if
                if (allocated(edge_rhs)) deallocate(edge_rhs,edge_matrix)
                allocate(edge_rhs(nedge),edge_matrix(nedge,nedge))
                edge_matrix = 0d0
                edge_rhs = 0d0
                do q = 1, size(line_rule%weights)
                    call line%evaluate(line_rule%points(:,q), shape, error, &
                        derivatives)
                    if (len(error) /= 0) return
                    position = matmul(model%coordinates(:,edge_nodes(:nedge)), &
                        shape)
                    tangent = 0d0
                    do m = 2, nedge
                        tangent = tangent + &
                            (model%coordinates(1:2,edge_nodes(m))- &
                            model%coordinates(1:2,edge_nodes(1)))* &
                            derivatives(m,1)
                    end do
                    weight = norm2(tangent)*line_rule%weights(q)
                    if (.not. all(ieee_is_finite(position)) .or. &
                        .not. ieee_is_finite(weight) .or. weight <= 0d0) then
                        error = 'Natural boundary mapping is not representable'
                        return
                    end if
                    call boundary_data(condition,position,flux,coefficient)
                    if (len(error) /= 0) return
                    if (present(postprocess)) then
                        post%boundary_fluxes(post%boundary_count) = &
                            post%boundary_fluxes(post%boundary_count) - &
                            weight*(flux-coefficient* &
                            dot_product(shape,state(edge_nodes(:nedge))))
                        if (.not. ieee_is_finite( &
                            post%boundary_fluxes(post%boundary_count))) then
                            error = 'Boundary flux integral is nonfinite'
                            return
                        end if
                    end if
                    do m = 1, nedge
                        edge_rhs(m) = edge_rhs(m) + &
                            (weight*shape(m))*flux
                        do n = 1, nedge
                            edge_matrix(m,n) = edge_matrix(m,n) + &
                                ((weight*shape(m))*shape(n))*coefficient
                        end do
                    end do
                end do
                call map%cell_dofs(edge, dofs, error)
                if (len(error) /= 0) return
                if (present(nonlinear)) &
                    edge_rhs = edge_rhs-matmul(edge_matrix,state(dofs))
                if (vector_only) then
                    do m = 1, nedge
                        assembled_rhs(dofs(m)) = assembled_rhs(dofs(m)) + &
                            edge_rhs(m)
                    end do
                else
                    call assembler%add(dofs, error, edge_matrix, edge_rhs)
                    if (len(error) /= 0) return
                end if
            end do
        end subroutine
! ------------------------------------------------------------------------------
        subroutine add_natural_face(condition, condition_number)
            !! Validate one description and integrate its exterior faces.
            class(boundary_condition), intent(in) :: condition
                !! Neumann or Robin condition for this scalar field.
            integer, intent(in) :: condition_number
                !! Unique description number for overlap detection.
            real(real64) :: position(3)
            real(real64) :: tangents(3,2), cross(3), scale, surface, weight
            real(real64) :: flux, coefficient
            real(real64), allocatable :: shape(:)
            real(real64), allocatable :: derivatives(:,:), face_matrix(:,:)
            real(real64), allocatable :: face_rhs(:)
            integer :: target, index, face, q, m, n, face_nodes(8), sorted(4)
            integer :: boundary_edges(3,4), nface, count, face_kind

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
                    face = abs(id_table(index))
                    if (model%cell_ids(face) == &
                        condition%target_ids(target)) exit
                    index = mod(index,table_size)+1
                end do
                if (id_table(index) <= 0) then
                    error = 'Natural boundary cell ID is missing or ambiguous'
                    return
                end if
                face = id_table(index)
                face_kind = model%cell_types(face)
                select case (face_kind)
                case (cell_triangle,cell_triangle6)
                    count = 3
                case (cell_quadrilateral,cell_quadrilateral8)
                    count = 4
                case default
                    error = 'Natural 3D boundary target must be a face cell'
                    return
                end select
                nface = model%offsets(face+1)-model%offsets(face)
                if (nface == 2*count .and. degree < 4) then
                    error = 'Quadratic boundaries need degree 4 to 13'
                    return
                end if
                face_nodes(:nface) = model%connectivity( &
                    model%offsets(face):model%offsets(face+1)-1)
                call face_signature(face_nodes(:nface),count, &
                    sorted,boundary_edges)
                index = face_slot(sorted)
                if (face_count(index) /= 1) then
                    error = 'Natural boundary target is not an exterior face'
                    return
                end if
                if (any(face_edges(:,:,index) /= boundary_edges)) then
                    error = 'Natural boundary does not match the cell face'
                    return
                end if
                if (face_owner(index) /= 0) then
                    if (face_owner(index) == condition_number .and. &
                        face_cell(index) == face) cycle
                    error = 'Natural boundary descriptions overlap on a face'
                    return
                end if
                face_owner(index) = condition_number
                face_cell(index) = face
                if (present(postprocess)) then
                    post%boundary_count = post%boundary_count+1
                    post%boundary_ids(post%boundary_count) = &
                        model%cell_ids(face)
                end if
                if (current_kind /= face_kind) then
                    call create_element(face_kind, line, error)
                    if (len(error) /= 0) return
                    call create_quadrature(face_kind, degree, line_rule, &
                        error)
                    if (len(error) /= 0) return
                    current_kind = face_kind
                end if
                if (allocated(face_rhs)) deallocate(face_rhs,face_matrix)
                allocate(face_rhs(nface),face_matrix(nface,nface))
                face_matrix = 0d0
                face_rhs = 0d0
                do q = 1, size(line_rule%weights)
                    call line%evaluate(line_rule%points(:,q), shape, error, &
                        derivatives)
                    if (len(error) /= 0) return
                    position = matmul( &
                        model%coordinates(:,face_nodes(:nface)),shape)
                    tangents = 0d0
                    do m = 2, nface
                        do n = 1, 2
                            tangents(:,n) = tangents(:,n) + &
                                (model%coordinates(:,face_nodes(m))- &
                                model%coordinates(:,face_nodes(1)))* &
                                derivatives(m,n)
                        end do
                    end do
                    if (.not. all(ieee_is_finite(tangents))) then
                        error = 'Natural boundary face mapping is not finite'
                        return
                    end if
                    scale = maxval(abs(tangents))
                    if (scale <= 0d0) then
                        error = 'Natural boundary face is degenerate'
                        return
                    end if
                    tangents = tangents/scale
                    cross = [tangents(2,1)*tangents(3,2)- &
                        tangents(3,1)*tangents(2,2), &
                        tangents(3,1)*tangents(1,2)- &
                        tangents(1,1)*tangents(3,2), &
                        tangents(1,1)*tangents(2,2)- &
                        tangents(2,1)*tangents(1,2)]
                    surface = (norm2(cross)*scale)*scale
                    weight = surface*line_rule%weights(q)
                    if (.not. all(ieee_is_finite(position)) .or. &
                        .not. ieee_is_finite(weight) .or. weight <= 0d0) then
                        error = 'Natural boundary mapping is not representable'
                        return
                    end if
                    call boundary_data(condition,position,flux,coefficient)
                    if (len(error) /= 0) return
                    if (present(postprocess)) then
                        post%boundary_fluxes(post%boundary_count) = &
                            post%boundary_fluxes(post%boundary_count) - &
                            weight*(flux-coefficient* &
                            dot_product(shape,state(face_nodes(:nface))))
                        if (.not. ieee_is_finite( &
                            post%boundary_fluxes(post%boundary_count))) then
                            error = 'Boundary flux integral is nonfinite'
                            return
                        end if
                    end if
                    do m = 1, nface
                        face_rhs(m) = face_rhs(m)+(weight*shape(m))*flux
                        do n = 1, nface
                            face_matrix(m,n) = face_matrix(m,n) + &
                                ((weight*shape(m))*shape(n))*coefficient
                        end do
                    end do
                end do
                call map%cell_dofs(face, dofs, error)
                if (len(error) /= 0) return
                if (present(nonlinear)) &
                    face_rhs = face_rhs-matmul(face_matrix,state(dofs))
                if (vector_only) then
                    do m = 1, nface
                        assembled_rhs(dofs(m)) = assembled_rhs(dofs(m)) + &
                            face_rhs(m)
                    end do
                else
                    call assembler%add(dofs, error, face_matrix, face_rhs)
                    if (len(error) /= 0) return
                end if
            end do
        end subroutine
    end subroutine
end module
