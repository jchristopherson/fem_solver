! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module diffusion_test_values
    !! Test boundary data for spatial, temporal and quadratic fields.
    use iso_fortran_env, only : real64, int64
    use fem_kernel, only : boundary_value
    use fem_physics, only : scalar_diffusion_data, tensor_diffusion_data
    implicit none
    type, extends(boundary_value) :: test_value
        !! Affine data or the manufactured field x*(1-x).
        real(real64) :: c(4) = 0d0
            !! Constant, x, y and time coefficients, respectively.
        logical :: quadratic = .false.
            !! Select the manufactured field instead of the affine data.
    contains
        procedure :: evaluate => evaluate_test_value
    end type
    type, extends(scalar_diffusion_data) :: volume_value
        !! Affine data in space, time, cell position and external cell ID.
        real(real64) :: c(6) = 0d0
            !! Constant, x, y, time, cell-index and cell-ID coefficients.
        logical :: cubic = .false.
            !! Select x**3 instead of the affine data.
        integer :: fail_cell = 0
            !! Cell index where evaluation must fail, or zero.
        logical :: omit_status = .false.
            !! Simulate a callback that fails to return its status.
    contains
        procedure :: evaluate => evaluate_volume_value
    end type
    type, extends(tensor_diffusion_data) :: varying_tensor
        !! Test tensor depending on spatial position and time.
        logical :: fail = .false.
            !! Report an error rather than evaluating.
    contains
        procedure :: evaluate => evaluate_varying_tensor
    end type
contains
    function evaluate_test_value(this, position, time) result(value)
        !! Evaluate the selected test data at a physical position and time.
        class(test_value), intent(in) :: this
            !! Test data coefficients.
        real(real64), intent(in) :: position(3)
            !! Physical position.
        real(real64), intent(in) :: time
            !! Evaluation time.
        real(real64) :: value
            !! Test boundary value.
        value = this%c(1)+this%c(2)*position(1)+ &
            this%c(3)*position(2)+this%c(4)*time
        if (this%quadratic) value = position(1)*(1d0-position(1))
    end function
! ------------------------------------------------------------------------------
    subroutine evaluate_volume_value(this, position, time, cell_index, &
        cell_id, value, error)
        !! Evaluate test volume data or report the requested failure.
        class(volume_value), intent(in) :: this
            !! Test coefficients and failure control.
        real(real64), intent(in) :: position(3)
            !! Physical quadrature point.
        real(real64), intent(in) :: time
            !! Evaluation time.
        integer, intent(in) :: cell_index
            !! One-based mesh cell index.
        integer(int64), intent(in) :: cell_id
            !! External mesh cell ID.
        real(real64), intent(out) :: value
            !! Evaluated value, or zero on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a test diagnostic.
        value = 0d0
        if (this%omit_status) return
        error = ''
        if (cell_index == this%fail_cell) then
            error = 'Requested test failure'
            return
        end if
        value = this%c(1)+this%c(2)*position(1)+this%c(3)*position(2)+ &
            this%c(4)*time+this%c(5)*cell_index+this%c(6)*real(cell_id,real64)
        if (this%cubic) value = position(1)**3
    end subroutine
! ------------------------------------------------------------------------------
    subroutine evaluate_varying_tensor(this, position, time, cell_index, &
        cell_id, value, error)
        !! Evaluate a symmetric tensor or report a test error.
        class(varying_tensor), intent(in) :: this
            !! Test tensor controls.
        real(real64), intent(in) :: position(3)
            !! Physical quadrature point.
        real(real64), intent(in) :: time
            !! Evaluation time.
        integer, intent(in) :: cell_index
            !! Mesh cell index; unused.
        integer(int64), intent(in) :: cell_id
            !! External cell ID; unused.
        real(real64), intent(out) :: value(2,2)
            !! Evaluated tensor, or zero on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        value = 0d0
        error = ''
        if (this%fail) then
            error = 'Requested tensor failure'
            return
        end if
        value = reshape([2d0+position(1)+time,1d0, &
            1d0,3d0+position(2)],[2,2])
    end subroutine
end module

program fem_diffusion_tests
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use linalg_sparse, only : csr_matrix, csr_to_dense
    use fem_kernel, only : mesh, cell_line, cell_triangle, cell_tetrahedron, &
        nodal_dof_map, dirichlet_condition, neumann_condition, &
        robin_condition, &
        constant_boundary_value, collect_dirichlet_dofs, apply_dirichlet_dofs, &
        csr_gmres_solver, iterative_solver_info, reference_element, &
        create_element, quadrature_rule, create_quadrature
    use fem_physics, only : assemble_diffusion, &
        assemble_diffusion_with_fields, &
        constant_diffusion_data, cell_diffusion_data, &
        assemble_diffusion_with_tensor, constant_tensor_diffusion_data, &
        cell_tensor_diffusion_data, solve_diffusion_neumann
    use diffusion_test_values, only : test_value, volume_value, varying_tensor
    implicit none
    real(real64) :: coarse, fine

    call test_element_and_errors()
    call test_mixed_patch()
    call test_volume_data()
    call test_tensor_data()
    call test_neumann_gauges()
    coarse = manufactured_error(4)
    fine = manufactured_error(8)
    call require(coarse > 0d0 .and. fine > 0d0 .and. coarse/fine > 3.8d0, &
        'quadratic manufactured solution converges at second order')
    coarse = manufactured_error(4,.true.)
    fine = manufactured_error(8,.true.)
    call require(coarse > 0d0 .and. fine > 0d0 .and. coarse/fine > 3.5d0, &
        'variable-conductivity manufactured solution converges')
contains
! ------------------------------------------------------------------------------
    subroutine square_mesh(n, model)
        !! Build a unit square with linear triangles and boundary line cells.
        integer, intent(in) :: n
            !! Number of subdivisions per side.
        type(mesh), intent(out) :: model
            !! Mesh with distinct node, triangle and boundary-cell IDs.
        integer :: i, j, c, nn, nt, edge, p
        real(real64) :: h
        nn = (n+1)**2
        nt = 2*n*n+4*n
        h = 1d0/real(n,real64)
        allocate(model%coordinates(3,nn), model%node_ids(nn), &
            model%cell_ids(nt), model%cell_types(nt), model%offsets(nt+1), &
            model%connectivity(6*n*n+8*n))
        do j = 0, n
            do i = 0, n
                p = node(i,j,n)
                model%coordinates(:,p) = [i*h,j*h,0d0]
                model%node_ids(p) = int(p,int64)
            end do
        end do
        c = 0
        p = 1
        do j = 0, n-1
            do i = 0, n-1
                c = c+1
                model%offsets(c) = p
                model%cell_types(c) = cell_triangle
                model%cell_ids(c) = int(c,int64)
                model%connectivity(p:p+2) = &
                    [node(i,j,n),node(i+1,j,n),node(i+1,j+1,n)]
                p = p+3
                c = c+1
                model%offsets(c) = p
                model%cell_types(c) = cell_triangle
                model%cell_ids(c) = int(c,int64)
                model%connectivity(p:p+2) = &
                    [node(i,j,n),node(i+1,j+1,n),node(i,j+1,n)]
                p = p+3
            end do
        end do
        do edge = 1, 4
            do i = 0, n-1
                c = c+1
                model%offsets(c) = p
                model%cell_types(c) = cell_line
                model%cell_ids(c) = int(100000+(edge-1)*n+i+1,int64)
                select case (edge)
                case (1)
                    model%connectivity(p:p+1) = [node(i,0,n),node(i+1,0,n)]
                case (2)
                    model%connectivity(p:p+1) = [node(n,i,n),node(n,i+1,n)]
                case (3)
                    model%connectivity(p:p+1) = [node(i,n,n),node(i+1,n,n)]
                case (4)
                    model%connectivity(p:p+1) = [node(0,i,n),node(0,i+1,n)]
                end select
                p = p+2
            end do
        end do
        model%offsets(nt+1) = p
    end subroutine
! ------------------------------------------------------------------------------
    integer function node(i,j,n) result(index)
        !! Return the one-based node index at the given grid coordinates.
        integer, intent(in) :: i
            !! Zero-based horizontal grid coordinate.
        integer, intent(in) :: j
            !! Zero-based vertical grid coordinate.
        integer, intent(in) :: n
            !! Number of subdivisions per side.
        index = j*(n+1)+i+1
    end function
! ------------------------------------------------------------------------------
    subroutine solve_model(model, matrix, rhs, fixed, x)
        !! Apply nodal prescribed values and solve the resulting system.
        type(mesh), intent(in) :: model
            !! Mesh used to resolve boundary node IDs.
        type(csr_matrix), intent(in) :: matrix
            !! Assembled unconstrained matrix.
        real(real64), intent(in), dimension(:) :: rhs
            !! Assembled unconstrained right-hand side.
        type(dirichlet_condition), intent(in), dimension(:) :: fixed
            !! Prescribed nodal values for field u.
        real(real64), allocatable, intent(out), dimension(:) :: x
            !! Converged nodal solution.
        type(nodal_dof_map) :: map
        type(csr_matrix) :: constrained
        type(csr_gmres_solver) :: solver
        type(iterative_solver_info) :: info
        integer, allocatable, dimension(:) :: dofs
        real(real64), allocatable, dimension(:) :: values, b
        character(:), allocatable :: error
        call map%initialize(model,1,error)
        call require(error == '', 'initialize map')
        call collect_dirichlet_dofs(model,map,'u',fixed,0d0,dofs,values,error)
        call require(error == '', 'collect fixed values: '//error)
        call apply_dirichlet_dofs(matrix,rhs,dofs,values,constrained,b,error)
        call require(error == '', 'apply fixed values: '//error)
        solver%relative_tolerance = 1d-12
        solver%absolute_tolerance = 1d-13
        solver%max_matvecs = 2000
        call solver%solve(constrained,b,x,info,error)
        call require(error == '' .and. info%converged, 'solve: '//error)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_element_and_errors()
        !! Check assembly, boundary integration and invalid model handling.
        type(mesh) :: model, other
        type(csr_matrix) :: matrix
        type(neumann_condition) :: natural(2), flux
        type(robin_condition) :: robins(1), relation
        type(test_value) :: varying
        real(real64), allocatable, dimension(:) :: rhs
        real(real64), allocatable, dimension(:,:) :: dense
        real(real64) :: nan
        character(:), allocatable :: error

        call square_mesh(1,model)
        call assemble_diffusion(model,2d0,3d0,'u',0d0,matrix,rhs,error)
        call require(error == '', 'assemble source: '//error)
        dense = csr_to_dense(matrix)
        call require(all(abs(sum(dense,dim=1)) < 1d-12), 'constant nullspace')
        call require(abs(sum(rhs)-3d0) < 1d-12, 'integrated constant source')
        other = model
        other%coordinates = other%coordinates*1d-150
        call assemble_diffusion(other,1d-100,0d0,'u',0d0,matrix,rhs,error)
        call require(error == '', 'assemble very small triangles: '//error)
        dense = csr_to_dense(matrix)
        call require(abs(dense(2,2)/1d-100-1d0) < 1d-12, &
            'preserve stiffness across geometric scales')
        other = model
        other%coordinates = other%coordinates*2d0
        call assemble_diffusion(other,1d0,1d308,'u',0d0,matrix,rhs,error)
        call require(error == '', 'assemble large finite source: '//error)
        call require(abs(rhs(1)/1d308-4d0/3d0) < 1d-12, &
            'avoid premature source overflow')
        flux%field_name = 'u'
        flux%target_ids = [100001_int64,100001_int64]
        flux%flux = constant_boundary_value(2d0)
        natural(1) = flux
        call assemble_diffusion(model,2d0,0d0,'u',0d0,matrix,rhs,error, &
            neumann=natural(:1))
        call require(error == '', 'assemble Neumann: '//error)
        call require(all(abs(rhs-[1d0,1d0,0d0,0d0]) < 1d-12), &
            'Neumann sign and repeated target')
        varying%c = [0d0,1d0,0d0,1d0]
        deallocate(flux%flux, natural(1)%flux)
        flux%flux = varying
        natural(1) = flux
        other = model
        other%connectivity(other%offsets(3):other%offsets(3)+1) = [2,1]
        call assemble_diffusion(other,2d0,0d0,'u',2d0,matrix,rhs,error, &
            neumann=natural(:1))
        call require(error == '', 'assemble varying Neumann: '//error)
        call require(all(abs(rhs-[7d0/6d0,4d0/3d0,0d0,0d0]) < 1d-12), &
            'spatial and time-varying flux with reversed edge')
        deallocate(flux%flux, natural(1)%flux)
        flux%flux = constant_boundary_value(2d0)
        natural(1) = flux
        relation%field_name = 'u'
        relation%target_ids = [100002_int64]
        relation%a = constant_boundary_value(6d0)
        relation%b = constant_boundary_value(2d0)
        relation%g = constant_boundary_value(8d0)
        robins(1) = relation
        call assemble_diffusion(model,2d0,0d0,'u',0d0,matrix,rhs,error, &
            robin=robins)
        call require(error == '', 'assemble Robin: '//error)
        call require(all(abs(rhs-[0d0,2d0,0d0,2d0]) < 1d-12), &
            'Robin RHS')
        dense = csr_to_dense(matrix)
        call require(abs(dense(2,4)+0.5d0) < 1d-12, &
            'Robin consistent edge matrix')
        relation%b = constant_boundary_value(0d0)
        robins(1) = relation
        call assemble_diffusion(model,2d0,0d0,'u',0d0,matrix,rhs,error, &
            robin=robins)
        call require(len(error) > 0 .and. .not. allocated(rhs) .and. &
            .not. allocated(matrix%values), 'reject zero Robin b')
        relation%a = constant_boundary_value(huge(1d0))
        relation%b = constant_boundary_value(0.5d0)
        robins(1) = relation
        call assemble_diffusion(model,2d0,0d0,'u',0d0,matrix,rhs,error, &
            robin=robins)
        call require(len(error) > 0, 'reject overflowing Robin ratio')
        relation%a = constant_boundary_value(6d0)
        relation%b = constant_boundary_value(1d0)
        relation%target_ids = [100001_int64]
        robins(1) = relation
        call assemble_diffusion(model,2d0,0d0,'u',0d0,matrix,rhs,error, &
            neumann=natural(:1),robin=robins)
        call require(len(error) > 0, 'reject overlapping natural conditions')
        natural(2) = flux
        call assemble_diffusion(model,2d0,0d0,'u',0d0,matrix,rhs,error, &
            neumann=natural)
        call require(len(error) > 0, 'reject overlapping Neumann descriptions')
        flux%field_name = 'other'
        natural(1) = flux
        call assemble_diffusion(model,2d0,0d0,'u',0d0,matrix,rhs,error, &
            neumann=natural(:1))
        call require(len(error) > 0, 'reject wrong natural field')
        flux%field_name = 'u'
        flux%component = 2
        natural(1) = flux
        call assemble_diffusion(model,2d0,0d0,'u',0d0,matrix,rhs,error, &
            neumann=natural(:1))
        call require(len(error) > 0, 'reject non-scalar component')
        flux%component = 1
        flux%target_ids = [999_int64]
        natural(1) = flux
        call assemble_diffusion(model,2d0,0d0,'u',0d0,matrix,rhs,error, &
            neumann=natural(:1))
        call require(len(error) > 0, 'reject missing boundary cell')
        flux%target_ids = [1_int64]
        natural(1) = flux
        call assemble_diffusion(model,2d0,0d0,'u',0d0,matrix,rhs,error, &
            neumann=natural(:1))
        call require(len(error) > 0, 'reject non-line boundary target')
        flux%target_ids = [100001_int64]
        natural(1) = flux
        other = model
        other%connectivity(other%offsets(3):other%offsets(3)+1) = [1,4]
        call assemble_diffusion(other,2d0,0d0,'u',0d0,matrix,rhs,error, &
            neumann=natural(:1))
        call require(len(error) > 0, 'reject interior boundary edge')
        other = model
        other%cell_ids(4) = other%cell_ids(3)
        call assemble_diffusion(other,2d0,0d0,'u',0d0,matrix,rhs,error, &
            neumann=natural(:1))
        call require(len(error) > 0, 'reject ambiguous boundary ID')
        other = model
        other%connectivity(other%offsets(4):other%offsets(4)+1) = [2,1]
        flux%target_ids = [100001_int64,100002_int64]
        natural(1) = flux
        call assemble_diffusion(other,2d0,0d0,'u',0d0,matrix,rhs,error, &
            neumann=natural(:1))
        call require(len(error) > 0, 'reject duplicate geometric edge cells')
        other = model
        other%coordinates(3,1) = 1d0
        call assemble_diffusion(other,2d0,0d0,'u',0d0,matrix,rhs,error)
        call require(len(error) > 0, 'reject non-XY mesh')
        other = model
        other%connectivity(2:3) = other%connectivity(3:2:-1)
        call assemble_diffusion(other,2d0,0d0,'u',0d0,matrix,rhs,error)
        call require(len(error) > 0, 'reject inverted triangle')
        other = model
        other%cell_types = [other%cell_types,cell_tetrahedron]
        other%cell_ids = [other%cell_ids,999_int64]
        other%connectivity = [other%connectivity,1,2,3,4]
        other%offsets = [other%offsets,size(other%connectivity)+1]
        call assemble_diffusion(other,2d0,0d0,'u',0d0,matrix,rhs,error)
        call require(len(error) > 0, 'reject unsupported cell')
        other = model
        other%coordinates = reshape([reshape(model%coordinates,[12]), &
            2d0,2d0,0d0],[3,5])
        other%node_ids = [other%node_ids,5_int64]
        call assemble_diffusion(other,2d0,0d0,'u',0d0,matrix,rhs,error)
        call require(len(error) > 0, 'reject unused node')
        nan = ieee_value(0d0,ieee_quiet_nan)
        call assemble_diffusion(model,nan,0d0,'u',0d0,matrix,rhs,error)
        call require(len(error) > 0, 'reject nonfinite conductivity')
        call assemble_diffusion(model,0d0,0d0,'u',0d0,matrix,rhs,error)
        call require(len(error) > 0, 'reject nonpositive conductivity')
        call assemble_diffusion(model,2d0,nan,'u',0d0,matrix,rhs,error)
        call require(len(error) > 0, 'reject nonfinite source')
        call assemble_diffusion(model,2d0,0d0,'u',0d0,matrix,rhs,error, &
            boundary_degree=1)
        call require(len(error) > 0, 'reject insufficient boundary quadrature')
        flux%target_ids = [100001_int64]
        flux%flux = constant_boundary_value(nan)
        natural(1) = flux
        call assemble_diffusion(model,2d0,0d0,'u',0d0,matrix,rhs,error, &
            neumann=natural(:1))
        call require(len(error) > 0, 'reject nonfinite flux')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_volume_data()
        !! Exercise constant, cellwise and position-dependent volume data.
        type(mesh) :: model, interleaved
        type(csr_matrix) :: matrix, constant_matrix
        type(constant_diffusion_data) :: constant_k, constant_f
        type(cell_diffusion_data) :: cell_k, cell_f
        type(volume_value) :: varying_k, varying_f
        type(neumann_condition) :: natural(1), flux
        real(real64), allocatable, dimension(:) :: rhs, constant_rhs
        real(real64), allocatable, dimension(:,:) :: dense
        real(real64) :: energy, nan
        character(:), allocatable :: error

        call square_mesh(1,model)
        flux%field_name = 'u'
        flux%target_ids = [100001_int64]
        flux%flux = constant_boundary_value(2d0)
        natural(1) = flux
        constant_k%value = 2d0
        constant_f%value = 3d0
        call assemble_diffusion(model,2d0,3d0,'u',0d0,constant_matrix, &
            constant_rhs,error,neumann=natural)
        call require(error == '', 'assemble baseline constant data')
        call assemble_diffusion_with_fields(model,constant_k,constant_f, &
            'u',0d0,matrix,rhs,error,neumann=natural)
        call require(error == '', 'assemble constant field objects: '//error)
        call require(all(abs(csr_to_dense(matrix)- &
            csr_to_dense(constant_matrix)) < 1d-12) .and. &
            all(abs(rhs-constant_rhs) < 1d-12), &
            'field and constant entry points agree with boundary loads')
        interleaved = model
        interleaved%coordinates = model%coordinates*1d-150
        constant_k%value = 1d-100
        constant_f%value = 0d0
        call assemble_diffusion_with_fields(interleaved,constant_k,constant_f, &
            'u',0d0,matrix,rhs,error)
        call require(error == '', &
            'assemble small triangles with fields: '//error)
        dense = csr_to_dense(matrix)
        call require(abs(dense(2,2)/1d-100-1d0) < 1d-12, &
            'preserve field stiffness across geometric scales')
        interleaved%coordinates = model%coordinates*2d0
        constant_k%value = 1d0
        constant_f%value = 1d308
        call assemble_diffusion_with_fields(interleaved,constant_k,constant_f, &
            'u',0d0,matrix,rhs,error)
        call require(error == '', 'assemble large field source: '//error)
        call require(abs(rhs(1)/1d308-4d0/3d0) < 1d-12, &
            'avoid premature overflow for a large field source')
        constant_k%value = 2d0
        constant_f%value = 3d0

        cell_k%values = [1d0,3d0]
        cell_f%values = [2d0,6d0]
        call assemble_diffusion_with_fields(model,cell_k,cell_f, &
            'u',0d0,matrix,rhs,error)
        call require(error == '', 'assemble per-cell data: '//error)
        dense = csr_to_dense(matrix)
        call require(all(abs([dense(1,1),dense(2,2),dense(3,3),dense(4,4)]- &
            [2d0,1d0,3d0,2d0]) < 1d-12), 'per-cell conductivity')
        call require(all(abs(rhs-[4d0/3d0,1d0/3d0,1d0,4d0/3d0]) < 1d-12), &
            'per-cell source')
        interleaved = model
        interleaved%cell_ids = model%cell_ids([1,3,2,4,5,6])
        interleaved%cell_types = model%cell_types([1,3,2,4,5,6])
        interleaved%offsets = [1,4,6,9,11,13,15]
        interleaved%connectivity = [model%connectivity(1:3), &
            model%connectivity(7:8),model%connectivity(4:6), &
            model%connectivity(9:14)]
        cell_k%values = [1d0,999d0,3d0]
        cell_f%values = [2d0,999d0,6d0]
        call assemble_diffusion_with_fields(interleaved,cell_k,cell_f, &
            'u',0d0,matrix,rhs,error)
        call require(error == '', 'assemble interleaved cells: '//error)
        dense = csr_to_dense(matrix)
        call require(all(abs([dense(1,1),dense(2,2),dense(3,3),dense(4,4)]- &
            [2d0,1d0,3d0,2d0]) < 1d-12) .and. &
            all(abs(rhs-[4d0/3d0,1d0/3d0,1d0,4d0/3d0]) < 1d-12), &
            'per-cell data uses mesh positions, including ignored cells')

        varying_k%c = [1d0,1d0,0d0,2d0,0d0,0d0]
        varying_f%c = [1d0,1d0,1d0,2d0,0d0,0d0]
        call assemble_diffusion_with_fields(model,varying_k,varying_f, &
            'u',2d0,matrix,rhs,error)
        call require(error == '', 'assemble spatial time data: '//error)
        dense = csr_to_dense(matrix)
        energy = dot_product(model%coordinates(1,:), &
            matmul(dense,model%coordinates(1,:)))
        call require(abs(energy-5.5d0) < 1d-12, &
            'integrate spatial and temporal conductivity')
        call require(abs(sum(rhs)-6d0) < 1d-12, &
            'integrate spatial and temporal source')

        model%cell_ids(1:2) = [42_int64,-7_int64]
        varying_k%c = [2d0,0d0,0d0,0d0,0.1d0,0.01d0]
        varying_f%c = [0d0,0d0,0d0,0d0,0d0,0.01d0]
        call assemble_diffusion_with_fields(model,varying_k,varying_f, &
            'u',0d0,matrix,rhs,error)
        call require(error == '', 'assemble cell-aware data: '//error)
        dense = csr_to_dense(matrix)
        energy = dot_product(model%coordinates(1,:), &
            matmul(dense,model%coordinates(1,:)))
        call require(abs(energy-2.325d0) < 1d-12 .and. &
            abs(sum(rhs)-0.175d0) < 1d-12, 'pass cell index and external ID')

        varying_f%cubic = .true.
        call assemble_diffusion_with_fields(model,constant_k,varying_f, &
            'u',0d0,matrix,rhs,error,volume_degree=4)
        call require(error == '', 'assemble cubic source: '//error)
        call require(abs(sum(rhs)-0.25d0) < 1d-12, &
            'integrate cubic source with requested quadrature')
        call assemble_diffusion_with_fields(model,constant_k,varying_f, &
            'u',0d0,matrix,rhs,error,volume_degree=1)
        call require(len(error) > 0 .and. .not. allocated(rhs), &
            'reject insufficient volume quadrature')

        varying_k%fail_cell = 2
        call assemble_diffusion_with_fields(model,varying_k,constant_f, &
            'u',0d0,matrix,rhs,error)
        call require(index(error,'Requested test failure') > 0 .and. &
            index(error,'-7') > 0 .and. .not. allocated(matrix%values) .and. &
            .not. allocated(rhs), 'propagate evaluator error and cell ID')
        varying_k%fail_cell = 0
        varying_f%fail_cell = 2
        call assemble_diffusion_with_fields(model,constant_k,varying_f, &
            'u',0d0,matrix,rhs,error)
        call require(index(error,'Source evaluation failed on cell -7') > 0, &
            'propagate source evaluator error')
        varying_f%fail_cell = 0
        varying_f%omit_status = .true.
        call assemble_diffusion_with_fields(model,constant_k,varying_f, &
            'u',0d0,matrix,rhs,error)
        call require(index(error,'did not return an error status') > 0, &
            'reject missing evaluator status')
        varying_f%omit_status = .false.
        cell_k%values = [1d0]
        call assemble_diffusion_with_fields(model,cell_k,constant_f, &
            'u',0d0,matrix,rhs,error)
        call require(index(error,'missing') > 0 .and. .not. allocated(rhs), &
            'reject missing cell value')
        deallocate(cell_k%values)
        call assemble_diffusion_with_fields(model,cell_k,constant_f, &
            'u',0d0,matrix,rhs,error)
        call require(index(error,'allocated') > 0, 'reject unallocated cells')
        cell_k%values = [1d0,0d0]
        call assemble_diffusion_with_fields(model,cell_k,constant_f, &
            'u',0d0,matrix,rhs,error)
        call require(len(error) > 0 .and. .not. allocated(rhs), &
            'reject nonpositive evaluated conductivity')
        nan = ieee_value(0d0,ieee_quiet_nan)
        cell_k%values = [1d0,nan]
        call assemble_diffusion_with_fields(model,cell_k,constant_f, &
            'u',0d0,matrix,rhs,error)
        call require(index(error,'finite') > 0, 'reject nonfinite conductivity')
        constant_f%value = nan
        call assemble_diffusion_with_fields(model,constant_k,constant_f, &
            'u',0d0,matrix,rhs,error)
        call require(index(error,'finite') > 0, 'reject nonfinite source')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_tensor_data()
        !! Check anisotropic assembly, field evaluation and invalid tensors.
        type(mesh) :: model
        type(csr_matrix) :: matrix, scalar_matrix
        type(constant_tensor_diffusion_data) :: constant
        type(cell_tensor_diffusion_data) :: per_cell
        type(constant_diffusion_data) :: source
        type(varying_tensor) :: varying
        real(real64), allocatable, dimension(:) :: rhs, scalar_rhs
        real(real64), allocatable, dimension(:,:) :: dense
        real(real64) :: energy, nan
        real(real64) :: field(4)
        character(:), allocatable :: error

        call square_mesh(1,model)
        source%value = 2d0
        constant%value = reshape([3d0,0d0,0d0,3d0],[2,2])
        call assemble_diffusion_with_tensor(model,constant,source, &
            'u',0d0,matrix,rhs,error)
        call require(error == '', 'assemble isotropic tensor: '//error)
        call assemble_diffusion(model,3d0,2d0,'u',0d0,scalar_matrix, &
            scalar_rhs,error)
        call require(error == '', 'assemble scalar comparison: '//error)
        call require(all(abs(csr_to_dense(matrix)- &
            csr_to_dense(scalar_matrix)) < 1d-12) .and. &
            all(abs(rhs-scalar_rhs) < 1d-12), 'isotropic tensor matches scalar')
        constant%value = reshape([2d0,1d0,1d0,3d0],[2,2])
        call assemble_diffusion_with_tensor(model,constant,source, &
            'u',0d0,matrix,rhs,error)
        call require(error == '', 'assemble anisotropic tensor: '//error)
        dense = csr_to_dense(matrix)
        field = model%coordinates(1,:)+model%coordinates(2,:)
        energy = dot_product(field,matmul(dense,field))
        call require(abs(energy-7d0) < 1d-12 .and. &
            all(abs(dense-transpose(dense)) < 1d-12), &
            'anisotropic energy and symmetry')
        call assemble_diffusion_with_tensor(model,varying,source, &
            'u',2d0,matrix,rhs,error)
        call require(error == '', 'assemble varying tensor: '//error)
        dense = csr_to_dense(matrix)
        energy = dot_product(field,matmul(dense,field))
        call require(abs(energy-10d0) < 1d-12, &
            'integrate spatial and temporal tensor')
        allocate(per_cell%values(2,2,2))
        per_cell%values(:,:,1) = reshape([2d0,1d0,1d0,3d0],[2,2])
        per_cell%values(:,:,2) = reshape([4d0,-1d0,-1d0,2d0],[2,2])
        call assemble_diffusion_with_tensor(model,per_cell,source, &
            'u',0d0,matrix,rhs,error)
        call require(error == '', 'assemble per-cell tensor: '//error)
        dense = csr_to_dense(matrix)
        energy = dot_product(field,matmul(dense,field))
        call require(abs(energy-5.5d0) < 1d-12, 'per-cell anisotropic energy')
        constant%value = reshape([2d0,1d0,0d0,3d0],[2,2])
        call assemble_diffusion_with_tensor(model,constant,source, &
            'u',0d0,matrix,rhs,error)
        call require(index(error,'symmetric') > 0 .and. &
            .not. allocated(matrix%values) .and. .not. allocated(rhs), &
            'reject nonsymmetric tensor')
        constant%value = reshape([1d0,1d0,1d0,1d0],[2,2])
        call assemble_diffusion_with_tensor(model,constant,source, &
            'u',0d0,matrix,rhs,error)
        call require(index(error,'positive definite') > 0, &
            'reject singular tensor')
        nan = ieee_value(0d0,ieee_quiet_nan)
        constant%value(1,1) = nan
        call assemble_diffusion_with_tensor(model,constant,source, &
            'u',0d0,matrix,rhs,error)
        call require(index(error,'finite') > 0, 'reject nonfinite tensor')
        varying%fail = .true.
        call assemble_diffusion_with_tensor(model,varying,source, &
            'u',0d0,matrix,rhs,error)
        call require(index(error,'Requested tensor failure') > 0, &
            'propagate tensor evaluator failure')
        deallocate(per_cell%values)
        call assemble_diffusion_with_tensor(model,per_cell,source, &
            'u',0d0,matrix,rhs,error)
        call require(index(error,'allocated') > 0, 'reject missing cell tensors')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_neumann_gauges()
        !! Check component compatibility and default and explicit gauges.
        type(mesh) :: model, disconnected
        type(csr_matrix) :: matrix
        type(csr_gmres_solver) :: solver
        type(iterative_solver_info) :: info
        type(neumann_condition) :: natural(4), flux
        real(real64), allocatable, dimension(:) :: rhs, x
        real(real64), allocatable, dimension(:,:) :: dense
        real(real64) :: expected(4), field(6)
        integer :: i
        character(:), allocatable :: error

        call square_mesh(1,model)
        flux%field_name = 'u'
        do i = 1, 4
            flux%target_ids = [int(100000+i,int64)]
            select case (i)
            case (1)
                flux%flux = constant_boundary_value(-2d0)
            case (2)
                flux%flux = constant_boundary_value(1d0)
            case (3)
                flux%flux = constant_boundary_value(2d0)
            case (4)
                flux%flux = constant_boundary_value(-1d0)
            end select
            natural(i) = flux
        end do
        call assemble_diffusion(model,1d0,0d0,'u',0d0,matrix,rhs,error, &
            neumann=natural)
        call require(error == '', 'assemble pure Neumann: '//error)
        solver%relative_tolerance = 1d-12
        solver%absolute_tolerance = 1d-13
        call solve_diffusion_neumann(model,matrix,rhs,solver,x,info,error)
        call require(error == '', 'solve default Neumann gauge: '//error)
        expected = model%coordinates(1,:)+2d0*model%coordinates(2,:)-1.5d0
        call require(all(abs(x-expected) < 1d-10), &
            'default physical mean-zero gauge')
        call solve_diffusion_neumann(model,matrix,rhs,solver,x,info,error, &
            gauge_node_ids=[1_int64],gauge_values=[7d0])
        call require(error == '', 'solve explicit Neumann gauge: '//error)
        call require(all(abs(x-expected-8.5d0) < 1d-10), &
            'explicit nodal gauge')
        model%coordinates(1,4) = 2d0
        call assemble_diffusion(model,1d0,0d0,'u',0d0,matrix,rhs,error)
        call require(error == '', 'assemble irregular Neumann mesh')
        dense = csr_to_dense(matrix)
        rhs = matmul(dense,model%coordinates(1,:))
        call solve_diffusion_neumann(model,matrix,rhs,solver,x,info,error)
        call require(error == '', 'solve irregular Neumann gauge: '//error)
        call require(all(abs(x-model%coordinates(1,:)+7d0/9d0) < 1d-10), &
            'zero mean is area-weighted, not the nodal average')

        disconnected%coordinates = reshape([ &
            0d0,0d0,0d0, 1d0,0d0,0d0, 0d0,1d0,0d0, &
            2d0,0d0,0d0, 4d0,0d0,0d0, 2d0,1d0,0d0],[3,6])
        disconnected%node_ids = [1_int64,2_int64,3_int64, &
            4_int64,5_int64,6_int64]
        disconnected%cell_ids = [10_int64,20_int64]
        disconnected%cell_types = [cell_triangle,cell_triangle]
        disconnected%offsets = [1,4,7]
        disconnected%connectivity = [1,2,3,4,5,6]
        call assemble_diffusion(disconnected,1d0,0d0,'u',0d0,matrix,rhs,error)
        call require(error == '', 'assemble disconnected components')
        dense = csr_to_dense(matrix)
        field = [0d0,1d0,2d0,10d0,12d0,14d0]
        rhs = matmul(dense,field)
        call solve_diffusion_neumann(disconnected,matrix,rhs,solver,x, &
            info,error)
        call require(error == '', 'solve disconnected Neumann: '//error)
        call require(all(abs(x-[-1d0,0d0,1d0,-2d0,0d0,2d0]) < 1d-10), &
            'mean zero separately on each component')
        call solve_diffusion_neumann(disconnected,matrix,rhs,solver,x, &
            info,error,gauge_node_ids=[6_int64,1_int64], &
            gauge_values=[20d0,-3d0])
        call require(error == '', 'solve independent explicit gauges: '//error)
        call require(all(abs(x-[-3d0,-2d0,-1d0,16d0,18d0,20d0]) < 1d-10), &
            'explicit gauge assigned by component')
        rhs = [1d0,0d0,0d0,-1d0,0d0,0d0]
        call solve_diffusion_neumann(disconnected,matrix,rhs,solver,x, &
            info,error)
        call require(index(error,'incompatible') > 0 .and. .not. allocated(x), &
            'reject component incompatibility despite global balance')
        rhs = matmul(dense,field)
        call solve_diffusion_neumann(disconnected,matrix,rhs,solver,x, &
            info,error,gauge_node_ids=[1_int64,2_int64],gauge_values=[0d0,0d0])
        call require(index(error,'same component') > 0, &
            'reject repeated component gauges')
        call solve_diffusion_neumann(disconnected,matrix,rhs,solver,x, &
            info,error,gauge_node_ids=[1_int64])
        call require(index(error,'together') > 0, 'reject incomplete gauges')
        call solve_diffusion_neumann(disconnected,matrix,rhs,solver,x, &
            info,error,compatibility_tolerance=-1d0)
        call require(index(error,'tolerance') > 0, &
            'reject invalid compatibility tolerance')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_mixed_patch()
        !! Recover a linear solution using Dirichlet, Neumann and Robin data.
        type(mesh) :: model
        type(csr_matrix) :: matrix
        type(dirichlet_condition) :: fixed(1), prescribed
        type(neumann_condition) :: natural(2), flux
        type(robin_condition) :: robins(1), relation
        type(test_value) :: varying
        real(real64), allocatable, dimension(:) :: rhs, x
        integer(int64) :: ids(4)
        integer :: i
        character(:), allocatable :: error
        call square_mesh(3,model)
        prescribed%field_name = 'u'
        do i = 0, 3
            ids(i+1) = int(node(0,i,3),int64)
        end do
        prescribed%target_ids = ids
        varying%c = [1d0,0d0,3d0,0d0]
        prescribed%value = varying
        fixed(1) = prescribed
        flux%field_name = 'u'
        flux%target_ids = [100001_int64,100002_int64,100003_int64]
        flux%flux = constant_boundary_value(-6d0)
        natural(1) = flux
        flux%target_ids = [100004_int64,100005_int64,100006_int64]
        flux%flux = constant_boundary_value(4d0)
        natural(2) = flux
        relation%field_name = 'u'
        relation%target_ids = [100007_int64,100008_int64,100009_int64]
        relation%a = constant_boundary_value(2d0)
        relation%b = constant_boundary_value(1d0)
        varying%c = [14d0,4d0,0d0,0d0]
        relation%g = varying
        robins(1) = relation
        call assemble_diffusion(model,2d0,0d0,'u',0d0,matrix,rhs,error, &
            neumann=natural,robin=robins,boundary_degree=4)
        call require(error == '', 'assemble mixed patch: '//error)
        call solve_model(model,matrix,rhs,fixed,x)
        do i = 1, size(x)
            call require(abs(x(i)-(1d0+2d0*model%coordinates(1,i)+ &
                3d0*model%coordinates(2,i))) < 1d-9, 'mixed linear patch')
        end do
    end subroutine
! ------------------------------------------------------------------------------
    real(real64) function manufactured_error(n, variable) result(err)
        !! Compute the quadrature L2 error for a quadratic exact solution.
        integer, intent(in) :: n
            !! Number of subdivisions per side.
        logical, optional, intent(in) :: variable
            !! True to use k=1+x and its corresponding manufactured source.
        type(mesh) :: model
        type(csr_matrix) :: matrix
        type(dirichlet_condition) :: fixed(1), prescribed
        type(test_value) :: varying
        type(volume_value) :: conductivity, source
        class(reference_element), allocatable :: element
        type(quadrature_rule) :: rule
        real(real64), allocatable, dimension(:) :: rhs, x, shape
        integer(int64), allocatable, dimension(:) :: ids
        real(real64) :: pos(3), difference, h
        integer :: i, j, count_ids, cell, p, nodes(3)
        character(:), allocatable :: error
        call square_mesh(n,model)
        allocate(ids(4*n))
        count_ids = 0
        do j = 0, n
            do i = 0, n
                if (i /= 0 .and. i /= n .and. j /= 0 .and. j /= n) cycle
                count_ids = count_ids+1
                ids(count_ids) = int(node(i,j,n),int64)
            end do
        end do
        prescribed%field_name = 'u'
        prescribed%target_ids = ids
        varying%quadratic = .true.
        prescribed%value = varying
        fixed(1) = prescribed
        if (present(variable)) then
            if (variable) then
                conductivity%c = [1d0,1d0,0d0,0d0,0d0,0d0]
                source%c = [1d0,4d0,0d0,0d0,0d0,0d0]
                call assemble_diffusion_with_fields(model,conductivity,source, &
                    'u',0d0,matrix,rhs,error)
            else
                call assemble_diffusion(model,1d0,2d0,'u',0d0,matrix,rhs,error)
            end if
        else
            call assemble_diffusion(model,1d0,2d0,'u',0d0,matrix,rhs,error)
        end if
        call require(error == '', 'assemble manufactured problem: '//error)
        call solve_model(model,matrix,rhs,fixed,x)
        call create_element(cell_triangle,element,error)
        call require(error == '', 'create test element')
        call create_quadrature(cell_triangle,4,rule,error)
        call require(error == '', 'create error quadrature')
        h = 1d0/real(n,real64)
        err = 0d0
        do cell = 1, 2*n*n
            nodes = model%connectivity( &
                model%offsets(cell):model%offsets(cell)+2)
            do p = 1, size(rule%weights)
                call element%evaluate(rule%points(:,p),shape,error)
                call require(error == '', 'evaluate error quadrature')
                pos = matmul(model%coordinates(:,nodes),shape)
                difference = dot_product(x(nodes),shape)-pos(1)*(1d0-pos(1))
                err = err+h*h*rule%weights(p)*difference*difference
            end do
        end do
        err = sqrt(err)
    end function
! ------------------------------------------------------------------------------
    subroutine require(condition, message)
        !! Fail the test with a diagnostic when a condition is false.
        logical, intent(in) :: condition
            !! Test assertion.
        character(*), intent(in) :: message
            !! Failure description.
        if (.not. condition) then
            write(*,'(a)') 'FAIL: '//message
            error stop 1
        end if
    end subroutine
end program
