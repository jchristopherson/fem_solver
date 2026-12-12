! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module diffusion_test_values
    !! Test boundary data for spatial, temporal and quadratic fields.
    use iso_fortran_env, only : real64, int64
    use fem_kernel, only : boundary_value
    use fem_physics, only : scalar_diffusion_data, tensor_diffusion_data, &
        nonlinear_diffusion_data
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
    type, extends(scalar_diffusion_data) :: spatial_volume_value
        !! Three-dimensional affine test data, 1 + z.
    contains
        procedure :: evaluate => evaluate_spatial_value
    end type
    type, extends(nonlinear_diffusion_data) :: nonlinear_conductivity
        !! Test conductivity k(u) = 2 + scale*u.
        real(real64) :: scale = 1d0
            !! Coefficient of the state.
        logical :: fail = .false.
            !! Report a material evaluation failure.
    contains
        procedure :: evaluate => evaluate_nonlinear_conductivity
    end type
contains
    subroutine evaluate_nonlinear_conductivity(this, position, time, &
        cell_index, cell_id, state, value, derivative, error)
        !! Evaluate the test material.
        class(nonlinear_conductivity), intent(in) :: this
            !! Material parameters.
        real(real64), intent(in) :: position(3)
            !! Physical position, unused.
        real(real64), intent(in) :: time
            !! Evaluation time, unused.
        integer, intent(in) :: cell_index
            !! Cell position, unused.
        integer(int64), intent(in) :: cell_id
            !! External cell identifier, unused.
        real(real64), intent(in) :: state
            !! Interpolated state.
        real(real64), intent(out) :: value
            !! Conductivity.
        real(real64), intent(out) :: derivative
            !! Derivative with respect to state.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        value = 2d0+this%scale*state
        derivative = this%scale
        error = ''
        if (this%fail) error = 'Requested material failure'
    end subroutine
! ------------------------------------------------------------------------------
    subroutine evaluate_spatial_value(this, position, time, cell_index, &
        cell_id, value, error)
        !! Evaluate the z-dependent test field.
        class(spatial_volume_value), intent(in) :: this
            !! Test data object.
        real(real64), intent(in) :: position(3)
            !! Physical quadrature point.
        real(real64), intent(in) :: time
            !! Evaluation time, unused.
        integer, intent(in) :: cell_index
            !! Mesh cell position, unused.
        integer(int64), intent(in) :: cell_id
            !! External cell identifier, unused.
        real(real64), intent(out) :: value
            !! The value 1 + z.
        character(:), allocatable, intent(out) :: error
            !! Empty on success.
        value = 1d0+position(3)
        error = ''
    end subroutine
! ------------------------------------------------------------------------------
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
    !! Verify diffusion assembly, boundary conditions, and error handling.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use linalg_sparse, only : csr_matrix, csr_to_dense
    use fem_kernel, only : mesh, cell_line, cell_line3, cell_triangle, &
        cell_triangle6, cell_quadrilateral, cell_quadrilateral8, &
        cell_quadrilateral9, cell_tetrahedron, cell_tetrahedron10, &
        cell_hexahedron, cell_hexahedron20, &
        nodal_dof_map, dirichlet_condition, neumann_condition, &
        robin_condition, &
        constant_boundary_value, collect_dirichlet_dofs, apply_dirichlet_dofs, &
        csr_gmres_solver, iterative_solver_info, reference_element, &
        constraint_manager, newton_solver, nonlinear_solver_info, &
        nonlinear_retry, nonlinear_error, gmsh_reader, collect_physical_group, &
        create_element, quadrature_rule, create_quadrature
    use fem_physics, only : assemble_diffusion, &
        assemble_diffusion_with_fields, &
        assemble_diffusion_capacity, &
        assemble_nonlinear_diffusion, assemble_nonlinear_diffusion_residual, &
        nonlinear_diffusion_problem, diffusion_report, report_diffusion, &
        constant_diffusion_data, cell_diffusion_data, &
        assemble_diffusion_with_tensor, constant_tensor_diffusion_data, &
        cell_tensor_diffusion_data, solve_diffusion_neumann, &
        assemble_diffusion_with_tensor_3d, constant_tensor_diffusion_data_3d, &
        cell_tensor_diffusion_data_3d
    use diffusion_test_values, only : test_value, volume_value, &
        varying_tensor, spatial_volume_value, nonlinear_conductivity
    implicit none
    real(real64) :: coarse, fine

    call test_element_and_errors()
    call test_mixed_patch()
    call test_imported_materials()
    call test_nonlinear_material()
    call test_volume_data()
    call test_capacity()
    call test_tensor_data()
    call test_neumann_gauges()
    call test_higher_order()
    call test_tetrahedral_diffusion()
    call test_quadratic_solids()
    call test_quadratic_solid_faces()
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
    subroutine test_imported_materials()
        !! Solve an imported two-material plate and verify its interface flux.
        type(mesh) :: model
        type(gmsh_reader) :: reader
        type(cell_diffusion_data) :: conductivity
        type(constant_diffusion_data) :: source
        type(dirichlet_condition) :: fixed(2), prescribed
        type(nodal_dof_map) :: map
        type(csr_matrix) :: matrix
        type(diffusion_report) :: report
        integer(int64), allocatable :: cells(:), nodes(:)
        integer, allocatable :: dofs(:)
        real(real64), allocatable :: rhs(:), x(:), values(:)
        character(1024) :: fixture
        character(:), allocatable :: error
        integer :: i, p
        real(real64) :: exact

        call get_command_argument(1,fixture)
        call reader%read(trim(fixture),model,error)
        call require(error == '', 'import material mesh: '//error)
        allocate(conductivity%values(size(model%cell_ids)))
        conductivity%values = 0d0
        call collect_physical_group(model,2,cells,nodes,error, &
            name='low_conductivity')
        call require(error == '' .and. size(cells) == 4, &
            'import low-conductivity group')
        do i = 1, size(cells)
            p = findloc(model%cell_ids,cells(i),dim=1)
            conductivity%values(p) = 1d0
        end do
        call collect_physical_group(model,2,cells,nodes,error, &
            name='high_conductivity')
        call require(error == '' .and. size(cells) == 4, &
            'import high-conductivity group')
        do i = 1, size(cells)
            p = findloc(model%cell_ids,cells(i),dim=1)
            conductivity%values(p) = 3d0
        end do
        call collect_physical_group(model,1,cells,nodes,error,name='left')
        call require(error == '' .and. size(nodes) == 3, 'import left group')
        prescribed%field_name = 'u'
        prescribed%target_ids = nodes
        prescribed%value = constant_boundary_value(0d0)
        fixed(1) = prescribed
        call collect_physical_group(model,1,cells,nodes,error,name='right')
        call require(error == '' .and. size(nodes) == 3, 'import right group')
        prescribed%target_ids = nodes
        prescribed%value = constant_boundary_value(1d0)
        fixed(2) = prescribed
        source%value = 0d0
        call assemble_diffusion_with_fields(model,conductivity,source,'u', &
            0d0,matrix,rhs,error)
        call require(error == '', 'assemble imported materials: '//error)
        call solve_model(model,matrix,rhs,fixed,x)
        do i = 1, size(x)
            exact = min(1.5d0*model%coordinates(1,i), &
                0.75d0+0.5d0*(model%coordinates(1,i)-0.5d0))
            call require(abs(x(i)-exact) < 1d-10, &
                'imported material interface solution')
        end do
        call map%initialize(model,1,error)
        call require(error == '', 'initialize imported DOF map')
        call collect_dirichlet_dofs(model,map,'u',fixed,0d0,dofs,values,error)
        call require(error == '', 'collect imported fixed DOFs: '//error)
        call report_diffusion(model,source,x,'u',0d0,dofs,report,error, &
            conductivity=conductivity)
        call require(error == '', 'imported material report: '//error)
        do i = 1, size(report%weights)
            call require(maxval(abs(report%fluxes(:,i)-[-1.5d0,0d0,0d0])) &
                < 1d-10, 'continuous physical flux across interface')
        end do
        call require(abs(sum(report%reactions,mask= &
            mod(report%reaction_node_ids,3_int64)==1_int64)-1.5d0) &
            < 1d-10 .and. abs(sum(report%reactions,mask= &
            mod(report%reaction_node_ids,3_int64)==0_int64)+1.5d0) &
            < 1d-10 .and. &
            abs(report%balance) < 1d-10, 'imported global flux balance')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_capacity()
        !! Check consistent capacity integration and evaluator errors.
        integer, parameter :: kinds(9) = [cell_triangle,cell_triangle6, &
            cell_quadrilateral,cell_quadrilateral8,cell_quadrilateral9, &
            cell_tetrahedron,cell_tetrahedron10,cell_hexahedron, &
            cell_hexahedron20]
        type(mesh) :: model
        type(csr_matrix) :: matrix, reference_matrix
        type(constant_diffusion_data) :: capacity
        type(volume_value) :: varying
        class(reference_element), allocatable :: element
        real(real64), allocatable :: coordinates(:,:), dense(:,:), exact(:,:)
        integer :: i, nn, k
        character(:), allocatable :: error

        call square_mesh(1,model)
        capacity%value = 2d0
        call assemble_diffusion_capacity(model,capacity,0d0,matrix,error)
        call require(error == '', 'assemble capacity matrix: '//error)
        dense = csr_to_dense(matrix)
        exact = reshape([4d0,1d0,1d0,2d0, 1d0,2d0,0d0,1d0, &
            1d0,0d0,2d0,1d0, 2d0,1d0,1d0,4d0],[4,4])/12d0
        call require(maxval(abs(dense-exact)) < 1d-12, &
            'consistent capacity matrix on triangular mesh')
        varying%c = [1d0,1d0,0d0,1d0,0d0,0d0]
        call assemble_diffusion_capacity(model,varying,2d0,matrix,error, &
            volume_degree=4)
        call require(error == '', 'assemble variable capacity: '//error)
        call require(abs(sum(csr_to_dense(matrix))-3.5d0) < 1d-12, &
            'capacity evaluator receives position and time')
        capacity%value = 0d0
        call assemble_diffusion_capacity(model,capacity,0d0,matrix,error)
        call require(index(error,'Capacity must be positive') > 0 .and. &
            .not. allocated(matrix%values), 'reject nonpositive capacity')
        varying%fail_cell = 1
        call assemble_diffusion_capacity(model,varying,0d0,matrix,error)
        call require(index(error,'Requested test failure') > 0 .and. &
            .not. allocated(matrix%values), 'propagate capacity failure')
        varying%fail_cell = 0
        varying%omit_status = .true.
        call assemble_diffusion_capacity(model,varying,0d0,matrix,error)
        call require(index(error,'did not return an error status') > 0, &
            'reject missing capacity status')

        do k = 1, size(kinds)
            call create_element(kinds(k),element,error)
            call require(error == '', 'create capacity element')
            call element%reference_nodes(coordinates)
            nn = size(coordinates,2)
            if (allocated(model%coordinates)) then
                deallocate(model%coordinates,model%node_ids,model%cell_ids, &
                    model%cell_types,model%offsets,model%connectivity)
            end if
            allocate(model%coordinates(3,nn))
            model%coordinates = 0d0
            model%coordinates(:size(coordinates,1),:) = coordinates
            model%node_ids = [(int(i,int64),i=1,nn)]
            model%cell_ids = [1_int64]
            model%cell_types = [kinds(k)]
            model%offsets = [1,nn+1]
            model%connectivity = [(i,i=1,nn)]
            capacity%value = 1d0
            call assemble_diffusion_capacity(model,capacity,0d0,matrix,error)
            call require(error == '', 'assemble reference capacity: '//error)
            call assemble_diffusion_capacity(model,capacity,0d0, &
                reference_matrix,error,volume_degree=8)
            call require(error == '', 'assemble accurate reference capacity')
            dense = csr_to_dense(matrix)
            exact = csr_to_dense(reference_matrix)
            call require(maxval(abs(dense-exact)) < 1d-11 .and. &
                maxval(abs(dense-transpose(dense))) < 1d-12, &
                'capacity default quadrature integrates reference elements')
            if (kinds(k) == cell_tetrahedron10 .or. &
                kinds(k) == cell_hexahedron20) then
                call assemble_diffusion_capacity(model,capacity,0d0,matrix, &
                    error,volume_degree=3)
                call require(index(error,'volume degree 4 to 13') > 0, &
                    'reject low quadratic capacity quadrature')
            end if
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_nonlinear_material()
        !! Check the material residual, consistent tangent and failure paths.
        type(mesh) :: model
        type(csr_matrix) :: matrix, tangent, trial_tangent
        type(nonlinear_conductivity) :: material
        type(constant_diffusion_data) :: source
        type(neumann_condition) :: natural(1), flux
        type(robin_condition) :: robin(1), relation
        type(nonlinear_diffusion_problem) :: problem
        type(constraint_manager) :: constraints
        type(newton_solver) :: newton
        type(nonlinear_solver_info) :: info
        type(csr_gmres_solver) :: linear
        real(real64), allocatable :: rhs(:), residual(:), trial_residual(:)
        real(real64), allocatable :: dense(:,:), state(:), perturbed(:)
        real(real64) :: step
        integer :: i, status
        character(:), allocatable :: error

        call square_mesh(1,model)
        flux%field_name = 'u'
        flux%target_ids = [100001_int64]
        flux%flux = constant_boundary_value(3d0)
        natural(1) = flux
        relation%field_name = 'u'
        relation%target_ids = [100002_int64]
        relation%a = constant_boundary_value(2d0)
        relation%b = constant_boundary_value(1d0)
        relation%g = constant_boundary_value(4d0)
        robin(1) = relation
        source%value = 1d0
        state = [0.2d0,0.4d0,0.7d0,1.1d0]
        call assemble_nonlinear_diffusion(model,material,source,state,'u', &
            0d0,tangent,residual,error,neumann=natural,robin=robin)
        call require(error == '', 'assemble nonlinear material: '//error)
        call assemble_nonlinear_diffusion_residual(model,material,source, &
            state,'u',0d0,trial_residual,error,neumann=natural,robin=robin)
        call require(error == '' .and. &
            maxval(abs(residual-trial_residual)) < 1d-12, &
            'residual-only assembly matches full assembly')
        dense = csr_to_dense(tangent)
        step = 1d-7
        do i = 1, size(state)
            perturbed = state
            perturbed(i) = perturbed(i)+step
            call assemble_nonlinear_diffusion(model,material,source, &
                perturbed,'u',0d0,trial_tangent,trial_residual,error, &
                neumann=natural,robin=robin)
            call require(error == '', 'assemble perturbed nonlinear state')
            call require(maxval(abs((trial_residual-residual)/step- &
                dense(:,i))) < 1d-6, 'consistent nonlinear tangent')
        end do
        material%scale = 0d0
        call assemble_nonlinear_diffusion(model,material,source,state,'u', &
            0d0,tangent,residual,error,neumann=natural,robin=robin)
        call require(error == '', 'assemble constant nonlinear material')
        call assemble_diffusion(model,2d0,1d0,'u',0d0,matrix,rhs,error, &
            neumann=natural,robin=robin)
        call require(error == '', 'assemble equivalent linear material')
        call require(maxval(abs(csr_to_dense(tangent)- &
            csr_to_dense(matrix))) < 1d-12 .and. &
            maxval(abs(residual-(matmul(csr_to_dense(matrix),state)-rhs))) &
            < 1d-12, 'nonlinear constant limit includes boundary residual')
        material%fail = .true.
        call assemble_nonlinear_diffusion(model,material,source,state,'u', &
            0d0,tangent,residual,error)
        call require(index(error,'Requested material failure') > 0 .and. &
            .not. allocated(residual), 'propagate material failure')
        material%fail = .false.
        material%scale = -100d0
        call assemble_nonlinear_diffusion(model,material,source,state,'u', &
            0d0,tangent,residual,error)
        call require(index(error,'Invalid nonlinear conductivity') > 0 .and. &
            .not. allocated(residual), 'reject nonpositive conductivity')
        call assemble_nonlinear_diffusion(model,material,source,state(:2),'u', &
            0d0,tangent,residual,error)
        call require(index(error,'one value per node') > 0, &
            'reject invalid nonlinear state size')

        call square_mesh(2,problem%model)
        source%value = -1d0
        material%scale = 1d0
        allocate(problem%source,source=source)
        allocate(problem%conductivity,source=material)
        problem%field_name = 'u'
        trial_residual = [(0d0,i=1,9)]
        call problem%residual([-3d0,-3d0,-3d0,-3d0,-3d0, &
            -3d0,-3d0,-3d0,-3d0],trial_residual,status,error)
        call require(status == nonlinear_retry .and. len(error) > 0, &
            'nonpositive trial conductivity requests backtracking')
        select type (p => problem%conductivity)
        type is (nonlinear_conductivity)
            p%fail = .true.
        end select
        call problem%residual([(0d0,i=1,9)],trial_residual,status,error)
        call require(status == nonlinear_error .and. &
            index(error,'Requested material failure') > 0, &
            'material evaluation errors are fatal')
        select type (p => problem%conductivity)
        type is (nonlinear_conductivity)
            p%fail = .false.
        end select
        call constraints%initialize_relations(9,[1,3,4,6,7,9], &
            [0d0,1d0,0d0,1d0,0d0,1d0],[1,1,1,1,1,1,1], &
            [integer ::],[real(real64) ::],error)
        call require(error == '', 'initialize nonlinear constraints')
        linear%relative_tolerance = 1d-12
        state = [(0.1d0,i=1,9)]
        call newton%solve(problem,linear,constraints,state,info,error)
        call require(error == '' .and. info%converged, &
            'solve nonlinear diffusion: '//error)
        call require(maxval(abs(state-problem%model%coordinates(1,:))) &
            < 1d-8, 'recover nonlinear manufactured solution')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine check_nonlinear_solid(model)
        !! Check 3D quadratic solid and boundary residuals and tangents.
        type(mesh), intent(in) :: model
            !! One solid followed by compatible exterior boundary faces.
        type(csr_matrix) :: matrix, tangent, other
        type(nonlinear_conductivity) :: material
        type(constant_diffusion_data) :: source
        type(neumann_condition) :: natural(1), flux
        type(robin_condition) :: robin(1), relation
        type(diffusion_report) :: report
        real(real64), allocatable :: state(:), perturbed(:), residual(:)
        real(real64), allocatable :: trial(:), rhs(:), dense(:,:)
        real(real64) :: step
        integer :: i
        character(:), allocatable :: error

        flux%field_name = 'u'
        flux%target_ids = [model%cell_ids(2)]
        flux%flux = constant_boundary_value(3d0)
        natural(1) = flux
        relation%field_name = 'u'
        relation%target_ids = [model%cell_ids(3)]
        relation%a = constant_boundary_value(2d0)
        relation%b = constant_boundary_value(1d0)
        relation%g = constant_boundary_value(4d0)
        robin(1) = relation
        source%value = 1d0
        state = 0.2d0+model%coordinates(1,:)+model%coordinates(2,:)*0.3d0
        call assemble_nonlinear_diffusion(model,material,source,state,'u', &
            0d0,tangent,residual,error,neumann=natural,robin=robin)
        call require(error == '', 'assemble nonlinear solid: '//error)
        call assemble_nonlinear_diffusion_residual(model,material,source, &
            state,'u',0d0,trial,error,neumann=natural,robin=robin)
        call require(error == '' .and. maxval(abs(residual-trial)) < 1d-11, &
            'solid residual-only assembly matches full assembly')
        call report_diffusion(model,source,state,'u',0d0,[integer ::], &
            report,error,nonlinear=material,neumann=natural,robin=robin)
        call require(error == '', 'nonlinear solid report: '//error)
        do i = 1, size(report%weights)
            call require(maxval(abs(report%fluxes(:,i)+[1d0,0.3d0,0d0]* &
                (2.2d0+report%positions(1,i)+0.3d0* &
                report%positions(2,i)))) < 1d-10, &
                'nonlinear conductivity physical flux')
        end do
        dense = csr_to_dense(tangent)
        step = 1d-7
        do i = 1, size(state)
            perturbed = state
            perturbed(i) = perturbed(i)+step
            call assemble_nonlinear_diffusion(model,material,source, &
                perturbed,'u',0d0,other,trial,error, &
                neumann=natural,robin=robin)
            call require(error == '', 'assemble perturbed nonlinear solid')
            call require(maxval(abs((trial-residual)/step-dense(:,i))) < &
                1d-6, 'consistent nonlinear solid tangent')
        end do
        material%scale = 0d0
        call assemble_nonlinear_diffusion(model,material,source,state,'u', &
            0d0,tangent,residual,error,neumann=natural,robin=robin)
        call require(error == '', 'assemble constant solid material')
        call assemble_diffusion(model,2d0,1d0,'u',0d0,matrix,rhs,error, &
            neumann=natural,robin=robin)
        call require(error == '', 'assemble linear solid material')
        call require(maxval(abs(csr_to_dense(tangent)- &
            csr_to_dense(matrix))) < 1d-11 .and. &
            maxval(abs(residual-(matmul(csr_to_dense(matrix),state)-rhs))) &
            < 1d-11, 'solid material includes natural boundary residual')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_quadratic_solid_faces()
        !! Check matching and mismatched faces between quadratic solid cells.
        integer, parameter :: types(2) = [cell_tetrahedron10, &
            cell_hexahedron20]
        integer, parameter :: tet_face(6) = [1,2,3,5,6,7]
        integer, parameter :: hex_face(8) = [2,3,7,6,10,19,14,18]
        type(mesh) :: model, invalid
        type(csr_matrix) :: matrix
        type(neumann_condition) :: natural(1), flux
        class(reference_element), allocatable :: element
        real(real64), allocatable :: reference(:,:), dense(:,:)
        real(real64), allocatable :: rhs(:), field(:)
        real(real64) :: xyz(3), coordinates(3,40)
        integer :: c, element_number, i, j, nn, n, map(20,2)
        integer :: face_count, face_kind, local_mid
        logical :: found
        character(:), allocatable :: error

        do c = 1, 2
            call create_element(types(c),element,error)
            call require(error == '', 'create adjacent solid element')
            call element%reference_nodes(reference)
            nn = size(reference,2)
            n = 0
            do element_number = 1, 2
                do i = 1, nn
                    xyz = reference(:,i)
                    if (types(c) == cell_hexahedron20) then
                        xyz = (xyz+1d0)/2d0
                        xyz(1) = xyz(1)+element_number-1
                    else if (element_number == 2) then
                        xyz = [reference(2,i),reference(1,i),-reference(3,i)]
                    end if
                    found = .false.
                    do j = 1, n
                        if (all(xyz == coordinates(:,j))) then
                            found = .true.
                            exit
                        end if
                    end do
                    if (.not. found) then
                        n = n+1
                        coordinates(:,n) = xyz
                        j = n
                    end if
                    map(i,element_number) = j
                end do
            end do
            face_count = 6
            face_kind = cell_triangle6
            local_mid = 5
            if (types(c) == cell_hexahedron20) then
                face_count = 8
                face_kind = cell_quadrilateral8
                local_mid = 12
            end if
            model%coordinates = coordinates(:,:n)
            model%node_ids = [(int(i,int64),i=1,n)]
            model%cell_ids = [1_int64,2_int64,3_int64]
            model%cell_types = [types(c),types(c),face_kind]
            model%offsets = [1,nn+1,2*nn+1,2*nn+face_count+1]
            allocate(model%connectivity(2*nn+face_count))
            model%connectivity(:nn) = map(:nn,1)
            model%connectivity(nn+1:2*nn) = map(:nn,2)
            if (types(c) == cell_tetrahedron10) then
                model%connectivity(2*nn+1:) = map(tet_face,1)
            else
                model%connectivity(2*nn+1:) = map(hex_face,1)
            end if
            call assemble_diffusion(model,1d0,0d0,'u',0d0,matrix,rhs,error)
            call require(error == '', 'conforming quadratic solids: '//error)
            flux%field_name = 'u'
            flux%target_ids = [3_int64]
            flux%flux = constant_boundary_value(1d0)
            natural(1) = flux
            call assemble_diffusion(model,1d0,0d0,'u',0d0,matrix,rhs,error, &
                neumann=natural)
            call require(index(error,'exterior face') > 0, &
                'reject natural condition on shared quadratic face')
            invalid = model
            j = invalid%connectivity(invalid%offsets(2)+local_mid-1)
            invalid%coordinates = reshape([reshape(model%coordinates,[3*n]), &
                model%coordinates(:,j)],[3,n+1])
            invalid%node_ids = [model%node_ids,int(n+1,int64)]
            invalid%connectivity(invalid%offsets(2)+local_mid-1) = n+1
            call assemble_diffusion(invalid,1d0,0d0,'u',0d0,matrix,rhs,error)
            call require(index(error,'nonconforming faces') > 0, &
                'reject unequal midpoint IDs on a shared solid face')
            deallocate(model%coordinates,model%node_ids,model%cell_ids, &
                model%cell_types,model%offsets,model%connectivity)
        end do
        call create_element(cell_hexahedron,element,error)
        call require(error == '', 'create linear hexahedron')
        call element%reference_nodes(reference)
        model%coordinates = (reference+1d0)/2d0
        model%node_ids = [(int(i,int64),i=1,8)]
        model%cell_ids = [1_int64]
        model%cell_types = [cell_hexahedron]
        model%offsets = [1,9]
        model%connectivity = [(i,i=1,8)]
        call assemble_diffusion(model,1d0,0d0,'u',0d0,matrix,rhs,error)
        call require(error == '', 'assemble linear hexahedron: '//error)
        dense = csr_to_dense(matrix)
        field = reference(1,:)*reference(2,:)*reference(3,:)
        call require(abs(dot_product(field,matmul(dense,field))-4d0/3d0) &
            < 1d-11, 'linear hexahedron has no underintegrated mode')
        model%cell_ids = [1_int64,2_int64]
        model%cell_types = [cell_hexahedron,cell_quadrilateral]
        model%offsets = [1,9,13]
        model%connectivity = [(i,i=1,8),2,3,7,6]
        flux%field_name = 'u'
        flux%target_ids = [2_int64]
        flux%flux = constant_boundary_value(2d0)
        natural(1) = flux
        call assemble_diffusion(model,1d0,0d0,'u',0d0,matrix,rhs,error, &
            neumann=natural)
        call require(error == '', 'linear hexahedron face: '//error)
        call require(abs(sum(rhs)-2d0) < 1d-12, &
            'linear hexahedron face flux')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_quadratic_solids()
        !! Check 3D quadratic solids, face loads and pure-Neumann solutions.
        integer, parameter :: types(2) = [cell_tetrahedron10, &
            cell_hexahedron20]
        integer, parameter :: tetra_faces(6,4) = reshape([ &
            1,2,3,5,6,7, 1,2,4,5,9,8, &
            1,3,4,7,10,8, 2,3,4,6,10,9],[6,4])
        integer, parameter :: hex_faces(8,6) = reshape([ &
            1,2,3,4,9,10,11,12, 5,6,7,8,13,14,15,16, &
            1,2,6,5,9,18,13,17, 2,3,7,6,10,19,14,18, &
            3,4,8,7,11,20,15,19, 4,1,5,8,12,17,16,20],[8,6])
        type(mesh) :: model, invalid
        type(csr_matrix) :: matrix, robin_matrix
        type(neumann_condition) :: natural(1), flux
        type(robin_condition) :: robin(1), relation
        type(constant_tensor_diffusion_data_3d) :: tensor
        type(constant_diffusion_data) :: source, conductivity
        type(diffusion_report) :: report
        type(csr_gmres_solver) :: solver
        type(iterative_solver_info) :: info
        class(reference_element), allocatable :: element
        real(real64), allocatable :: reference(:,:), rhs(:), x(:), field(:)
        real(real64), allocatable :: dense(:,:), robin_dense(:,:), extra(:)
        real(real64) :: volume, expected_mean, factor
        integer :: c, i, nn, nf, nface, p, face_kind
        character(:), allocatable :: error

        solver%relative_tolerance = 1d-12
        solver%absolute_tolerance = 1d-13
        solver%max_matvecs = 2000
        do c = 1, 2
            call create_element(types(c),element,error)
            call require(error == '', 'create quadratic solid')
            call element%reference_nodes(reference)
            nn = size(reference,2)
            nf = 4
            nface = 6
            face_kind = cell_triangle6
            volume = 1d0/6d0
            expected_mean = 0.3d0
            if (types(c) == cell_hexahedron20) then
                nf = 6
                nface = 8
                face_kind = cell_quadrilateral8
                volume = 1d0
                expected_mean = 1d0
                reference = (reference+1d0)/2d0
            end if
            model%coordinates = reference
            model%node_ids = [(int(i,int64),i=1,nn)]
            allocate(model%cell_ids(nf+1),model%cell_types(nf+1), &
                model%offsets(nf+2),model%connectivity(nn+nf*nface))
            model%cell_ids = [(int(10+i,int64),i=1,nf+1)]
            model%cell_types = face_kind
            model%cell_types(1) = types(c)
            model%offsets(1:2) = [1,nn+1]
            model%connectivity(:nn) = [(i,i=1,nn)]
            p = nn+1
            do i = 1, nf
                if (types(c) == cell_tetrahedron10) then
                    model%connectivity(p:p+nface-1) = tetra_faces(:,i)
                else
                    model%connectivity(p:p+nface-1) = hex_faces(:,i)
                end if
                p = p+nface
                model%offsets(i+2) = p
            end do
            call check_nonlinear_solid(model)
            call assemble_diffusion(model,1d0,6d0,'u',0d0,matrix,rhs,error)
            call require(error == '', 'quadratic solid assembly: '//error)
            dense = csr_to_dense(matrix)
            field = model%coordinates(1,:)+2d0*model%coordinates(2,:)+ &
                3d0*model%coordinates(3,:)
            call require(abs(sum(rhs)-6d0*volume) < 1d-11, &
                'quadratic solid source integral')
            call require(abs(dot_product(field,matmul(dense,field))- &
                14d0*volume) < 1d-10, 'quadratic solid affine energy')
            tensor%value = reshape([2d0,0d0,0d0, 0d0,3d0,0d0, &
                0d0,0d0,4d0],[3,3])
            source%value = 0d0
            call assemble_diffusion_with_tensor_3d(model,tensor,source,'u', &
                0d0,matrix,rhs,error)
            call require(error == '', 'quadratic solid tensor: '//error)
            dense = csr_to_dense(matrix)
            call require(abs(dot_product(field,matmul(dense,field))- &
                50d0*volume) < 1d-10, 'quadratic solid tensor energy')
            call report_diffusion(model,source,field,'u',0d0,[integer ::], &
                report,error,tensor_3d=tensor)
            call require(error == '', 'quadratic tensor flux report: '//error)
            do i = 1, size(report%weights)
                call require(maxval(abs(report%fluxes(:,i)- &
                    [-2d0,-6d0,-12d0])) < 1d-10, &
                    'quadratic solid tensor flux')
            end do
            call assemble_diffusion_with_tensor_3d(model,tensor,source,'u', &
                0d0,matrix,rhs,error,volume_degree=3)
            call require(index(error,'volume degree 4 to 13') > 0 .and. &
                .not. allocated(rhs), 'reject low quadratic volume degree')

            ! Exact u=x^2+y^2+z^2 has source -6 and nonzero flux only on
            ! the tetrahedron's slanted face or the cube's positive faces.
            flux%field_name = 'u'
            if (types(c) == cell_tetrahedron10) then
                flux%target_ids = [15_int64]
                flux%flux = constant_boundary_value(2d0/sqrt(3d0))
            else
                flux%target_ids = [13_int64,15_int64,16_int64]
                flux%flux = constant_boundary_value(2d0)
            end if
            natural(1) = flux
            call assemble_diffusion(model,1d0,-6d0,'u',0d0,matrix,rhs,error, &
                neumann=natural,boundary_degree=3)
            call require(index(error,'boundaries need degree 4 to 13') > 0 &
                .and. .not. allocated(rhs), &
                'reject low quadratic face degree')
            call assemble_diffusion(model,1d0,-6d0,'u',0d0,matrix,rhs,error, &
                neumann=natural)
            call require(error == '', 'quadratic solid face loads: '//error)
            call require(abs(sum(rhs)) < 1d-11, 'quadratic load compatibility')
            call solve_diffusion_neumann(model,matrix,rhs,solver,x,info,error)
            call require(error == '', 'quadratic solid gauge: '//error)
            field = sum(model%coordinates**2,dim=1)-expected_mean
            call require(maxval(abs(x-field)) < 1d-9, &
                'quadratic solid manufactured Neumann solution')
            source%value = -6d0
            conductivity%value = 1d0
            call report_diffusion(model,source,x,'u',0d0,[integer ::], &
                report,error,conductivity=conductivity,neumann=natural)
            call require(error == '', 'quadratic solid report: '//error)
            call require(abs(report%source+6d0*volume) < 1d-10 .and. &
                abs(report%balance) < 1d-10, &
                'quadratic solid global conservation')
            call require(maxval(abs(report%fluxes+2d0*report%positions)) &
                < 1d-9, 'quadratic solid pointwise physical flux')

            relation%field_name = 'u'
            relation%target_ids = [12_int64]
            relation%a = constant_boundary_value(1d0)
            relation%b = constant_boundary_value(1d0)
            relation%g = constant_boundary_value(0d0)
            robin(1) = relation
            call assemble_diffusion(model,1d0,0d0,'u',0d0, &
                robin_matrix,extra,error,robin=robin)
            call require(error == '', 'quadratic solid Robin face: '//error)
            robin_dense = csr_to_dense(robin_matrix)
            call assemble_diffusion(model,1d0,0d0,'u',0d0,matrix,rhs,error)
            call require(error == '', 'quadratic solid reference: '//error)
            dense = csr_to_dense(matrix)
            p = model%connectivity(model%offsets(2)+nface/2)
            factor = 4d0/45d0
            if (types(c) == cell_hexahedron20) factor = 8d0/45d0
            call require(abs(robin_dense(p,p)-dense(p,p)-factor) < 1d-11, &
                'quadratic face consistent Robin integral')
            invalid = model
            invalid%connectivity(invalid%offsets(2)+nface/2) = nn
            call assemble_diffusion(invalid,1d0,0d0,'u',0d0, &
                matrix,rhs,error,robin=robin)
            call require(index(error,'does not match') > 0, &
                'reject mismatched quadratic face midpoint')
            invalid = model
            p = invalid%connectivity(invalid%offsets(2)+nface/2)
            invalid%coordinates(2,p) = -0.2d0
            flux%target_ids = [12_int64]
            flux%flux = constant_boundary_value(1d0)
            natural(1) = flux
            call assemble_diffusion(invalid,1d0,0d0,'u',0d0, &
                matrix,rhs,error,neumann=natural)
            call require(error == '', 'curved solid face: '//error)
            factor = 0.5d0+0.8d0/6d0
            if (types(c) == cell_hexahedron20) factor = 1d0+0.4d0/3d0
            call require(abs(sum(rhs)-factor) < 1d-11, &
                'integrate curved isoparametric face')
            deallocate(model%coordinates,model%node_ids,model%cell_ids, &
                model%cell_types,model%offsets,model%connectivity)
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_higher_order()
        !! Check isoparametric cells, quadratic edges and the integral gauge.
        integer, parameter :: kinds(4) = [cell_triangle6,cell_quadrilateral, &
            cell_quadrilateral8,cell_quadrilateral9]
        type(mesh) :: model, invalid
        type(csr_matrix) :: matrix, boundary_matrix
        type(neumann_condition) :: natural(1), flux
        type(robin_condition) :: robin(1), relation
        type(csr_gmres_solver) :: solver
        type(iterative_solver_info) :: info
        type(constant_tensor_diffusion_data) :: tensor
        type(constant_diffusion_data) :: source
        type(dirichlet_condition) :: fixed(1), prescribed
        type(test_value) :: exact
        class(reference_element), allocatable :: element
        real(real64), allocatable :: reference(:,:), rhs(:), boundary_rhs(:)
        real(real64), allocatable :: dense(:,:), with_boundary(:,:), x(:)
        real(real64), allocatable :: field(:)
        real(real64) :: area, mean_value
        integer :: c, i, nn, corners, mid, edge_kind
        character(:), allocatable :: error

        solver%relative_tolerance = 1d-12
        solver%absolute_tolerance = 1d-13
        do c = 1, size(kinds)
            call create_element(kinds(c),element,error)
            call require(error == '', 'create higher-order element')
            call element%reference_nodes(reference)
            nn = size(reference,2)
            allocate(model%coordinates(3,nn),model%node_ids(nn))
            model%coordinates = 0d0
            if (kinds(c) == cell_triangle6) then
                model%coordinates(1:2,:) = reference
                area = 0.5d0
                mean_value = 2d0/3d0
                corners = 3
            else
                model%coordinates(1:2,:) = (reference+1d0)/2d0
                area = 1d0
                mean_value = 1d0
                corners = 4
            end if
            model%node_ids = [(int(i,int64),i=1,nn)]
            model%cell_ids = [10_int64,20_int64]
            edge_kind = cell_line
            model%cell_types = [kinds(c),edge_kind]
            model%connectivity = [(i,i=1,nn),1,2]
            if (nn >= 2*corners) then
                edge_kind = cell_line3
                model%cell_types(2) = edge_kind
                model%connectivity = [model%connectivity,corners+1]
            end if
            model%offsets = [1,nn+1,size(model%connectivity)+1]
            call assemble_diffusion(model,1d0,2d0,'u',0d0,matrix,rhs,error)
            call require(error == '', 'assemble higher-order cell: '//error)
            dense = csr_to_dense(matrix)
            field = model%coordinates(1,:)+model%coordinates(2,:)
            call require(abs(sum(rhs)-2d0*area) < 1d-12, &
                'integrate higher-order source')
            call require(abs(dot_product(field,matmul(dense,field))- &
                2d0*area) < 1d-11, 'higher-order affine field energy')
            call require(maxval(abs(matmul(dense,spread(1d0,1,nn)))) &
                < 1d-11, 'higher-order constant nullspace')
            rhs = matmul(dense,field)
            call solve_diffusion_neumann(model,matrix,rhs,solver,x,info,error)
            call require(error == '', 'higher-order Neumann gauge: '//error)
            call require(maxval(abs(x-field+mean_value)) < 1d-9, &
                'higher-order area-weighted mean')
            tensor%value = reshape([2d0,0.5d0,0.5d0,3d0],[2,2])
            source%value = 0d0
            call assemble_diffusion_with_tensor(model,tensor,source,'u',0d0, &
                matrix,rhs,error)
            call require(error == '', 'higher-order tensor assembly: '//error)
            dense = csr_to_dense(matrix)
            call require(abs(dot_product(field,matmul(dense,field))- &
                6d0*area) < 1d-11, 'higher-order tensor energy')

            if (kinds(c) == cell_quadrilateral9) then
                prescribed%field_name = 'u'
                prescribed%target_ids = [(int(i,int64),i=1,8)]
                exact%quadratic = .true.
                prescribed%value = exact
                fixed(1) = prescribed
                call assemble_diffusion(model,1d0,2d0,'u',0d0, &
                    matrix,rhs,error)
                call require(error == '', 'assemble quadratic patch')
                call solve_model(model,matrix,rhs,fixed,x)
                call require(maxval(abs(x-model%coordinates(1,:)* &
                    (1d0-model%coordinates(1,:)))) < 1d-10, &
                    'quadratic patch including unconstrained interior node')
            end if
            flux%field_name = 'u'
            flux%target_ids = [20_int64]
            flux%flux = constant_boundary_value(2d0)
            natural(1) = flux
            call assemble_diffusion(model,1d0,0d0,'u',0d0,matrix,rhs,error, &
                neumann=natural)
            call require(error == '', 'higher-order Neumann edge: '//error)
            if (edge_kind == cell_line3) then
                mid = corners+1
                call require(abs(rhs(1)-1d0/3d0) < 1d-12 .and. &
                    abs(rhs(2)-1d0/3d0) < 1d-12 .and. &
                    abs(rhs(mid)-4d0/3d0) < 1d-12, &
                    'quadratic edge consistent load')
                relation%field_name = 'u'
                relation%target_ids = [20_int64]
                relation%a = constant_boundary_value(1d0)
                relation%b = constant_boundary_value(1d0)
                relation%g = constant_boundary_value(0d0)
                robin(1) = relation
                call assemble_diffusion(model,1d0,0d0,'u',0d0, &
                    boundary_matrix,boundary_rhs,error,robin=robin)
                call require(error == '', 'quadratic Robin edge: '//error)
                with_boundary = csr_to_dense(boundary_matrix)
                dense = csr_to_dense(matrix)
                call require(abs(with_boundary(mid,mid)-dense(mid,mid)- &
                    8d0/15d0) < 1d-12, 'quadratic Robin consistent matrix')
                invalid = model
                invalid%connectivity(size(invalid%connectivity)) = corners+2
                call assemble_diffusion(invalid,1d0,0d0,'u',0d0, &
                    matrix,rhs,error,neumann=natural)
                call require(len(error) > 0, 'reject mismatched edge midpoint')
                if (kinds(c) == cell_triangle6) then
                    invalid = model
                    invalid%coordinates(2,4) = -0.2d0
                    call assemble_diffusion(invalid,1d0,2d0,'u',0d0, &
                        matrix,rhs,error,neumann=natural,boundary_degree=12)
                    call require(error == '', 'curved triangle: '//error)
                    call require(abs(sum(rhs)- &
                        (2d0*(0.5d0+0.8d0/6d0) + &
                        2d0*(0.5d0*sqrt(1.64d0)+asinh(0.8d0)/1.6d0))) &
                        < 1d-7, 'curved cell and edge integration')
                    invalid%coordinates(2,4) = 10d0
                    call assemble_diffusion(invalid,1d0,0d0,'u',0d0, &
                        matrix,rhs,error)
                    call require(len(error) > 0, &
                        'reject inverted curved cell mapping')
                end if
            end if
            deallocate(model%coordinates,model%node_ids,model%cell_ids, &
                model%cell_types,model%connectivity,model%offsets)
        end do
        model%coordinates = reshape([0d0,0d0,0d0, 1d0,0d0,0d0, &
            1d0,1d0,0d0, 0d0,1d0,0d0, 0.5d0,0d0,0d0, &
            1d0,0.5d0,0d0, 0.5d0,0.5d0,0d0, 0.5d0,1d0,0d0, &
            0d0,0.5d0,0d0],[3,9])
        model%node_ids = [(int(i,int64),i=1,9)]
        model%cell_ids = [10_int64,11_int64]
        model%cell_types = [cell_triangle6,cell_triangle6]
        model%offsets = [1,7,13]
        model%connectivity = [1,2,3,5,6,7, 1,3,4,7,8,9]
        call assemble_diffusion(model,1d0,0d0,'u',0d0,matrix,rhs,error)
        call require(error == '', 'conforming quadratic cells: '//error)
        invalid = model
        invalid%coordinates = reshape([reshape(model%coordinates,[27]), &
            0.5d0,0.5d0,0d0],[3,10])
        invalid%node_ids = [model%node_ids,10_int64]
        invalid%connectivity(10) = 10
        call assemble_diffusion(invalid,1d0,0d0,'u',0d0,matrix,rhs,error)
        call require(index(error,'nonconforming') > 0, &
            'reject unequal midpoint IDs on a shared edge')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_tetrahedral_diffusion()
        !! Check 3D volume, triangular faces and mean-zero Neumann solutions.
        type(mesh) :: model, invalid, patch
        type(csr_matrix) :: matrix, boundary_matrix
        type(neumann_condition) :: natural(1), flux, patch_flux(4)
        type(robin_condition) :: robin(1), relation
        type(constant_tensor_diffusion_data) :: tensor
        type(constant_tensor_diffusion_data_3d) :: tensor3
        type(cell_tensor_diffusion_data_3d) :: per_cell
        type(constant_diffusion_data) :: source
        type(spatial_volume_value) :: varying
        type(csr_gmres_solver) :: solver
        type(iterative_solver_info) :: info
        real(real64), allocatable :: rhs(:), boundary_rhs(:), x(:)
        real(real64), allocatable :: dense(:,:), with_boundary(:,:)
        real(real64) :: field(4)
        integer :: i
        character(:), allocatable :: error

        model%coordinates = reshape([0d0,0d0,0d0, 2d0,0d0,0d0, &
            1d0,3d0,0d0, 1d0,1d0,4d0],[3,4])
        model%node_ids = [1_int64,2_int64,3_int64,4_int64]
        model%cell_ids = [10_int64,20_int64]
        model%cell_types = [cell_tetrahedron,cell_triangle]
        model%offsets = [1,5,8]
        model%connectivity = [1,2,3,4, 3,2,1]
        call assemble_diffusion(model,1d0,3d0,'u',0d0,matrix,rhs,error)
        call require(error == '', 'assemble tetrahedron: '//error)
        dense = csr_to_dense(matrix)
        field = model%coordinates(1,:)+2d0*model%coordinates(2,:)+ &
            3d0*model%coordinates(3,:)
        call require(abs(sum(rhs)-12d0) < 1d-11, '3D source integral')
        call require(abs(dot_product(field,matmul(dense,field))-56d0) &
            < 1d-10, 'skew tetrahedron affine energy')
        call require(maxval(abs(matmul(dense,[1d0,1d0,1d0,1d0]))) &
            < 1d-12, '3D constant nullspace')
        call assemble_diffusion_with_fields(model,varying,varying,'u',0d0, &
            matrix,rhs,error)
        call require(error == '', '3D variable data: '//error)
        with_boundary = csr_to_dense(matrix)
        call require(abs(dot_product(field,matmul(with_boundary,field))- &
            112d0) < 1d-10 .and. abs(sum(rhs)-8d0) < 1d-11, &
            'evaluate 3D conductivity and source at physical points')
        tensor3%value = reshape([2d0,0.5d0,0.25d0, &
            0.5d0,3d0,0.75d0, 0.25d0,0.75d0,4d0],[3,3])
        source%value = 0d0
        call assemble_diffusion_with_tensor_3d(model,tensor3,source,'u',0d0, &
            matrix,rhs,error)
        call require(error == '', '3D anisotropic tensor: '//error)
        with_boundary = csr_to_dense(matrix)
        call require(abs(dot_product(field,matmul(with_boundary,field))- &
            250d0) < 1d-10, '3D anisotropic energy')
        allocate(per_cell%values(3,3,1))
        per_cell%values(:,:,1) = tensor3%value
        call assemble_diffusion_with_tensor_3d(model,per_cell,source,'u',0d0, &
            matrix,rhs,error)
        call require(error == '', '3D per-cell tensor: '//error)
        call require(maxval(abs(csr_to_dense(matrix)-with_boundary)) < 1d-12, &
            '3D per-cell tensor matches constant tensor')
        tensor3%value(1,2) = 2d0
        call assemble_diffusion_with_tensor_3d(model,tensor3,source,'u',0d0, &
            matrix,rhs,error)
        call require(index(error,'symmetric') > 0, 'reject nonsymmetric XYZ')
        tensor3%value = reshape([1d0,0d0,0d0, 0d0,1d0,2d0, &
            0d0,2d0,1d0],[3,3])
        call assemble_diffusion_with_tensor_3d(model,tensor3,source,'u',0d0, &
            matrix,rhs,error)
        call require(index(error,'positive definite') > 0, &
            'reject indefinite XYZ tensor')
        call assemble_diffusion(model,1d0,0d0,'u',0d0,matrix,rhs,error)
        call require(error == '', '3D constant reference system')
        dense = csr_to_dense(matrix)
        rhs = matmul(dense,field)
        solver%relative_tolerance = 1d-12
        solver%absolute_tolerance = 1d-13
        call solve_diffusion_neumann(model,matrix,rhs,solver,x,info,error)
        call require(error == '', '3D Neumann gauge: '//error)
        call require(maxval(abs(x-field+6d0)) < 1d-10, &
            '3D volume-weighted mean')
        flux%field_name = 'u'
        flux%target_ids = [20_int64,20_int64]
        flux%flux = constant_boundary_value(2d0)
        natural(1) = flux
        call assemble_diffusion(model,1d0,0d0,'u',0d0,matrix,rhs,error, &
            neumann=natural)
        call require(error == '', '3D Neumann face: '//error)
        call require(maxval(abs(rhs-[2d0,2d0,2d0,0d0])) < 1d-11, &
            '3D face flux and repeated targets')
        relation%field_name = 'u'
        relation%target_ids = [20_int64]
        relation%a = constant_boundary_value(1d0)
        relation%b = constant_boundary_value(1d0)
        relation%g = constant_boundary_value(0d0)
        robin(1) = relation
        call assemble_diffusion(model,1d0,0d0,'u',0d0,boundary_matrix, &
            boundary_rhs,error,robin=robin)
        call require(error == '', '3D Robin face: '//error)
        with_boundary = csr_to_dense(boundary_matrix)
        dense = csr_to_dense(matrix)
        call require(abs(with_boundary(1,1)-dense(1,1)-0.5d0) < 1d-12 &
            .and. abs(with_boundary(1,2)-dense(1,2)-0.25d0) < 1d-12, &
            '3D consistent Robin face matrix')
        invalid = model
        invalid%connectivity(2:3) = invalid%connectivity(3:2:-1)
        call assemble_diffusion(invalid,1d0,0d0,'u',0d0,matrix,rhs,error)
        call require(len(error) > 0, 'reject inverted tetrahedron')
        invalid = model
        invalid%coordinates = reshape([reshape(model%coordinates,[12]), &
            0d0,0d0,-1d0],[3,5])
        invalid%node_ids = [model%node_ids,5_int64]
        invalid%cell_ids = [10_int64,20_int64,30_int64]
        invalid%cell_types = [cell_tetrahedron,cell_triangle,cell_tetrahedron]
        invalid%offsets = [1,5,8,12]
        invalid%connectivity = [model%connectivity,1,3,2,5]
        call assemble_diffusion(invalid,1d0,0d0,'u',0d0,matrix,rhs,error, &
            neumann=natural)
        call require(index(error,'exterior face') > 0, &
            'reject interior triangular face')
        tensor%value = reshape([1d0,0d0,0d0,1d0],[2,2])
        source%value = 0d0
        call assemble_diffusion_with_tensor(model,tensor,source,'u',0d0, &
            matrix,rhs,error)
        call require(index(error,'not supported in 3D') > 0, &
            'reject planar tensor on spatial mesh')

        patch%coordinates = reshape([0d0,0d0,0d0, 1d0,0d0,0d0, &
            0d0,1d0,0d0, 0d0,0d0,1d0],[3,4])
        patch%node_ids = [1_int64,2_int64,3_int64,4_int64]
        patch%cell_ids = [10_int64,21_int64,22_int64,23_int64,24_int64]
        patch%cell_types = [cell_tetrahedron,cell_triangle,cell_triangle, &
            cell_triangle,cell_triangle]
        patch%offsets = [1,5,8,11,14,17]
        patch%connectivity = [1,2,3,4, 1,2,3, 1,4,2, 1,3,4, 2,3,4]
        do i = 1, 4
            flux%target_ids = [int(20+i,int64)]
            select case (i)
            case (1)
                flux%flux = constant_boundary_value(-3d0)
            case (2)
                flux%flux = constant_boundary_value(-2d0)
            case (3)
                flux%flux = constant_boundary_value(-1d0)
            case (4)
                flux%flux = constant_boundary_value(6d0/sqrt(3d0))
            end select
            patch_flux(i) = flux
        end do
        call assemble_diffusion(patch,1d0,0d0,'u',0d0,matrix,rhs,error, &
            neumann=patch_flux)
        call require(error == '', 'assemble 3D Neumann patch: '//error)
        call solve_diffusion_neumann(patch,matrix,rhs,solver,x,info,error)
        call require(error == '', 'solve 3D Neumann patch: '//error)
        call require(maxval(abs(x-[-1.5d0,-0.5d0,0.5d0,1.5d0])) &
            < 1d-10, 'recover 3D affine solution from face fluxes')
    end subroutine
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
        call require(index(error,'allocated') > 0, &
            'reject missing cell tensors')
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
        type(mesh) :: model, other
        type(csr_matrix) :: matrix
        type(dirichlet_condition) :: fixed(1), prescribed
        type(neumann_condition) :: natural(2), flux
        type(robin_condition) :: robins(1), relation
        type(test_value) :: varying
        type(constant_diffusion_data) :: conductivity, source
        type(constant_tensor_diffusion_data) :: tensor
        type(diffusion_report) :: report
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
        conductivity%value = 2d0
        source%value = 0d0
        call report_diffusion(model,source,x,'u',0d0, &
            [node(0,0,3),node(0,1,3),node(0,2,3),node(0,3,3)], &
            report,error,conductivity=conductivity,neumann=natural, &
            robin=robins,boundary_degree=4)
        call require(error == '', 'mixed diffusion report: '//error)
        call require(size(report%boundary_ids) == 9 .and. &
            abs(sum(report%boundary_fluxes(:3))-6d0) < 1d-10 .and. &
            abs(sum(report%boundary_fluxes(4:6))+4d0) < 1d-10 .and. &
            abs(sum(report%boundary_fluxes(7:9))+6d0) < 1d-10 .and. &
            abs(sum(report%reactions)-4d0) < 1d-10 .and. &
            abs(report%balance) < 1d-10, 'mixed boundary flux balance')
        do i = 1, size(report%weights)
            call require(maxval(abs(report%fluxes(:,i)-[-4d0,-6d0,0d0])) &
                < 1d-9, 'mixed physical flux samples')
        end do
        tensor%value = reshape([2d0,0d0,0d0,3d0],[2,2])
        call report_diffusion(model,source,x,'u',0d0,[integer ::], &
            report,error,tensor=tensor)
        call require(error == '', 'planar tensor report: '//error)
        do i = 1, size(report%weights)
            call require(maxval(abs(report%fluxes(:,i)-[-4d0,-9d0,0d0])) &
                < 1d-9, 'planar tensor physical flux')
        end do
        other = model
        other%cell_ids(findloc(other%cell_ids,100001_int64,dim=1)) = 0_int64
        natural(1)%target_ids = [0_int64,0_int64,100002_int64,100003_int64]
        call report_diffusion(other,source,x,'u',0d0,[integer ::], &
            report,error,conductivity=conductivity,neumann=natural, &
            robin=robins)
        call require(error == '' .and. size(report%boundary_ids) == 9, &
            'zero boundary ID and repeated targets')
        call require(count(report%boundary_ids == 0_int64) == 1, &
            'retain zero-valued boundary ID')
        natural(1)%target_ids = [999999_int64]
        call report_diffusion(other,source,x,'u',0d0,[integer ::], &
            report,error,conductivity=conductivity,neumann=natural)
        call require(len(error) > 0 .and. .not. allocated(report%fluxes), &
            'missing boundary target leaves report unallocated')
        call report_diffusion(model,source,x,'u',0d0,[1,1],report,error, &
            conductivity=conductivity)
        call require(index(error,'unique') > 0 .and. &
            .not. allocated(report%fluxes), 'reject duplicate reaction DOFs')
        call report_diffusion(model,source,x,'u',0d0,[0],report,error, &
            conductivity=conductivity)
        call require(index(error,'outside') > 0 .and. &
            .not. allocated(report%fluxes), 'reject invalid reaction DOF')
        call report_diffusion(model,source,x,'u',0d0,[integer ::], &
            report,error)
        call require(index(error,'exactly one') > 0 .and. &
            .not. allocated(report%fluxes), 'require conductivity model')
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
