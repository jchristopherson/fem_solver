! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module diffusion_test_values
    !! Test boundary data for spatial, temporal and quadratic fields.
    use iso_fortran_env, only : real64
    use fem_kernel, only : boundary_value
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
    use fem_physics, only : assemble_diffusion
    use diffusion_test_values, only : test_value
    implicit none
    real(real64) :: coarse, fine

    call test_element_and_errors()
    call test_mixed_patch()
    coarse = manufactured_error(4)
    fine = manufactured_error(8)
    call require(coarse > 0d0 .and. fine > 0d0 .and. coarse/fine > 3.8d0, &
        'quadratic manufactured solution converges at second order')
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
    real(real64) function manufactured_error(n) result(err)
        !! Compute the quadrature L2 error for a quadratic exact solution.
        integer, intent(in) :: n
            !! Number of subdivisions per side.
        type(mesh) :: model
        type(csr_matrix) :: matrix
        type(dirichlet_condition) :: fixed(1), prescribed
        type(test_value) :: varying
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
        call assemble_diffusion(model,1d0,2d0,'u',0d0,matrix,rhs,error)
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
