! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program steady_diffusion
    !! Solve -Laplacian(u)=0 on a unit square with u=0 on the left,
    !! outward flux q=1 on the right, and insulated top and bottom.
    !! Write the nodal solution to a VTU file; the exact solution is u=x.
    use iso_fortran_env, only : real64, int64
    use linalg_sparse, only : csr_matrix
    use fem_kernel, only : mesh, nodal_field, cell_triangle, cell_line, &
        nodal_dof_map, dirichlet_condition, neumann_condition, &
        constant_boundary_value, collect_dirichlet_dofs, apply_dirichlet_dofs, &
        csr_gmres_solver, iterative_solver_info, vtu_writer
    use fem_physics, only : assemble_diffusion
    implicit none
    integer, parameter :: n = 4, nn = (n+1)**2, nc = 2*n*n+n
    type(mesh) :: model
    type(nodal_dof_map) :: map
    type(dirichlet_condition) :: prescribed, fixed(1)
    type(neumann_condition) :: flux, natural(1)
    type(csr_matrix) :: matrix, constrained
    type(csr_gmres_solver) :: solver
    type(iterative_solver_info) :: info
    type(nodal_field) :: fields(1)
    type(vtu_writer) :: writer
    integer, allocatable, dimension(:) :: dofs
    real(real64), allocatable, dimension(:) :: rhs, b, values, solution
    integer :: i, j, c, p, k, arg_status
    character(1024) :: filename
    character(:), allocatable :: error

    ! A mesh stores 3D coordinates even for a planar problem. Connectivity
    ! uses one-based positions in the node arrays, while node_ids and cell_ids
    ! are external identifiers used to select boundary targets.
    !
    ! This mesh has two counterclockwise triangles per grid square, plus line
    ! cells on the right boundary. The lines do not add volume contributions;
    ! they identify the edges on which the natural condition is integrated.
    allocate(model%coordinates(3,nn), model%node_ids(nn), model%cell_ids(nc), &
        model%cell_types(nc), model%offsets(nc+1), &
        model%connectivity(6*n*n+2*n))
    do j = 0, n
        do i = 0, n
            k = node(i,j)
            model%coordinates(:,k) = [real(i,real64)/n,real(j,real64)/n,0d0]
            model%node_ids(k) = int(k,int64)
        end do
    end do
    c = 0
    p = 1
    ! offsets(c) is the position of cell c's first connectivity entry. The
    ! extra final offset is one past the last entry in the complete array.
    do j = 0, n-1
        do i = 0, n-1
            c = c+1
            model%offsets(c) = p
            model%cell_types(c) = cell_triangle
            model%cell_ids(c) = int(c,int64)
            model%connectivity(p:p+2) = [node(i,j),node(i+1,j),node(i+1,j+1)]
            p = p+3
            c = c+1
            model%offsets(c) = p
            model%cell_types(c) = cell_triangle
            model%cell_ids(c) = int(c,int64)
            model%connectivity(p:p+2) = [node(i,j),node(i+1,j+1),node(i,j+1)]
            p = p+3
        end do
    end do
    do j = 0, n-1
        c = c+1
        model%offsets(c) = p
        model%cell_types(c) = cell_line
        model%cell_ids(c) = int(1000+j,int64)
        model%connectivity(p:p+1) = [node(n,j),node(n,j+1)]
        p = p+2
    end do
    model%offsets(nc+1) = p

    ! Prescribe u=0 at left-boundary node IDs. The field name and scalar
    ! component (default 1) must match those used for the assembled field.
    ! A constant_boundary_value can be replaced by a boundary_value extension
    ! to prescribe data varying with position or time.
    prescribed%field_name = 'u'
    allocate(prescribed%target_ids(n+1))
    do j = 0, n
        prescribed%target_ids(j+1) = int(node(0,j),int64)
    end do
    prescribed%value = constant_boundary_value(0d0)
    fixed(1) = prescribed

    ! For k=1, the diffusion convention is q=n dot grad(u), where n is the
    ! outward unit normal, so q=1 on the right
    ! produces u=x. Natural conditions select line-cell IDs, not node IDs.
    ! Unspecified edges have zero natural flux; no explicit line cells are
    ! needed for the insulated top and bottom in this example.
    flux%field_name = 'u'
    allocate(flux%target_ids(n))
    do j = 0, n-1
        flux%target_ids(j+1) = int(1000+j,int64)
    end do
    flux%flux = constant_boundary_value(1d0)
    natural(1) = flux

    ! Assemble the original sparse matrix and RHS for k=1 and source=0.
    ! Boundary values are evaluated at time 0. Essential conditions are
    ! applied separately so that the original system remains available,
    ! for example when computing reactions.
    call assemble_diffusion(model,1d0,0d0,'u',0d0,matrix,rhs,error, &
        neumann=natural)
    call check(error)

    ! Use one degree of freedom per node. Resolve prescribed node IDs to
    ! DOFs and values, then eliminate those DOFs in a separate system.
    call map%initialize(model,1,error)
    call check(error)
    call collect_dirichlet_dofs(model,map,'u',fixed,0d0,dofs,values,error)
    call check(error)
    call apply_dirichlet_dofs(matrix,rhs,dofs,values,constrained,b,error)
    call check(error)

    ! Solve the constrained CSR system with GMRES. The solver reports failure
    ! through error, and returns the solution in the same order as mesh nodes.
    solver%relative_tolerance = 1d-11
    call solver%solve(constrained,b,solution,info,error)
    call check(error)
    if (maxval(abs(solution-model%coordinates(1,:))) > 1d-8) then
        error stop 'Diffusion solution does not match the linear patch'
    end if

    ! Attach the solution as a named nodal scalar field and export it with
    ! the mesh. The optional first command-line argument selects the path;
    ! otherwise the file is written in the current working directory.
    fields(1)%name = 'u'
    fields(1)%values = solution
    filename = 'steady_diffusion.vtu'
    if (command_argument_count() > 0) then
        call get_command_argument(1,filename,status=arg_status)
        if (arg_status /= 0 .or. len_trim(filename) == 0) then
            error stop 'Invalid output file argument'
        end if
    end if
    call writer%write(trim(filename),model,error,fields)
    call check(error)
    write(*,'(a,a)') 'Wrote ',trim(filename)
contains
! ------------------------------------------------------------------------------
    integer function node(i,j) result(index)
        !! Convert zero-based grid coordinates to the mesh node index.
        integer, intent(in) :: i
            !! Horizontal grid index, 0 to n.
        integer, intent(in) :: j
            !! Vertical grid index, 0 to n.
        index = j*(n+1)+i+1
    end function
! ------------------------------------------------------------------------------
    subroutine check(message)
        !! Stop with the reported diagnostic if an operation failed.
        character(*), intent(in) :: message
            !! Empty on success, otherwise the operation's error.
        if (len(message) /= 0) error stop message
    end subroutine
end program
