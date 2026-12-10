! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program neumann_tensor_diffusion
    !! Solve anisotropic pure-Neumann diffusion on the unit square.
    !! The compatible boundary fluxes admit u=x+2*y plus any constant.
    !! The default gauge selects the solution with zero area-weighted mean.
    use iso_fortran_env, only : real64, int64
    use linalg_sparse, only : csr_matrix
    use fem_kernel, only : mesh, nodal_field, cell_triangle, cell_line, &
        neumann_condition, constant_boundary_value, csr_gmres_solver, &
        iterative_solver_info, vtu_writer
    use fem_physics, only : constant_tensor_diffusion_data, &
        constant_diffusion_data, assemble_diffusion_with_tensor, &
        solve_diffusion_neumann
    implicit none
    type(mesh) :: model
    type(constant_tensor_diffusion_data) :: conductivity
    type(constant_diffusion_data) :: source
    type(neumann_condition) :: flux, natural(4)
    type(csr_matrix) :: matrix
    type(csr_gmres_solver) :: solver
    type(iterative_solver_info) :: info
    type(nodal_field) :: fields(1)
    type(vtu_writer) :: writer
    real(real64), allocatable, dimension(:) :: rhs, solution
    real(real64) :: fluxes(4)
    character(1024) :: filename
    character(:), allocatable :: error
    integer :: i, arg_status

    ! Connectivity uses one-based positions in the node arrays. The final
    ! four cells are the bottom, right, top and left boundary edges. Their
    ! external IDs select where each natural condition is integrated.
    model%coordinates = reshape([0d0,0d0,0d0, 1d0,0d0,0d0, &
        0d0,1d0,0d0, 1d0,1d0,0d0],[3,4])
    model%node_ids = [10_int64,20_int64,30_int64,40_int64]
    model%cell_ids = [1_int64,2_int64,101_int64,102_int64,103_int64,104_int64]
    model%cell_types = [cell_triangle,cell_triangle, &
        cell_line,cell_line,cell_line,cell_line]
    model%offsets = [1,4,7,9,11,13,15]
    model%connectivity = [1,2,4, 1,4,3, 1,2, 2,4, 3,4, 1,3]

    ! K is specified in global XY coordinates. For the gradient (1,2),
    ! K*grad(u)=(2,6), and q=n dot (K*grad(u)) gives the four fluxes below.
    ! Opposite sides balance, as required for a pure-Neumann problem.
    conductivity%value = reshape([2d0,0d0,0d0,3d0],[2,2])
    source%value = 0d0
    fluxes = [-6d0,2d0,6d0,-2d0]
    flux%field_name = 'u'
    do i = 1, 4
        flux%target_ids = [int(100+i,int64)]
        flux%flux = constant_boundary_value(fluxes(i))
        natural(i) = flux
    end do
    call assemble_diffusion_with_tensor(model,conductivity,source,'u',0d0, &
        matrix,rhs,error,neumann=natural)
    call check(error)

    ! A pure-Neumann matrix has a constant nullspace. This routine verifies
    ! load compatibility, temporarily pins a node for the linear solve, and
    ! then shifts the solution to zero integral mean. To select a different
    ! gauge, pass gauge_node_ids and gauge_values instead.
    solver%relative_tolerance = 1d-12
    solver%absolute_tolerance = 1d-13
    call solve_diffusion_neumann(model,matrix,rhs,solver,solution,info,error)
    call check(error)
    if (maxval(abs(solution-[-1.5d0,-0.5d0,0.5d0,1.5d0])) > 1d-9) then
        error stop 'Neumann diffusion solution is incorrect'
    end if

    ! Export the nodal solution; an optional command-line argument supplies
    ! the VTU path. Otherwise the file is written in the current directory.
    fields(1)%name = 'u'
    fields(1)%values = solution
    filename = 'neumann_tensor_diffusion.vtu'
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
    subroutine check(message)
        !! Stop with the reported diagnostic if an operation failed.
        character(*), intent(in) :: message
            !! Empty on success, otherwise the operation's error.
        if (len(message) /= 0) error stop message
    end subroutine
end program
