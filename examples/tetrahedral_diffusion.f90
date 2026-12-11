! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program tetrahedral_diffusion
    !! Solve an anisotropic pure-Neumann problem on a tetrahedron.
    use iso_fortran_env, only : real64, int64
    use linalg_sparse, only : csr_matrix
    use fem_kernel, only : mesh, nodal_field, cell_tetrahedron, cell_triangle, &
        neumann_condition, constant_boundary_value, csr_gmres_solver, &
        iterative_solver_info, vtu_writer
    use fem_physics, only : constant_tensor_diffusion_data_3d, &
        constant_diffusion_data, assemble_diffusion_with_tensor_3d, &
        solve_diffusion_neumann
    implicit none
    type(mesh) :: model
    type(constant_tensor_diffusion_data_3d) :: conductivity
    type(constant_diffusion_data) :: source
    type(neumann_condition) :: flux, natural(4)
    type(csr_matrix) :: matrix
    type(csr_gmres_solver) :: solver
    type(iterative_solver_info) :: info
    type(nodal_field) :: fields(1)
    type(vtu_writer) :: writer
    real(real64), allocatable :: rhs(:), solution(:)
    real(real64) :: fluxes(4)
    character(1024) :: filename
    character(:), allocatable :: error
    integer :: i, arg_status

    ! Connectivity holds one-based positions in the node arrays. The first
    ! cell is a positively oriented tetrahedron; the remaining cells describe
    ! its four triangular faces. Their external IDs select natural loads.
    model%coordinates = reshape([0d0,0d0,0d0, 1d0,0d0,0d0, &
        0d0,1d0,0d0, 0d0,0d0,1d0],[3,4])
    model%node_ids = [10_int64,20_int64,30_int64,40_int64]
    model%cell_ids = [1_int64,101_int64,102_int64,103_int64,104_int64]
    model%cell_types = [cell_tetrahedron,cell_triangle,cell_triangle, &
        cell_triangle,cell_triangle]
    model%offsets = [1,5,8,11,14,17]
    model%connectivity = [1,2,3,4, 1,2,3, 1,4,2, 1,3,4, 2,3,4]

    ! For u=x+2*y+3*z, K*grad(u)=(2,6,12). The flux convention is
    ! q=n dot (K*grad(u)); the last face has unit normal (1,1,1)/sqrt(3).
    ! These four fluxes balance, making the pure-Neumann problem compatible.
    conductivity%value = reshape([2d0,0d0,0d0, 0d0,3d0,0d0, &
        0d0,0d0,4d0],[3,3])
    source%value = 0d0
    fluxes = [-12d0,-6d0,-2d0,20d0/sqrt(3d0)]
    flux%field_name = 'u'
    do i = 1, 4
        flux%target_ids = [int(100+i,int64)]
        flux%flux = constant_boundary_value(fluxes(i))
        natural(i) = flux
    end do
    call assemble_diffusion_with_tensor_3d(model,conductivity,source,'u', &
        0d0,matrix,rhs,error,neumann=natural)
    call check(error)

    ! A pure-Neumann matrix has a constant nullspace. The gauge routine checks
    ! compatibility, temporarily fixes one node, and shifts the result to
    ! zero volume-weighted mean. Explicit node/value gauges are also possible.
    solver%relative_tolerance = 1d-12
    solver%absolute_tolerance = 1d-13
    call solve_diffusion_neumann(model,matrix,rhs,solver,solution,info,error)
    call check(error)
    if (maxval(abs(solution-[-1.5d0,-0.5d0,0.5d0,1.5d0])) > 1d-9) then
        error stop 'Tetrahedral diffusion solution is incorrect'
    end if

    ! Export the nodal solution for visualization. The optional argument
    ! selects the output path; the writer replaces an existing file there.
    fields(1)%name = 'u'
    fields(1)%values = solution
    filename = 'tetrahedral_diffusion.vtu'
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
