! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program piecewise_diffusion
    !! Solve a two-material steady diffusion problem and export the result.
    !! The unit-height domain spans x=0 to x=2. Conductivity is 1 on the
    !! left half and 2 on the right, with u=0 and u=1 at the ends. The exact
    !! solution has u=2/3 at the interface and zero flux through y=0 and y=1.
    use iso_fortran_env, only : real64, int64
    use linalg_sparse, only : csr_matrix
    use fem_kernel, only : mesh, nodal_field, cell_triangle, nodal_dof_map, &
        dirichlet_condition, constant_boundary_value, collect_dirichlet_dofs, &
        apply_dirichlet_dofs, csr_gmres_solver, iterative_solver_info, &
        vtu_writer
    use fem_physics, only : assemble_diffusion_with_fields, &
        cell_diffusion_data, constant_diffusion_data
    implicit none
    type(mesh) :: model
    type(cell_diffusion_data) :: conductivity
    type(constant_diffusion_data) :: source
    type(dirichlet_condition) :: prescribed, conditions(2)
    type(nodal_dof_map) :: map
    type(csr_matrix) :: matrix, constrained
    type(csr_gmres_solver) :: solver
    type(iterative_solver_info) :: info
    type(nodal_field) :: fields(1)
    type(vtu_writer) :: writer
    integer, allocatable, dimension(:) :: dofs
    real(real64), allocatable, dimension(:) :: rhs, values, b, solution
    character(1024) :: filename
    character(:), allocatable :: error
    integer :: arg_status

    ! Node IDs are external identifiers used by boundary conditions.
    ! Connectivity instead contains one-based indices into the node arrays.
    ! Each pair of counterclockwise triangles covers one material region.
    model%coordinates = reshape([ &
        0d0,0d0,0d0, 1d0,0d0,0d0, 2d0,0d0,0d0, &
        0d0,1d0,0d0, 1d0,1d0,0d0, 2d0,1d0,0d0], [3,6])
    model%node_ids = [10_int64,20_int64,30_int64, &
        40_int64,50_int64,60_int64]
    model%cell_ids = [101_int64,102_int64,201_int64,202_int64]
    model%cell_types = [cell_triangle,cell_triangle,cell_triangle,cell_triangle]
    model%offsets = [1,4,7,10,13]
    model%connectivity = [1,2,5, 1,5,4, 2,3,6, 2,6,5]

    ! Per-cell data uses mesh cell ARRAY ORDER, not external cell IDs. The
    ! first two triangles use k=1; the last two use k=2. This also works
    ! when boundary cells are interleaved: their positions still count.
    ! A constant field can be combined with a per-cell or custom field.
    conductivity%values = [1d0,1d0,2d0,2d0]
    source%value = 0d0

    ! Prescribe values by node ID. Populate scalar descriptions first, then
    ! copy them into the condition array passed to the kernel.
    prescribed%field_name = 'u'
    prescribed%target_ids = [10_int64,40_int64]
    prescribed%value = constant_boundary_value(0d0)
    conditions(1) = prescribed
    prescribed%target_ids = [30_int64,60_int64]
    prescribed%value = constant_boundary_value(1d0)
    conditions(2) = prescribed

    ! The volume data are evaluated at triangle quadrature points at time 0.
    ! No line cells or natural conditions are needed: unspecified boundaries
    ! have zero natural flux. Assembly leaves Dirichlet enforcement separate.
    call assemble_diffusion_with_fields(model,conductivity,source,'u',0d0, &
        matrix,rhs,error)
    call check(error)
    call map%initialize(model,1,error)
    call check(error)
    call collect_dirichlet_dofs(model,map,'u',conditions,0d0,dofs,values,error)
    call check(error)
    call apply_dirichlet_dofs(matrix,rhs,dofs,values,constrained,b,error)
    call check(error)

    ! Solve the constrained system. Its two interface nodes remain free, so
    ! the check verifies the material jump rather than just prescribed values.
    solver%relative_tolerance = 1d-12
    call solver%solve(constrained,b,solution,info,error)
    call check(error)
    if (maxval(abs(solution-[0d0,2d0/3d0,1d0,0d0,2d0/3d0,1d0])) > &
        1d-9) error stop 'Piecewise diffusion solution is incorrect'

    ! Export the scalar nodal solution as a named VTU field. An optional
    ! command-line argument overrides the default file in the current folder.
    fields(1)%name = 'u'
    fields(1)%values = solution
    filename = 'piecewise_diffusion.vtu'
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
