! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program steady_thermal
    !! Solve a standalone steady thermal-conduction plate.
    use iso_fortran_env, only : real64, int64
    use linalg_sparse, only : csr_matrix, matmul
    use fem_kernel, only : mesh, nodal_field, cell_quadrilateral, &
        constraint_manager, csr_gmres_solver, iterative_solver_info, vtu_writer
    use fem_physics, only : thermal_problem, assemble_thermal_conduction, &
        constant_diffusion_data
    implicit none
    type(thermal_problem) :: problem
    type(constraint_manager) :: constraints
    type(csr_gmres_solver) :: solver
    type(iterative_solver_info) :: info
    type(csr_matrix) :: matrix, reduced_matrix
    type(nodal_field) :: fields(1)
    type(vtu_writer) :: writer
    real(real64), parameter :: fixed_values(4) = [0d0,1d0,0d0,1d0]
    real(real64), allocatable :: rhs(:), offset(:), reduced_rhs(:), &
        coordinates(:), temperature(:)
    character(1024) :: filename
    character(:), allocatable :: error
    integer :: arg_status, i

    call create_problem_mesh(problem%model)
    problem%field_name = 'temperature'
    allocate(problem%conductivity, &
        source=constant_diffusion_data(10d0))
    allocate(problem%source,source=constant_diffusion_data(0d0))
    call assemble_thermal_conduction(problem,0d0,matrix,rhs,error)
    call check(error)

    call constraints%initialize_relations(6,[1,3,4,6],fixed_values, &
        [1,1,1,1,1],[integer ::],[real(real64) ::],error)
    call check(error)
    allocate(coordinates(constraints%free_size()))
    coordinates = 0d0
    call constraints%expand(coordinates,offset,error)
    call check(error)
    call constraints%reduce_matrix(matrix,reduced_matrix,error)
    call check(error)
    call constraints%reduce_vector(rhs-matmul(matrix,offset), &
        reduced_rhs,error)
    call check(error)
    solver%relative_tolerance = 1d-12
    call solver%solve(reduced_matrix,reduced_rhs,coordinates,info,error)
    call check(error)
    call constraints%expand(coordinates,temperature,error)
    call check(error)
    if (maxval(abs(temperature-problem%model%coordinates(1,:))) > 1d-10) &
        error stop 'Thermal solution does not match the linear temperature'

    fields(1)%name = 'temperature'
    fields(1)%values = temperature
    filename = 'steady_thermal.vtu'
    if (command_argument_count() > 0) then
        call get_command_argument(1,filename,status=arg_status)
        if (arg_status /= 0 .or. len_trim(filename) == 0) &
            error stop 'Invalid output file argument'
    end if
    call writer%write(trim(filename),problem%model,error,fields)
    call check(error)
    write(*,'(a,a)') 'Wrote ',trim(filename)
contains
! ------------------------------------------------------------------------------
    subroutine create_problem_mesh(model)
        !! Create two bilinear elements over a unit-square plate.
        type(mesh), intent(out) :: model
            !! Mesh initialized on success.

        model%coordinates = reshape([0d0,0d0,0d0, 0.5d0,0d0,0d0, &
            1d0,0d0,0d0, 0d0,1d0,0d0, 0.5d0,1d0,0d0, &
            1d0,1d0,0d0],[3,6])
        model%node_ids = [(int(i,int64),i=1,6)]
        model%cell_ids = [101_int64,102_int64]
        model%cell_types = [cell_quadrilateral,cell_quadrilateral]
        model%offsets = [1,5,9]
        model%connectivity = [1,2,5,4,2,3,6,5]
    end subroutine
! ------------------------------------------------------------------------------
    subroutine check(message)
        !! Stop with the reported diagnostic if an operation fails.
        character(*), intent(in) :: message
            !! Empty on success, otherwise a diagnostic.

        if (len(message) /= 0) error stop message
    end subroutine
end program
