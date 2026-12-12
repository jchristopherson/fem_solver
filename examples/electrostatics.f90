! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program electrostatics
    !! Solve a two-dimensional dielectric potential problem and write results.
    use iso_fortran_env, only : real64, int64
    use fem_kernel, only : mesh, nodal_field, cell_quadrilateral, &
        constraint_manager, csr_gmres_solver, iterative_solver_info, &
        vtu_writer
    use fem_physics, only : electrostatic_problem, &
        electrostatic_field_report, &
        constant_diffusion_data
    use fem_application, only : solve_electrostatics
    implicit none
    type(electrostatic_problem) :: problem
    type(constraint_manager) :: constraints
    type(csr_gmres_solver) :: solver
    type(iterative_solver_info) :: info
    type(nodal_field) :: fields(1)
    type(electrostatic_field_report) :: field_report
    type(vtu_writer) :: writer
    real(real64), allocatable :: potential(:)
    character(:), allocatable :: error
    character(1024) :: filename
    integer :: arg_status

    call create_mesh(problem%model)
    problem%field_name = 'potential'
    allocate(problem%permittivity, &
        source=constant_diffusion_data(8.8541878128d-12))
    allocate(problem%charge_density, &
        source=constant_diffusion_data(0d0))
    call constraints%initialize_relations(6,[1,4,3,6],[0d0,0d0,1d0, &
        1d0],[1,1,1,1,1],[integer ::],[real(real64) ::],error)
    call check(error)
    solver%relative_tolerance = 1d-12
    call solve_electrostatics(problem,constraints,solver,0d0,potential, &
        field_report,info,error)
    call check(error)

    fields(1)%name = 'potential'
    fields(1)%values = potential
    filename = 'electrostatics.vtu'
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
    subroutine create_mesh(model)
        !! Create two bilinear elements over a unit-square dielectric.
        type(mesh), intent(out) :: model
            !! Initialized mesh on return.

        model%coordinates = reshape([0d0,0d0,0d0, 0.5d0,0d0,0d0, &
            1d0,0d0,0d0, 0d0,1d0,0d0, 0.5d0,1d0,0d0, 1d0,1d0,0d0], &
            [3,6])
        model%node_ids = [1_int64,2_int64,3_int64,4_int64,5_int64,6_int64]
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
