! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program joule_heating
    !! Solve steady electrical conduction, then transient thermal diffusion.
    use iso_fortran_env, only : real64, int64
    use diffeq, only : bdf
    use linalg_sparse, only : csr_matrix, matmul
    use fem_kernel, only : mesh, nodal_field, cell_quadrilateral, &
        constraint_manager, csr_gmres_solver, iterative_solver_info, vtu_writer
    use fem_physics, only : electrical_conduction_problem, &
        assemble_electrical_conduction, compute_joule_heating, &
        thermal_problem, solve_transient_thermal, constant_diffusion_data, &
        cell_diffusion_data
    implicit none
    type(mesh) :: model
    type(electrical_conduction_problem) :: electrical
    type(thermal_problem) :: thermal
    type(cell_diffusion_data) :: joule_source
    type(constraint_manager) :: voltage_constraints, temperature_constraints
    type(csr_gmres_solver) :: linear_solver
    type(iterative_solver_info) :: linear_info
    type(bdf) :: thermal_solver
    type(csr_matrix) :: matrix, reduced_matrix
    type(nodal_field) :: fields(2)
    type(vtu_writer) :: writer
    integer, parameter :: voltage_slaves(6) = [1,3,4,6,7,9]
    integer, parameter :: temperature_slaves(8) = [1,2,3,4,6,7,8,9]
    real(real64), parameter :: voltage_values(6) = [0d0,1d0,0d0, &
        1d0,0d0,1d0]
    real(real64), allocatable :: rhs(:), reduced_rhs(:), offset(:), &
        coordinates(:), potential(:), output_times(:), temperatures(:,:)
    real(real64) :: initial(9)
    character(1024) :: filename
    character(:), allocatable :: error
    integer :: arg_status

    call create_mesh(model)
    electrical%model = model
    electrical%field_name = 'potential'
    allocate(electrical%conductivity, &
        source=constant_diffusion_data(2d0))
    allocate(electrical%source,source=constant_diffusion_data(0d0))
    call assemble_electrical_conduction(electrical,0d0,matrix,rhs,error)
    call check(error)

    call voltage_constraints%initialize_relations(9,voltage_slaves, &
        voltage_values,[1,1,1,1,1,1,1],[integer ::],[real(real64) ::],error)
    call check(error)
    allocate(coordinates(voltage_constraints%free_size()))
    coordinates = 0d0
    call voltage_constraints%expand(coordinates,offset,error)
    call check(error)
    call voltage_constraints%reduce_matrix(matrix,reduced_matrix,error)
    call check(error)
    call voltage_constraints%reduce_vector(rhs-matmul(matrix,offset), &
        reduced_rhs,error)
    call check(error)
    linear_solver%relative_tolerance = 1d-12
    call linear_solver%solve(reduced_matrix,reduced_rhs,coordinates, &
        linear_info,error)
    call check(error)
    call voltage_constraints%expand(coordinates,potential,error)
    call check(error)
    if (maxval(abs(potential-model%coordinates(1,:))) > 1d-10) &
        error stop 'Electrical solution does not match the linear potential'

    call compute_joule_heating(electrical,potential,0d0,joule_source,error)
    call check(error)
    if (maxval(abs(joule_source%values-2d0)) > 1d-10) &
        error stop 'Joule source does not match the expected cell average'

    thermal%model = model
    thermal%field_name = 'temperature'
    allocate(thermal%capacity,source=constant_diffusion_data(1d0))
    allocate(thermal%conductivity,source=constant_diffusion_data(1d0))
    allocate(thermal%source,source=joule_source)
    call temperature_constraints%initialize_relations(9, &
        temperature_slaves,spread(293.15d0,1,8), &
        [1,1,1,1,1,1,1,1,1],[integer ::],[real(real64) ::],error)
    call check(error)
    initial = 293.15d0
    call thermal_solver%set_absolute_tolerance(1d-10)
    call thermal_solver%set_relative_tolerance(1d-9)
    call solve_transient_thermal(thermal,temperature_constraints, &
        [0d0,0.01d0,0.05d0,0.1d0],initial,thermal_solver,output_times, &
        temperatures,error)
    call check(error)
    if (temperatures(5,size(temperatures,2)) <= initial(5)) &
        error stop 'Joule heating did not increase the interior temperature'

    fields(1)%name = 'potential'
    fields(1)%values = potential
    fields(2)%name = 'temperature'
    fields(2)%values = temperatures(:,size(temperatures,2))
    filename = 'joule_heating.vtu'
    if (command_argument_count() > 0) then
        call get_command_argument(1,filename,status=arg_status)
        if (arg_status /= 0 .or. len_trim(filename) == 0) &
            error stop 'Invalid output file argument'
    end if
    call writer%write(trim(filename),model,error,fields)
    call check(error)
    write(*,'(a,a)') 'Wrote ',trim(filename)
contains
! ------------------------------------------------------------------------------
    subroutine create_mesh(model)
        !! Create a 2-by-2 unit-square mesh of bilinear quadrilaterals.
        type(mesh), intent(out) :: model
            !! Mesh initialized on success.
        integer :: i, j, node, cell, first

        allocate(model%coordinates(3,9),model%node_ids(9), &
            model%cell_ids(4),model%cell_types(4),model%offsets(5), &
            model%connectivity(16))
        do j = 0, 2
            do i = 0, 2
                node = 1+i+3*j
                model%coordinates(:,node) = [real(i,real64)/2d0, &
                    real(j,real64)/2d0,0d0]
                model%node_ids(node) = int(node,int64)
            end do
        end do
        cell = 0
        first = 1
        do j = 0, 1
            do i = 0, 1
                cell = cell+1
                model%cell_ids(cell) = int(100+cell,int64)
                model%cell_types(cell) = cell_quadrilateral
                model%offsets(cell) = first
                node = 1+i+3*j
                model%connectivity(first:first+3) = &
                    [node,node+1,node+4,node+3]
                first = first+4
            end do
        end do
        model%offsets(5) = first
    end subroutine
! ------------------------------------------------------------------------------
    subroutine check(message)
        !! Stop with the reported diagnostic if an operation fails.
        character(*), intent(in) :: message
            !! Empty on success, otherwise a diagnostic.

        if (len(message) /= 0) error stop message
    end subroutine
end program
