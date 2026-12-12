! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program quadratic_hexahedral_diffusion
    !! Solve a quadratic manufactured thermal problem on the unit cube.
    use iso_fortran_env, only : real64, int64
    use fem_kernel, only : nodal_field, cell_hexahedron20, &
        cell_quadrilateral8, reference_element, create_element, &
        neumann_condition, constant_boundary_value, csr_gmres_solver, &
        iterative_solver_info, vtu_writer
    use fem_physics, only : thermal_problem, diffusion_report, &
        constant_diffusion_data
    use fem_application, only : solve_steady_thermal
    implicit none
    type(thermal_problem) :: problem
    type(neumann_condition) :: flux, natural(1)
    type(csr_gmres_solver) :: solver
    type(iterative_solver_info) :: info
    type(diffusion_report) :: report
    type(nodal_field) :: fields(1)
    type(vtu_writer) :: writer
    class(reference_element), allocatable :: element
    real(real64), allocatable :: reference(:,:), solution(:)
    character(1024) :: filename
    character(:), allocatable :: error
    integer :: i, arg_status

    ! The kernel supplies the 20 reference nodes in VTK connectivity order.
    ! Mapping [-1,1]^3 to [0,1]^3 gives an affine unit-cube element.
    call create_element(cell_hexahedron20,element,error)
    call check(error)
    call element%reference_nodes(reference)
    problem%model%coordinates = (reference+1d0)/2d0
    problem%model%node_ids = [(int(i,int64),i=1,20)]

    ! The first cell is the solid. The second is its x=1 face: four
    ! corners followed by the corresponding edge midpoints in face order.
    ! External cell ID 101 is used below to assign the natural boundary data.
    problem%model%cell_ids = [1_int64,101_int64]
    problem%model%cell_types = [cell_hexahedron20,cell_quadrilateral8]
    problem%model%offsets = [1,21,29]
    problem%model%connectivity = [(i,i=1,20),2,3,7,6,10,19,14,18]

    ! For k=1 and T=x^2, -div(k grad(T))=-2. The natural quantity
    ! q=n dot grad(T) is 2 on x=1 and zero on all other faces. Its integral
    ! balances the volume source, as required for a pure-Neumann problem.
    problem%field_name = 'temperature'
    allocate(problem%conductivity, &
        source=constant_diffusion_data(1d0))
    allocate(problem%source,source=constant_diffusion_data(-2d0))
    flux%field_name = 'temperature'
    flux%target_ids = [101_int64]
    flux%flux = constant_boundary_value(2d0)
    natural(1) = flux

    ! The default gauge removes the constant nullspace by selecting zero
    ! volume mean. The exact mean of x^2 on the unit cube is 1/3.
    solver%relative_tolerance = 1d-12
    solver%absolute_tolerance = 1d-13
    solver%max_matvecs = 2000
    call solve_steady_thermal(problem,solver,0d0,solution,report,info,error, &
        neumann=natural)
    call check(error)
    if (maxval(abs(solution-problem%model%coordinates(1,:)**2+1d0/3d0)) &
        > 1d-9) &
        error stop 'Quadratic hexahedral thermal solution is incorrect'
    if (maxval(abs(report%fluxes(1,:)+ &
        2d0*report%positions(1,:))) > 1d-9) &
        error stop 'Quadratic hexahedral heat flux is incorrect'

    ! Save the solution as VTU. A command-line argument overrides the
    ! default path; the writer replaces an existing file at that path.
    fields(1)%name = 'temperature'
    fields(1)%values = solution
    filename = 'quadratic_hexahedral_diffusion.vtu'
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
    subroutine check(message)
        !! Stop with the reported diagnostic if an operation failed.
        character(*), intent(in) :: message
            !! Empty on success, otherwise the operation's error.
        if (len(message) /= 0) error stop message
    end subroutine
end program
