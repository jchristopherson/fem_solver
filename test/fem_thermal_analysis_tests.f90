! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program fem_thermal_analysis_tests
    !! Verify steady thermal workflows for quadratic 3D solid conduction.
    use iso_fortran_env, only : real64, int64
    use fem_application, only : solve_steady_thermal, write_thermal_vtu, &
        report_thermal_state
    use fem_kernel, only : mesh, constraint_manager, csr_gmres_solver, &
        iterative_solver_info, cell_hexahedron20, cell_quadrilateral8, &
        reference_element, create_element, neumann_condition, robin_condition, &
        constant_boundary_value
    use fem_physics, only : thermal_problem, diffusion_report, &
        constant_diffusion_data
    implicit none

    call test_dirichlet_solid()
    call test_pure_neumann_solid()
    call test_robin_without_constraints()
contains
! ------------------------------------------------------------------------------
    subroutine test_dirichlet_solid()
        !! Check a linear 3D temperature and recovered physical heat flux.
        type(thermal_problem) :: problem
        type(constraint_manager) :: constraints
        type(csr_gmres_solver) :: solver
        type(iterative_solver_info) :: info
        type(diffusion_report) :: report
        type(diffusion_report) :: recovered
        real(real64), allocatable :: temperature(:)
        integer, allocatable :: fixed_dofs(:)
        character(:), allocatable :: error

        call make_problem(problem,0d0,2d0)
        call initialize_end_constraints(problem%model,constraints,fixed_dofs, &
            error)
        call require(error == '', 'initialize solid temperature constraints: '&
            //error)
        solver%relative_tolerance = 1d-12
        call solve_steady_thermal(problem,solver,0d0,temperature,report,info, &
            error,constraints=constraints,fixed_dofs=fixed_dofs)
        call require(error == '', 'solve steady solid thermal problem: '//error)
        call require(maxval(abs(temperature-problem%model%coordinates(1,:))) &
            < 1d-10, 'linear temperature field is reproduced on H20 solid')
        call require(size(report%weights) > 0 .and. &
            abs(sum(report%weights)-1d0) < 1d-12, &
            'thermal report contains correctly weighted volume samples')
        call require(maxval(abs(report%fluxes(1,:)+2d0)) < 1d-10 .and. &
            maxval(abs(report%fluxes(2:3,:))) < 1d-10, &
            'thermal report returns physical heat flux -k*grad(T)')
        call require(size(report%reaction_node_ids) == size(fixed_dofs), &
            'thermal report includes requested prescribed-temperature reactions')
        call report_thermal_state( &
            problem, &
            temperature, &
            0d0, &
            recovered, &
            error &
        )
        call require(error == '', 'recover thermal state: '//error)
        call write_thermal_vtu( &
            'thermal-post-test.vtu', &
            problem%model, &
            temperature, &
            recovered, &
            error &
        )
        call require(error == '', 'write thermal output: '//error)
        call check_output_array('PointData','heat_flux_x',spread(-2d0,1,20))
        call check_output_array('CellData','heat_flux_magnitude',[2d0,0d0])
        call check_output_array('CellData','recovered_field_valid',[1d0,0d0])
        deallocate(problem%source)
        call report_thermal_state( &
            problem, &
            temperature, &
            0d0, &
            recovered, &
            error &
        )
        call require(len(error) > 0, 'reject missing thermal source')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine check_output_array(section, name, expected)
        !! Check a scalar output array in the selected VTU section.
        character(*), intent(in) :: section
            !! PointData or CellData XML section.
        character(*), intent(in) :: name
            !! Scalar field name.
        real(real64), intent(in), dimension(:) :: expected
            !! Expected entries in file order.
        character(1024) :: line
        integer :: u, status, i
        real(real64) :: value
        logical :: inside, found

        open(newunit=u,file='thermal-post-test.vtu', &
            status='old',iostat=status)
        call require(status == 0, 'open thermal output')
        inside = .false.
        found = .false.
        do
            read(u,'(a)',iostat=status) line
            if (status /= 0) exit
            if (index(line,'<'//section//'>') /= 0) inside = .true.
            if (index(line,'</'//section//'>') /= 0) inside = .false.
            if (inside .and. index(line,'Name="'//name//'"') /= 0) then
                found = .true.
                exit
            end if
        end do
        call require(found, 'find output array '//name)
        do i = 1, size(expected)
            read(u,*,iostat=status) value
            call require(status == 0, 'read output array '//name)
            call require(abs(value-expected(i)) < 1d-9, &
                'compare output array '//name)
        end do
        close(u)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_pure_neumann_solid()
        !! Check compatible source/flux data and the default mean-zero gauge.
        type(thermal_problem) :: problem
        type(neumann_condition) :: flux, natural(1)
        type(csr_gmres_solver) :: solver
        type(iterative_solver_info) :: info
        type(diffusion_report) :: report
        real(real64), allocatable :: temperature(:)
        character(:), allocatable :: error

        call make_problem(problem,-2d0,1d0)
        flux%field_name = 'temperature'
        flux%target_ids = [101_int64]
        flux%flux = constant_boundary_value(2d0)
        natural(1) = flux
        solver%relative_tolerance = 1d-12
        call solve_steady_thermal(problem,solver,0d0,temperature,report,info, &
            error,neumann=natural)
        call require(error == '', 'solve pure-Neumann solid thermal problem: '&
            //error)
        call require(maxval(abs(temperature- &
            problem%model%coordinates(1,:)**2+1d0/3d0)) < 1d-9, &
            'pure-Neumann thermal solve applies the zero-mean gauge')
        call require(maxval(abs(report%fluxes(1,:)+ &
            2d0*report%positions(1,:))) < 1d-9 .and. &
            maxval(abs(report%fluxes(2:3,:))) < 1d-9, &
            'pure-Neumann solve reports the manufactured physical heat flux')
        call require(abs(sum(report%weights)-1d0) < 1d-12, &
            'pure-Neumann report integrates the unit solid volume')

        call solve_steady_thermal(problem,solver,0d0,temperature,report,info, &
            error,neumann=natural,gauge_node_ids=[1_int64], &
            gauge_values=[0d0])
        call require(error == '', 'solve with prescribed Neumann gauge: '//error)
        call require(maxval(abs(temperature- &
            problem%model%coordinates(1,:)**2)) < 1d-9, &
            'user-selected gauge fixes the temperature datum')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_robin_without_constraints()
        !! Solve a convection-boundary system without prescribed temperatures.
        type(thermal_problem) :: problem
        type(robin_condition) :: robin, natural(1)
        type(csr_gmres_solver) :: solver
        type(iterative_solver_info) :: info
        type(diffusion_report) :: report
        real(real64), allocatable :: temperature(:)
        character(:), allocatable :: error

        call make_problem(problem,0d0,1d0)
        robin%field_name = 'temperature'
        robin%target_ids = [101_int64]
        allocate(robin%a,source=constant_boundary_value(1d0))
        allocate(robin%b,source=constant_boundary_value(1d0))
        allocate(robin%g,source=constant_boundary_value(10d0))
        natural(1) = robin
        call solve_steady_thermal(problem,solver,0d0,temperature,report,info, &
            error,robin=natural)
        call require(error == '', 'solve unconstrained Robin thermal system: '&
            //error)
        call require(maxval(abs(temperature-10d0)) < 1d-10, &
            'Robin boundary data determines the absolute temperature')
        call require(maxval(abs(report%fluxes)) < 1d-10, &
            'constant Robin solution has zero conductive heat flux')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine make_problem(problem, source_value, conductivity)
        !! Create the H20 unit cube and its x=1 Q8 boundary face.
        type(thermal_problem), intent(out) :: problem
            !! Thermal problem initialized on return.
        real(real64), intent(in) :: source_value
            !! Uniform volumetric source value.
        real(real64), intent(in) :: conductivity
            !! Uniform isotropic conductivity.
        class(reference_element), allocatable :: element
        real(real64), allocatable :: reference(:,:)
        character(:), allocatable :: error
        integer :: i

        call create_element(cell_hexahedron20,element,error)
        call require(error == '', 'create H20 reference element: '//error)
        call element%reference_nodes(reference)
        problem%model%coordinates = (reference+1d0)/2d0
        problem%model%node_ids = [(int(i,int64),i=1,20)]
        problem%model%cell_ids = [1_int64,101_int64]
        problem%model%cell_types = [cell_hexahedron20,cell_quadrilateral8]
        problem%model%offsets = [1,21,29]
        problem%model%connectivity = &
            [(i,i=1,20),2,3,7,6,10,19,14,18]
        problem%field_name = 'temperature'
        allocate(problem%conductivity, &
            source=constant_diffusion_data(conductivity))
        allocate(problem%source,source=constant_diffusion_data(source_value))
    end subroutine
! ------------------------------------------------------------------------------
    subroutine initialize_end_constraints(model, constraints, fixed_dofs, error)
        !! Prescribe x-coordinate temperatures on the two end faces.
        type(mesh), intent(in) :: model
            !! Solid mesh with nodal x coordinates in [0,1].
        type(constraint_manager), intent(inout) :: constraints
            !! Constraints initialized on success.
        integer, allocatable, intent(out) :: fixed_dofs(:)
            !! Node indices with prescribed temperatures.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), allocatable :: offsets(:)
        integer, allocatable :: row_ptr(:)
        integer :: nfixed, i, position

        nfixed = count(model%coordinates(1,:) == 0d0 .or. &
            model%coordinates(1,:) == 1d0)
        allocate(fixed_dofs(nfixed),offsets(nfixed),row_ptr(nfixed+1))
        row_ptr = 1
        position = 0
        do i = 1, size(model%node_ids)
            if (model%coordinates(1,i) /= 0d0 .and. &
                model%coordinates(1,i) /= 1d0) cycle
            position = position+1
            fixed_dofs(position) = i
            offsets(position) = model%coordinates(1,i)
        end do
        call constraints%initialize_relations(size(model%node_ids), &
            fixed_dofs,offsets,row_ptr,[integer ::],[real(real64) ::],error)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine require(condition, message)
        !! Stop with a diagnostic when a test assertion fails.
        logical, intent(in) :: condition
            !! Assertion result.
        character(*), intent(in) :: message
            !! Failure description.

        if (.not. condition) then
            write(*,'(a)') trim(message)
            error stop 1
        end if
    end subroutine
end program
