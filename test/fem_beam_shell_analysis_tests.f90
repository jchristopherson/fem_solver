! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program fem_beam_shell_analysis_tests
    !! Verify mixed beam-shell mapping and application-level solves.
    use iso_fortran_env, only : real64, int64
    use fem_application, only : beam_shell_model, beam_shell_dof_map, &
        initialize_beam_shell_dof_map, solve_beam_shell_static, &
        solve_beam_shell_modes, modal_participation_report
    use fem_kernel, only : mesh, constraint_manager, csr_gmres_solver, &
        iterative_solver_info, modal_options, modal_info, cell_line, &
        cell_quadrilateral8
    use fem_physics, only : beam_section, beam_timoshenko, &
        isotropic_elastic_material
    implicit none

    call test_dof_map()
    call test_shared_coordinate_validation()
    call test_mixed_static_and_modal_solves()
contains
! ------------------------------------------------------------------------------
    subroutine test_dof_map()
        !! Check deterministic union ordering and both component maps.
        type(beam_shell_model) :: problem
        type(beam_shell_dof_map) :: dof_map
        character(:), allocatable :: error
        integer :: i

        call make_problem(problem)
        call initialize_beam_shell_dof_map(problem,dof_map,error)
        call require(error == '', 'initialize mixed DOF map: '//error)
        call require(all(dof_map%node_ids == &
            [10_int64,20_int64,30_int64,31_int64,32_int64,33_int64, &
            34_int64,35_int64,36_int64]), &
            'beam nodes precede shell-only nodes in union ordering')
        call require(all(dof_map%beam_dofs == [(i,i=1,12)]) .and. &
            all(dof_map%shell_dofs(1:6) == [(i,i=7,12)]) .and. &
            all(dof_map%shell_dofs(7:48) == [(i,i=13,54)]), &
            'component DOFs map to the shared global node order')
        problem%shell_mesh%coordinates(:,2) = &
            problem%beam_mesh%coordinates(:,1)
        call initialize_beam_shell_dof_map(problem,dof_map,error)
        call require(error == '' .and. size(dof_map%node_ids) == 9 .and. &
            dof_map%beam_dofs(1) /= dof_map%shell_dofs(7), &
            'coincident nodes with distinct IDs remain independent')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_shared_coordinate_validation()
        !! Reject matching IDs whose component coordinates disagree.
        type(beam_shell_model) :: problem
        type(beam_shell_dof_map) :: dof_map
        character(:), allocatable :: error

        call make_problem(problem)
        problem%shell_mesh%coordinates(:,1) = [0.1d0,0d0,0d0]
        call initialize_beam_shell_dof_map(problem,dof_map,error)
        call require(index(error,'mismatched coordinates') > 0, &
            'shared node IDs require matching coordinates')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_mixed_static_and_modal_solves()
        !! Exercise shared-DOF static assembly and combined modal assembly.
        type(beam_shell_model) :: problem
        type(beam_shell_dof_map) :: dof_map
        type(constraint_manager) :: constraints
        type(csr_gmres_solver) :: solver
        type(iterative_solver_info) :: linear_info
        type(modal_options) :: options
        type(modal_info) :: mode_info
        type(modal_participation_report) :: participation
        real(real64), allocatable :: displacement(:), eigenvalues(:), modes(:,:)
        real(real64) :: loads(54)
        character(:), allocatable :: error

        call make_problem(problem)
        call initialize_beam_shell_dof_map(problem,dof_map,error)
        call require(error == '', 'initialize mixed analysis map: '//error)
        call initialize_fixed_dofs(54,[7],constraints,error)
        call require(error == '', 'initialize mixed static constraints: '//error)
        loads = 0d0
        loads(7) = 1d0
        solver%relative_tolerance = 1d-12
        call solve_beam_shell_static(problem,dof_map,constraints,solver, &
            displacement,linear_info,error,applied_loads=loads)
        call require(error == '', 'solve mixed static structure: '//error)
        call require(size(displacement) == 54 .and. displacement(7) > 0d0, &
            'mixed static solve combines stiffness and loads at shared DOFs')

        call initialize_fixed_dofs(54,[7,8,9,13,14,15],constraints,error)
        call require(error == '', 'initialize mixed modal constraints: '//error)
        options%count = 2
        options%basis_size = 5
        options%shift = -1d0
        call solve_beam_shell_modes(problem,dof_map,constraints,options, &
            eigenvalues,modes,mode_info,error,participation)
        call require(error == '', 'solve mixed structural modes: '//error)
        call require(size(eigenvalues) == 2 .and. size(modes,1) == 54 .and. &
            all(eigenvalues > 0d0), &
            'mixed modal solve returns positive eigenvalues and full modes')
        call require(maxval(abs(modes(1:6,:))) < 1d-12 .and. &
            maxval(abs(modes(10:12,:))) < 1d-12 .and. &
            maxval(abs(modes(16:54,:))) < 1d-12, &
            'mixed modes satisfy homogeneous constraints')
        call require(maxval(abs(participation%total_mass-1.6d0)) < 1d-9, &
            'mixed participation includes both beam and shell mass')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine make_problem(problem)
        !! Create one beam joined to one flat Q8 shell at a shared node.
        type(beam_shell_model), intent(out) :: problem
            !! Output beam-shell model.
        integer :: i

        problem%beam_mesh%coordinates = reshape([-1d0,0d0,0d0, &
            0d0,0d0,0d0],[3,2])
        problem%beam_mesh%node_ids = [10_int64,20_int64]
        problem%beam_mesh%cell_ids = [100_int64]
        problem%beam_mesh%cell_types = [cell_line]
        problem%beam_mesh%offsets = [1,3]
        problem%beam_mesh%connectivity = [1,2]
        allocate(problem%beam_sections(1))
        problem%beam_sections(1)%young = 200d0
        problem%beam_sections(1)%shear = 80d0
        problem%beam_sections(1)%area = 1d0
        problem%beam_sections(1)%iy = 1d0
        problem%beam_sections(1)%iz = 1d0
        problem%beam_sections(1)%torsion_constant = 1d0
        problem%beam_sections(1)%shear_area_y = 1d0
        problem%beam_sections(1)%shear_area_z = 1d0
        problem%beam_sections(1)%orientation = [0d0,1d0,0d0]
        problem%beam_formulation = beam_timoshenko
        problem%beam_density = [1d0]

        problem%shell_mesh%coordinates = reshape([ &
            0d0,0d0,0d0, 1d0,0d0,0d0, 1d0,1d0,0d0, 0d0,1d0,0d0, &
            0.5d0,0d0,0d0, 1d0,0.5d0,0d0, 0.5d0,1d0,0d0, &
            0d0,0.5d0,0d0],[3,8])
        problem%shell_mesh%node_ids = &
            [20_int64,30_int64,31_int64,32_int64,33_int64,34_int64, &
            35_int64,36_int64]
        problem%shell_mesh%cell_ids = [200_int64]
        problem%shell_mesh%cell_types = [cell_quadrilateral8]
        problem%shell_mesh%offsets = [1,9]
        problem%shell_mesh%connectivity = [(i,i=1,8)]
        allocate(problem%shell_directors(3,8))
        problem%shell_directors = spread([0d0,0d0,1d0],2,8)
        problem%shell_thickness = [0.2d0]
        allocate(problem%shell_materials(1))
        problem%shell_materials(1)%young = 100d0
        problem%shell_materials(1)%poisson = 0.25d0
        problem%shell_density = [3d0]
    end subroutine
! ------------------------------------------------------------------------------
    subroutine initialize_fixed_dofs(n, free_dofs, constraints, error)
        !! Fix all global DOFs except those listed as free.
        integer, intent(in) :: n
            !! Total DOF count.
        integer, intent(in) :: free_dofs(:)
            !! One-based DOFs that remain independent.
        type(constraint_manager), intent(inout) :: constraints
            !! Constraint manager initialized on success.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        logical, allocatable :: is_free(:)
        integer, allocatable :: slaves(:), row_ptr(:)
        real(real64), allocatable :: offsets(:)
        integer :: i, position

        allocate(is_free(n))
        is_free = .false.
        if (any(free_dofs < 1) .or. any(free_dofs > n)) then
            error = 'Test free DOF is out of range'
            return
        end if
        do i = 1, size(free_dofs)
            if (is_free(free_dofs(i))) then
                error = 'Test free DOFs must be unique'
                return
            end if
            is_free(free_dofs(i)) = .true.
        end do
        allocate(slaves(n-size(free_dofs)),offsets(n-size(free_dofs)), &
            row_ptr(n-size(free_dofs)+1))
        offsets = 0d0
        row_ptr = 1
        position = 0
        do i = 1, n
            if (is_free(i)) cycle
            position = position+1
            slaves(position) = i
        end do
        call constraints%initialize_relations(n,slaves,offsets,row_ptr, &
            [integer ::],[real(real64) ::],error)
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
