! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program fem_structural_analysis_tests
    !! Verify static and modal application workflows for beams and shells.
    use iso_fortran_env, only : real64, int64
    use fem_application, only : solve_beam_static, solve_shell_static, &
        solve_beam_modes, solve_shell_modes, write_structural_vtu, &
        write_structural_modes_vtu, write_beam_vtu, &
        write_structural_fields_vtu
    use fem_kernel, only : mesh, constraint_manager, csr_gmres_solver, &
        iterative_solver_info, modal_options, modal_info, cell_line, &
        cell_quadrilateral8
    use fem_physics, only : beam_section, beam_timoshenko, &
        beam_euler_bernoulli, &
        isotropic_elastic_material, beam_end_report, recover_beam_end_results, &
        structural_field_report, recover_shell_fields
    implicit none

    call test_beam_static()
    call test_beam_modes()
    call test_shell_static()
    call test_shell_modes()
    call test_structural_output()
    call test_shell_field_output()
contains
! ------------------------------------------------------------------------------
    subroutine test_shell_field_output()
        !! Check shell field export with six-DOF nodal vectors.
        type(mesh) :: model
        type(isotropic_elastic_material) :: material
        type(structural_field_report) :: recovered
        real(real64) :: directors(3,8), state(48), expected
        character(:), allocatable :: error
        integer :: i

        call make_flat_shell(model,directors,material)
        state = 0d0
        do i = 1, 8
            state(6*i-5) = 0.01d0*model%coordinates(1,i)
        end do
        call recover_shell_fields( &
            model, &
            directors, &
            [0.2d0], &
            [material], &
            state, &
            1, &
            recovered, &
            error &
        )
        call require(error == '', 'recover shell fields: '//error)
        call write_structural_fields_vtu( &
            'structural-post-test.vtu', &
            model, &
            state, &
            6, &
            recovered, &
            error &
        )
        call require(error == '', 'write shell field output: '//error)
        expected = 0.01d0*material%young/(1d0-material%poisson**2)
        call check_output_array('stress_xx',spread(expected,1,8))
        call check_output_array('strain_xx',spread(0.01d0,1,8))
        call check_output_array('rotation_z',spread(0d0,1,8))
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_structural_output()
        !! Check separation of beam translations and rotations and mode data.
        type(mesh) :: model
        type(beam_section) :: section
        type(beam_end_report) :: recovered
        real(real64) :: state(12), modes(12,2), eigenvalues(2), pi
        character(:), allocatable :: error
        integer :: i

        call make_beam(model,section)
        state = [(real(i,real64),i=1,12)]
        call write_structural_vtu( &
            'structural-post-test.vtu', &
            model, &
            state, &
            6, &
            error &
        )
        call require(error == '', 'write structural state: '//error)
        call check_output_array('displacement_x',[1d0,7d0])
        call check_output_array('rotation_z',[6d0,12d0])
        call recover_beam_end_results( &
            model, &
            [section], &
            beam_timoshenko, &
            state, &
            recovered, &
            error &
        )
        call require(error == '', 'recover beam output: '//error)
        call write_beam_vtu( &
            'structural-post-test.vtu', &
            model, &
            state, &
            recovered, &
            error &
        )
        call require(error == '', 'write beam output: '//error)
        call check_output_array('beam_local_axial_end_1', &
            [recovered%actions(1,1,1)])
        call check_output_array('beam_result_valid',[1d0,1d0])
        call check_output_array('beam_force_average_x', &
            spread(recovered%actions(1,1,1),1,2))
        modes(:,1) = state
        modes(:,2) = -state
        pi = acos(-1d0)
        eigenvalues = [4d0*pi*pi,-1d0]
        call write_structural_modes_vtu( &
            'structural-post-test.vtu', &
            model, &
            modes, &
            eigenvalues, &
            6, &
            error &
        )
        call require(error == '', 'write structural modes: '//error)
        call check_output_array('mode_1_displacement_x',[1d0,7d0])
        call check_output_array('mode_2_rotation_z',[-6d0,-12d0])
        call check_output_array('mode_1_frequency_hz',[1d0])
        call check_output_array('mode_2_eigenvalue',[-1d0])
        call require(.not. output_has_name('mode_2_frequency_hz'), &
            'nonpositive eigenvalue has no real frequency')
        call write_structural_vtu( &
            'structural-post-test.vtu', &
            model, &
            state, &
            5, &
            error &
        )
        call require(len(error) > 0, 'reject unsupported structural DOFs')
        call check_output_array('mode_2_eigenvalue',[-1d0])
    end subroutine
! ------------------------------------------------------------------------------
    logical function output_has_name(name) result(found)
        !! Check whether a named array exists in the structural VTU.
        character(*), intent(in) :: name
            !! Array name.
        character(1024) :: line
        integer :: u, status

        open(newunit=u,file='structural-post-test.vtu', &
            status='old',iostat=status)
        call require(status == 0, 'open structural output')
        found = .false.
        do
            read(u,'(a)',iostat=status) line
            if (status /= 0) exit
            if (index(line,'Name="'//name//'"') /= 0) then
                found = .true.
                exit
            end if
        end do
        close(u)
    end function
! ------------------------------------------------------------------------------
    subroutine check_output_array(name, expected)
        !! Check a scalar output array in the structural VTU.
        character(*), intent(in) :: name
            !! Array name.
        real(real64), intent(in), dimension(:) :: expected
            !! Expected entries in file order.
        character(1024) :: line
        integer :: u, status, i
        real(real64) :: value
        logical :: found

        open(newunit=u,file='structural-post-test.vtu', &
            status='old',iostat=status)
        call require(status == 0, 'open structural output')
        found = .false.
        do
            read(u,'(a)',iostat=status) line
            if (status /= 0) exit
            if (index(line,'Name="'//name//'"') /= 0) then
                found = .true.
                exit
            end if
        end do
        call require(found, 'find output array '//name)
        do i = 1, size(expected)
            read(u,*,iostat=status) value
            call require(status == 0, 'read output array '//name)
            call require(abs(value-expected(i)) < 1d-10, &
                'compare output array '//name)
        end do
        close(u)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_beam_static()
        !! Check the application static solve against cantilever deflection.
        type(mesh) :: model
        type(beam_section) :: section
        type(constraint_manager) :: constraints
        type(csr_gmres_solver) :: solver
        type(iterative_solver_info) :: info
        real(real64), allocatable :: displacement(:)
        real(real64) :: loads(12), invalid_loads(11), expected
        character(:), allocatable :: error

        call make_beam(model,section)
        call initialize_fixed_dofs(12,[7,8,9,10,11,12],constraints,error)
        call require(error == '', 'initialize beam constraints: '//error)
        loads = 0d0
        loads(8) = -1000d0
        solver%relative_tolerance = 1d-12
        call solve_beam_static(model,[section],beam_timoshenko,constraints, &
            solver,displacement,info,error,applied_loads=loads)
        call require(error == '', 'solve static beam: '//error)
        expected = -1000d0*(1d0/(3d0*section%young*section%iz) + &
            1d0/(section%shear*section%shear_area_y))
        call require(abs(displacement(8)-expected) < 1d-10, &
            'beam application gives analytical cantilever deflection')
        call solve_beam_static(model,[section],beam_euler_bernoulli, &
            constraints,solver,displacement,info,error,applied_loads=loads)
        call require(error == '', 'solve Euler-Bernoulli beam: '//error)
        expected = -1000d0/(3d0*section%young*section%iz)
        call require(abs(displacement(8)-expected) < 1d-10, &
            'Euler-Bernoulli beam uses the selected formulation')
        invalid_loads = 0d0
        call solve_beam_static(model,[section],beam_timoshenko,constraints, &
            solver,displacement,info,error,applied_loads=invalid_loads)
        call require(index(error,'Applied structural loads') > 0 .and. &
            .not. allocated(displacement), &
            'invalid applied-load dimensions fail without a solution')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_beam_modes()
        !! Check beam modal assembly, constraints, and mass-normalized modes.
        type(mesh) :: model
        type(beam_section) :: section
        type(constraint_manager) :: constraints
        type(modal_options) :: options
        type(modal_info) :: info
        real(real64), allocatable :: eigenvalues(:), modes(:,:)
        character(:), allocatable :: error

        call make_beam(model,section)
        call initialize_fixed_dofs(12,[7,8,9,10,11,12],constraints,error)
        call require(error == '', 'initialize beam modal constraints: '//error)
        options%count = 2
        options%basis_size = 5
        options%shift = -1d0
        call solve_beam_modes(model,[section],beam_timoshenko,[1d0], &
            constraints,options,eigenvalues,modes,info,error)
        call require(error == '', 'solve beam modes: '//error)
        call require(size(eigenvalues) == 2 .and. size(modes,1) == 12, &
            'beam modal result dimensions')
        call require(all(eigenvalues > 0d0), &
            'stable cantilever has positive eigenvalues')
        call require(maxval(abs(modes(1:6,:))) < 1d-12, &
            'beam modes satisfy homogeneous fixed constraints')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_shell_static()
        !! Check static shell loading through the application workflow.
        type(mesh) :: model
        type(isotropic_elastic_material) :: material
        type(constraint_manager) :: constraints
        type(csr_gmres_solver) :: solver
        type(iterative_solver_info) :: info
        real(real64) :: directors(3,8), loads(48)
        real(real64), allocatable :: displacement(:)
        character(:), allocatable :: error

        call make_flat_shell(model,directors,material)
        call initialize_fixed_dofs(48,[25],constraints,error)
        call require(error == '', 'initialize shell constraints: '//error)
        loads = 0d0
        loads(25) = 1d0
        solver%relative_tolerance = 1d-12
        call solve_shell_static(model,directors,[0.2d0],[material], &
            constraints,solver,displacement,info,error,applied_loads=loads)
        call require(error == '', 'solve static shell: '//error)
        call require(size(displacement) == 48 .and. &
            displacement(25) > 0d0, &
            'shell application solves a loaded free degree of freedom')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_shell_modes()
        !! Check shell modal assembly with a nonsingular translational subspace.
        type(mesh) :: model
        type(isotropic_elastic_material) :: material
        type(constraint_manager) :: constraints
        type(modal_options) :: options
        type(modal_info) :: info
        real(real64) :: directors(3,8)
        real(real64), allocatable :: eigenvalues(:), modes(:,:)
        character(:), allocatable :: error

        call make_flat_shell(model,directors,material)
        call initialize_fixed_dofs(48,[25,26,27,31,32,33],constraints,error)
        call require(error == '', 'initialize shell modal constraints: '//error)
        options%count = 2
        options%basis_size = 5
        options%shift = -1d0
        call solve_shell_modes(model,directors,[0.2d0],[material],[3d0], &
            constraints,options,eigenvalues,modes,info,error)
        call require(error == '', 'solve shell modes: '//error)
        call require(size(eigenvalues) == 2 .and. size(modes,1) == 48, &
            'shell modal result dimensions')
        call require(all(eigenvalues > 0d0), &
            'constrained shell has positive eigenvalues')
        call require(maxval(abs(modes(1:24,:))) < 1d-12 .and. &
            maxval(abs(modes(28:30,:))) < 1d-12 .and. &
            maxval(abs(modes(34:48,:))) < 1d-12, &
            'shell modes satisfy homogeneous constraints')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine make_beam(model, section)
        !! Create a one-element cantilever and valid Timoshenko section.
        type(mesh), intent(out) :: model
            !! One-element beam mesh.
        type(beam_section), intent(out) :: section
            !! Beam section properties.

        model%coordinates = reshape([0d0,0d0,0d0,1d0,0d0,0d0],[3,2])
        model%node_ids = [1_int64,2_int64]
        model%cell_ids = [1_int64]
        model%cell_types = [cell_line]
        model%offsets = [1,3]
        model%connectivity = [1,2]
        section%young = 200d0
        section%shear = 80d0
        section%area = 1d0
        section%iy = 1d0
        section%iz = 1d0
        section%torsion_constant = 1d0
        section%shear_area_y = 1d0
        section%shear_area_z = 1d0
        section%orientation = [0d0,1d0,0d0]
    end subroutine
! ------------------------------------------------------------------------------
    subroutine make_flat_shell(model, directors, material)
        !! Create a flat Q8 shell patch with constant directors.
        type(mesh), intent(out) :: model
            !! Single-element shell mesh.
        real(real64), intent(out) :: directors(3,8)
            !! Unit normal directors.
        type(isotropic_elastic_material), intent(out) :: material
            !! Isotropic shell material.
        integer :: i

        model%coordinates = reshape([-1d0,-1d0,0d0, 1d0,-1d0,0d0, &
            1d0,1d0,0d0, -1d0,1d0,0d0, 0d0,-1d0,0d0, 1d0,0d0,0d0, &
            0d0,1d0,0d0, -1d0,0d0,0d0],[3,8])
        model%node_ids = [(int(i,int64),i=1,8)]
        model%cell_ids = [1_int64]
        model%cell_types = [cell_quadrilateral8]
        model%offsets = [1,9]
        model%connectivity = [(i,i=1,8)]
        directors = spread([0d0,0d0,1d0],2,8)
        material%young = 100d0
        material%poisson = 0.25d0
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
        integer :: i, count, position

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
        count = n-size(free_dofs)
        allocate(slaves(count),offsets(count),row_ptr(count+1))
        row_ptr = 1
        offsets = 0d0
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
