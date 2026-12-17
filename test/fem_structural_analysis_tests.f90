! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program fem_structural_analysis_tests
    !! Verify static and modal application workflows for beams and shells.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use linalg_sparse, only : csr_matrix, dense_to_csr, csr_to_dense
    use fem_application, only : solve_beam_static, solve_shell_static, &
        solve_beam_modes, solve_shell_modes, write_structural_vtu, &
        write_structural_modes_vtu, write_beam_vtu, &
        write_structural_fields_vtu, modal_participation_report, &
        compute_modal_participation, write_modal_participation_csv, &
        frequency_damping, frequency_response_report, rayleigh_damping, &
        modal_damping, hysteretic_damping, solve_modal_frequency_response, &
        write_frequency_response_csv
    use fem_kernel, only : mesh, constraint_manager, csr_gmres_solver, &
        iterative_solver_info, modal_options, modal_info, cell_line, &
        cell_quadrilateral8
    use fem_physics, only : beam_section, beam_timoshenko, &
        beam_euler_bernoulli, &
        isotropic_elastic_material, beam_end_report, recover_beam_end_results, &
        assemble_beam_3d, assemble_beam_mass_3d, &
        structural_field_report, recover_shell_fields
    implicit none

    call test_beam_static()
    call test_beam_modes()
    call test_shell_static()
    call test_shell_modes()
    call test_structural_output()
    call test_shell_field_output()
    call test_modal_participation()
    call test_frequency_response()
    call test_beam_frequency_response()
contains
! ------------------------------------------------------------------------------
    subroutine test_beam_frequency_response()
        !! Compare a beam modal sweep to its independent single-DOF equation.
        type(mesh) :: model
        type(beam_section) :: section
        type(constraint_manager) :: constraints
        type(modal_options) :: options
        type(modal_info) :: info
        type(modal_participation_report) :: participation
        type(frequency_damping) :: damping
        type(frequency_response_report) :: report
        type(csr_matrix) :: stiffness, mass
        real(real64), allocatable :: eigenvalues(:), modes(:,:), load(:)
        real(real64), allocatable :: k(:,:), m(:,:)
        real(real64) :: frequencies(1), omega
        complex(real64) :: loads(12,1), expected
        character(:), allocatable :: error

        call make_beam(model,section)
        call initialize_fixed_dofs(12,[7,8,10],constraints,error)
        call require(error == '', 'initialize beam frequency constraints: '// &
            error)
        options%count = 2
        options%basis_size = 3
        options%shift = -1d0
        call solve_beam_modes( &
            model,[section],beam_timoshenko,[1d0],constraints,options, &
            eigenvalues,modes,info,error,participation &
        )
        call require(error == '', 'solve beam response modes: '//error)
        call assemble_beam_3d( &
            model,[section],beam_timoshenko,stiffness,load,error &
        )
        call require(error == '', 'assemble response beam stiffness: '//error)
        call assemble_beam_mass_3d( &
            model,[section],beam_timoshenko,[1d0],mass,error &
        )
        call require(error == '', 'assemble response beam mass: '//error)
        k = csr_to_dense(stiffness)
        m = csr_to_dense(mass)
        damping%alpha = 0.3d0
        damping%beta = 0.002d0
        omega = 1d0
        frequencies = [omega/(2d0*acos(-1d0))]
        loads = cmplx(0d0,0d0,real64)
        loads(8,1) = cmplx(1d0,0d0,real64)
        call solve_modal_frequency_response( &
            eigenvalues,modes,participation%generalized_mass,frequencies, &
            loads,[8],damping,report,error &
        )
        call require(error == '', 'solve beam frequency response: '//error)
        expected = 1d0/cmplx(k(8,8)-omega**2*m(8,8), &
            omega*(damping%alpha*m(8,8)+damping%beta*k(8,8)),real64)
        call require(abs(report%amplitude(1,1)-abs(expected)) < 1d-10 .and. &
            abs(report%phase(1,1)-atan2(aimag(expected), &
            real(expected,real64))) < 1d-10, &
            'beam modal response agrees with direct dynamic stiffness')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_frequency_response()
        !! Check analytical harmonic responses, CSV data, and invalid inputs.
        type(frequency_damping) :: damping
        type(frequency_response_report) :: report, invalid
        real(real64) :: eigenvalues(1), modes(2,1), masses(1), frequencies(3)
        real(real64) :: pi, freq, amplitude, phase, scale
        real(real64) :: two_modes(2,2), two_values(2), two_mass(2)
        complex(real64) :: loads(2,3), complex_load(2,1), expected
        integer :: unit, status, dof, i
        character(512) :: line
        character(:), allocatable :: error

        pi = acos(-1d0)
        eigenvalues = [4d0]
        modes(:,1) = [1d0,0d0]
        masses = [2d0]
        frequencies = [0d0,1d0/(2d0*pi),1d0/pi]
        loads = cmplx(0d0,0d0,real64)
        loads(1,:) = cmplx(2d0,0d0,real64)
        damping%model = rayleigh_damping
        damping%alpha = 0.2d0
        damping%beta = 0.1d0
        call solve_modal_frequency_response( &
            eigenvalues,modes,masses,frequencies,loads,[1,2],damping, &
            report,error &
        )
        call require(error == '', 'solve Rayleigh frequency response: '//error)
        call require(abs(report%amplitude(1,1)-0.25d0) < 1d-12 .and. &
            abs(report%phase(1,1)) < 1d-12, 'static response and phase')
        call require(abs(report%amplitude(1,2)-1d0/sqrt(9.36d0)) &
            < 1d-12 .and. abs(report%phase(1,2)+atan2(0.6d0,3d0)) &
            < 1d-12, 'Rayleigh response off resonance')
        call require(abs(report%amplitude(1,3)-1d0/1.2d0) < 1d-12 .and. &
            abs(report%phase(1,3)+pi/2d0) < 1d-12, &
            'Rayleigh response lags by pi/2 at resonance')
        call require(all(report%amplitude(2,:) == 0d0) .and. &
            .not. any(report%phase_valid(2,:)), &
            'zero-response phase is undefined')
        call write_frequency_response_csv('frequency-response-test.csv', &
            report,error)
        call require(error == '', 'write frequency response CSV: '//error)
        open(newunit=unit,file='frequency-response-test.csv', &
            status='old',iostat=status)
        call require(status == 0, 'open frequency response CSV')
        read(unit,'(a)',iostat=status) line
        call require(status == 0 .and. &
            trim(line) == &
            'frequency_cycles_per_time_unit,dof,amplitude,phase_rad', &
            'frequency response CSV headers specify frequency and phase units')
        read(unit,'(a)',iostat=status) line
        call require(status == 0, 'read frequency response CSV row')
        read(line,*,iostat=status) freq,dof,amplitude,phase
        call require(status == 0 .and. freq == 0d0 .and. dof == 1 .and. &
            abs(amplitude-0.25d0) < 1d-12 .and. phase == 0d0, &
            'CSV reports the requested DOF amplitude and phase')
        read(unit,'(a)',iostat=status) line
        call require(status == 0 .and. line(len_trim(line):len_trim(line)) &
            == ',', 'CSV leaves undefined phase blank')
        read(unit,'(a)',iostat=status) line
        call require(status == 0, 'read second frequency CSV row')
        read(line,*,iostat=status) freq,dof,amplitude,phase
        call require(status == 0 .and. dof == 1 .and. &
            abs(freq-frequencies(2)) < 1d-12 .and. &
            abs(amplitude-report%amplitude(1,2)) < 1d-12 .and. &
            abs(phase-report%phase(1,2)) < 1d-12, &
            'CSV preserves off-resonance frequency, amplitude, and phase')
        do i = 1, 3
            read(unit,'(a)',iostat=status) line
            call require(status == 0, 'read remaining frequency response rows')
        end do
        read(unit,'(a)',iostat=status) line
        call require(status < 0, 'CSV has one row per frequency and DOF')
        close(unit)

        damping%model = modal_damping
        damping%alpha = 0d0
        damping%beta = 0d0
        damping%ratios = [0.1d0]
        call solve_modal_frequency_response( &
            eigenvalues,2d0*modes,4d0*masses,frequencies,loads,[1],damping, &
            report,error &
        )
        call require(error == '', 'solve modal damping response: '//error)
        call require(abs(report%amplitude(1,3)-1.25d0) < 1d-12 .and. &
            abs(report%phase(1,3)+pi/2d0) < 1d-12, &
            'modal ratio and arbitrary mode normalization')
        deallocate(damping%ratios)
        damping%model = hysteretic_damping
        damping%loss_factor = 0.2d0
        call solve_modal_frequency_response( &
            eigenvalues,modes,masses,frequencies(2:),loads(:,2:),[1], &
            damping,report,error &
        )
        call require(error == '', 'solve hysteretic response: '//error)
        call require(abs(report%amplitude(1,2)-1.25d0) < 1d-12 .and. &
            abs(report%phase(1,2)+pi/2d0) < 1d-12, &
            'loss factor gives the expected resonance response')
        call solve_modal_frequency_response( &
            eigenvalues,modes,masses,frequencies,loads,[1],damping, &
            report,error &
        )
        call require(len(error) > 0 .and. .not. allocated(report%amplitude), &
            'nonzero hysteretic damping rejects zero frequency')

        scale = 1d0/sqrt(2d0)
        two_modes = reshape([scale,scale,scale,-scale],[2,2])
        two_values = [4d0,9d0]
        two_mass = [1d0,1d0]
        complex_load(:,1) = [cmplx(1d0,1d0,real64),cmplx(0d0,0d0,real64)]
        damping%model = modal_damping
        damping%loss_factor = 0d0
        damping%ratios = [0.1d0,0.2d0]
        call solve_modal_frequency_response( &
            two_values,two_modes,two_mass,frequencies(2:2),complex_load, &
            [1,2],damping,report,error &
        )
        call require(error == '', 'solve multimode response: '//error)
        expected = 0.5d0*cmplx(1d0,1d0,real64)* &
            (1d0/cmplx(3d0,0.4d0,real64) + &
            1d0/cmplx(8d0,1.2d0,real64))
        call require(abs(report%amplitude(1,1)-abs(expected)) < 1d-12 .and. &
            abs(report%phase(1,1)-atan2(aimag(expected), &
            real(expected,real64))) < 1d-12, &
            'complex excitation and per-mode damping combine correctly')

        damping%model = rayleigh_damping
        deallocate(damping%ratios)
        damping%alpha = 0.5d0
        call solve_modal_frequency_response( &
            [0d0],modes,masses,frequencies(2:2),loads(:,2:2),[1], &
            damping,report,error &
        )
        call require(error == '', 'solve rigid-mode response: '//error)
        call require(abs(report%amplitude(1,1)-1d0/sqrt(1.25d0)) < 1d-12 &
            .and. abs(report%phase(1,1)-atan2(-0.5d0,-1d0)) < 1d-12, &
            'rigid mode responds to inertia and mass-proportional damping')
        damping%alpha = 0d0
        call solve_modal_frequency_response( &
            eigenvalues,modes,masses,frequencies,loads,[1],damping, &
            report,error &
        )
        call require(len(error) > 0 .and. .not. allocated(report%amplitude), &
            'undamped resonance returns no partial response')
        damping%alpha = -1d0
        call solve_modal_frequency_response( &
            eigenvalues,modes,masses,frequencies(:2),loads(:,:2),[1], &
            damping,report,error &
        )
        call require(len(error) > 0, 'reject negative Rayleigh damping')
        damping%alpha = 0d0
        damping%loss_factor = 0.1d0
        call solve_modal_frequency_response( &
            eigenvalues,modes,masses,frequencies(:2),loads(:,:2),[1], &
            damping,report,error &
        )
        call require(len(error) > 0, 'reject combined damping models')
        damping%loss_factor = 0d0
        call solve_modal_frequency_response( &
            eigenvalues,modes,[0d0],frequencies(:2),loads(:,:2),[1], &
            damping,report,error &
        )
        call require(len(error) > 0, 'reject zero generalized modal mass')
        call solve_modal_frequency_response( &
            [-1d0],modes,masses,frequencies(:2),loads(:,:2),[1], &
            damping,report,error &
        )
        call require(len(error) > 0, 'reject unstable negative eigenvalues')
        call solve_modal_frequency_response( &
            eigenvalues,modes,masses,frequencies(:2),loads(:,:1),[1], &
            damping,report,error &
        )
        call require(len(error) > 0, 'reject load and frequency mismatch')
        call solve_modal_frequency_response( &
            eigenvalues,modes,masses,frequencies(:2),loads(:,:2),[1,1], &
            damping,report,error &
        )
        call require(len(error) > 0, 'reject duplicate requested DOFs')
        frequencies(1) = ieee_value(0d0,ieee_quiet_nan)
        call solve_modal_frequency_response( &
            eigenvalues,modes,masses,frequencies(:2),loads(:,:2),[1], &
            damping,report,error &
        )
        call require(len(error) > 0, 'reject nonfinite frequency')
        call write_frequency_response_csv('frequency-response-test.csv', &
            invalid,error)
        call require(len(error) > 0, 'reject incomplete frequency report')
        open(newunit=unit,file='frequency-response-test.csv', &
            status='old',iostat=status)
        call require(status == 0, 'open preserved frequency response CSV')
        read(unit,'(a)',iostat=status) line
        call require(status == 0 .and. &
            index(line,'frequency_cycles_per_time_unit') == 1, &
            'invalid output does not replace existing CSV')
        close(unit)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_modal_participation()
        !! Check full-mass participation, scaling, CSV, VTU, and error paths.
        type(csr_matrix) :: mass
        type(mesh) :: model
        type(beam_section) :: section
        type(modal_participation_report) :: report, scaled, invalid
        real(real64) :: dense(4,4), modes(4,2), eigenvalues(2)
        real(real64) :: coupled(6,6), coupled_mode(6,1)
        real(real64) :: read_values(4,2), eigenvalue, frequency, generalized
        integer :: unit, status, mode
        character(2048) :: line
        character(:), allocatable :: error

        dense = 0d0
        dense(1,1) = 2d0
        dense(2,2) = 2d0
        dense(3,3) = 2d0
        dense(4,4) = 2d0
        dense(1,3) = 1d0
        dense(3,1) = 1d0
        dense(2,4) = 1d0
        dense(4,2) = 1d0
        mass = dense_to_csr(dense)
        modes(:,1) = [1d0,0d0,0d0,0d0]
        modes(:,2) = [0d0,2d0,0d0,0d0]
        call compute_modal_participation(mass,modes,2,2,report,error)
        call require(error == '', 'compute modal participation: '//error)
        call require(maxval(abs(report%total_mass-[6d0,6d0])) < 1d-12, &
            'full consistent mass includes constrained node and coupling')
        call require(maxval(abs(report%generalized_mass-[2d0,8d0])) &
            < 1d-12, 'generalized modal mass')
        call require(maxval(abs(report%effective_mass- &
            reshape([4.5d0,0d0,0d0,4.5d0],[2,2]))) < 1d-12, &
            'directional effective masses')
        call require(maxval(abs(report%ratio- &
            reshape([0.75d0,0d0,0d0,0.75d0],[2,2]))) < 1d-12, &
            'directional modal participation ratios')
        call require(maxval(abs(report%cumulative_ratio- &
            reshape([0.75d0,0d0,0.75d0,0.75d0],[2,2]))) < 1d-12, &
            'cumulative modal participation ratios')
        call compute_modal_participation(mass,-3d0*modes,2,2,scaled,error)
        call require(error == '', 'compute rescaled participation: '//error)
        call require(maxval(abs(scaled%ratio-report%ratio)) < 1d-12 .and. &
            maxval(abs(scaled%effective_mass-report%effective_mass)) < 1d-12, &
            'effective masses are invariant to mode sign and scaling')

        call make_beam(model,section)
        eigenvalues = [4d0*acos(-1d0)**2,-1d0]
        call write_structural_modes_vtu( &
            'structural-post-test.vtu', &
            model, &
            modes, &
            eigenvalues, &
            2, &
            error, &
            participation=report &
        )
        call require(error == '', 'write modal participation VTU: '//error)
        call check_output_array('modal_total_mass_x',[6d0])
        call check_output_array('mode_1_generalized_mass',[2d0])
        call check_output_array('mode_1_effective_mass_x',[4.5d0])
        call check_output_array('mode_1_mass_participation_ratio_x',[0.75d0])
        call check_output_array( &
            'mode_2_cumulative_mass_participation_ratio_y',[0.75d0] &
        )
        call require(.not. output_has_name('mode_2_frequency_hz'), &
            'nonpositive modal eigenvalue has no VTU frequency')
        call write_modal_participation_csv( &
            'modal-participation-test.csv',eigenvalues,report,error &
        )
        call require(error == '', 'write modal participation CSV: '//error)
        open(newunit=unit,file='modal-participation-test.csv', &
            status='old',iostat=status)
        call require(status == 0, 'open modal participation CSV')
        read(unit,'(a)',iostat=status) line
        call require(status == 0 .and. &
            index(line,'cumulative_mass_participation_ratio_y') > 0, &
            'modal CSV contains directional columns')
        read(unit,'(a)',iostat=status) line
        call require(status == 0, 'read first modal CSV row')
        read(line,*,iostat=status) mode,eigenvalue,frequency,generalized, &
            read_values
        call require(status == 0 .and. mode == 1, 'parse first modal CSV row')
        call require(abs(eigenvalue-eigenvalues(1)) < 1d-12 .and. &
            abs(frequency-1d0) < 1d-12 .and. abs(generalized-2d0) < 1d-12, &
            'CSV eigenvalue, frequency, and generalized mass')
        call require(maxval(abs(read_values(:,1)- &
            [6d0,4.5d0,0.75d0,0.75d0])) < 1d-12 .and. &
            maxval(abs(read_values(:,2)-[6d0,0d0,0d0,0d0])) < 1d-12, &
            'CSV total mass, effective mass and ratios')
        read(unit,'(a)',iostat=status) line
        call require(status == 0 .and. index(line,',,') > 0, &
            'nonpositive eigenvalue has empty CSV frequency')
        frequency = -999d0
        read(line,*,iostat=status) mode,eigenvalue,frequency,generalized, &
            read_values
        call require(status == 0 .and. mode == 2 .and. &
            frequency == -999d0 .and. abs(read_values(4,2)-0.75d0) < 1d-12, &
            'parse second modal CSV row with empty frequency')
        close(unit)

        call compute_modal_participation(mass,modes(:3,:),2,2,invalid,error)
        call require(len(error) > 0 .and. .not. allocated(invalid%ratio), &
            'reject mismatched modal dimensions')
        call compute_modal_participation(mass,0d0*modes,2,2,invalid,error)
        call require(len(error) > 0 .and. .not. allocated(invalid%ratio), &
            'reject mode with zero generalized mass')
        coupled = 0d0
        coupled(1,1) = 2d0
        coupled(2,2) = 1d0
        coupled(3,3) = 1d0
        coupled(4,4) = 1d0
        coupled(1,4) = 0.5d0
        coupled(4,1) = 0.5d0
        coupled_mode(:,1) = [1d0,0d0,0d0,1d0,0d0,0d0]
        mass = dense_to_csr(coupled)
        call compute_modal_participation( &
            mass,coupled_mode,6,3,scaled,error &
        )
        call require(error == '', 'compute coupled modal mass: '//error)
        call require(abs(scaled%generalized_mass(1)-4d0) < 1d-12 .and. &
            abs(scaled%effective_mass(1,1)-1.5625d0) < 1d-12 .and. &
            abs(scaled%ratio(1,1)-0.78125d0) < 1d-12, &
            'translational-rotational mass coupling contributes')
        invalid = report
        deallocate(invalid%ratio)
        call write_modal_participation_csv( &
            'modal-participation-test.csv',eigenvalues,invalid,error &
        )
        call require(len(error) > 0, 'reject incomplete modal CSV report')
        open(newunit=unit,file='modal-participation-test.csv', &
            status='old',iostat=status)
        call require(status == 0, 'open preserved modal CSV')
        read(unit,'(a)',iostat=status) line
        call require(status == 0 .and. index(line,'generalized_mass') > 0, &
            'invalid modal report does not replace existing CSV')
        close(unit)
        call write_structural_modes_vtu( &
            'structural-post-test.vtu', &
            model, &
            modes, &
            eigenvalues, &
            2, &
            error, &
            participation=invalid &
        )
        call require(len(error) > 0, 'reject incomplete modal VTU report')
        call check_output_array('mode_1_effective_mass_x',[4.5d0])
    end subroutine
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
        type(modal_participation_report) :: participation
        real(real64), allocatable :: eigenvalues(:), modes(:,:)
        character(:), allocatable :: error

        call make_beam(model,section)
        call initialize_fixed_dofs(12,[7,8,9,10,11,12],constraints,error)
        call require(error == '', 'initialize beam modal constraints: '//error)
        options%count = 2
        options%basis_size = 5
        options%shift = -1d0
        call solve_beam_modes(model,[section],beam_timoshenko,[1d0], &
            constraints,options,eigenvalues,modes,info,error,participation)
        call require(error == '', 'solve beam modes: '//error)
        call require(size(eigenvalues) == 2 .and. size(modes,1) == 12, &
            'beam modal result dimensions')
        call require(all(eigenvalues > 0d0), &
            'stable cantilever has positive eigenvalues')
        call require(maxval(abs(modes(1:6,:))) < 1d-12, &
            'beam modes satisfy homogeneous fixed constraints')
        call require(maxval(abs(participation%total_mass-1d0)) < 1d-10, &
            'beam participation uses full beam mass in all directions')
        call require(all(participation%ratio >= 0d0) .and. &
            maxval(abs(participation%generalized_mass-1d0)) < 1d-8, &
            'beam modes return mass-normalized participation')
        call write_structural_modes_vtu( &
            'structural-post-test.vtu', &
            model, &
            modes, &
            eigenvalues, &
            6, &
            error, &
            participation &
        )
        call require(error == '', 'write beam modal participation: '//error)
        call check_output_array('modal_total_mass_z',[1d0])
        call check_output_array('mode_2_effective_mass_z', &
            [participation%effective_mass(3,2)])
        call check_output_array( &
            'mode_2_cumulative_mass_participation_ratio_z', &
            [participation%cumulative_ratio(3,2)] &
        )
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
        type(modal_participation_report) :: participation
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
            constraints,options,eigenvalues,modes,info,error,participation)
        call require(error == '', 'solve shell modes: '//error)
        call require(size(eigenvalues) == 2 .and. size(modes,1) == 48, &
            'shell modal result dimensions')
        call require(all(eigenvalues > 0d0), &
            'constrained shell has positive eigenvalues')
        call require(maxval(abs(modes(1:24,:))) < 1d-12 .and. &
            maxval(abs(modes(28:30,:))) < 1d-12 .and. &
            maxval(abs(modes(34:48,:))) < 1d-12, &
            'shell modes satisfy homogeneous constraints')
        call require(maxval(abs(participation%total_mass-2.4d0)) < 1d-9, &
            'shell participation uses the full shell mass')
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
