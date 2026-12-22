! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module beam_test_loads
    !! Time-dependent load callback for beam dynamics tests.
    use iso_fortran_env, only : real64
    use fem_physics, only : beam_dynamic_load
    implicit none
    type, extends(beam_dynamic_load) :: ramp_load
        !! Linearly increasing axial nodal load.
    contains
        procedure :: evaluate => evaluate_ramp
    end type
contains
    subroutine evaluate_ramp(this, time, load, error)
        !! Evaluate the applied axial load at the second node.
        class(ramp_load), intent(in) :: this
            !! Load object.
        real(real64), intent(in) :: time
            !! Current evaluation time.
        real(real64), allocatable, intent(out) :: load(:)
            !! Full beam nodal load vector.
        character(:), allocatable, intent(out) :: error
            !! Empty on success.

        allocate(load(12),source=0d0)
        load(7) = 2d0*time
        error = ''
    end subroutine
end module

program fem_beam_tests
    !! Test spatial small-strain beam mechanics and thermal loads.
    use iso_fortran_env, only : real64, int64
    use linalg_sparse, only : csr_matrix, csr_to_dense
    use diffeq, only : bdf
    use fem_kernel, only : mesh, cell_line, cell_point, apply_dirichlet_dofs, &
        csr_gmres_solver, iterative_solver_info, nonlinear_ok, &
        constraint_manager, newton_solver, generalized_alpha_options, &
        generalized_alpha_info, integrate_generalized_alpha, &
        integrate_bdf_dynamics
    use fem_physics, only : beam_section, beam_timoshenko, &
        beam_euler_bernoulli, assemble_beam_3d, assemble_beam_mass_3d, &
        beam_dynamic_problem, beam_end_report, recover_beam_end_results
    use beam_test_loads, only : ramp_load
    implicit none

    call test_cantilever(beam_timoshenko)
    call test_cantilever(beam_euler_bernoulli)
    call test_thermal()
    call test_rotation()
    call test_multiple_elements()
    call test_slender()
    call test_invalid()
    call test_mass_and_dynamics(beam_timoshenko)
    call test_mass_and_dynamics(beam_euler_bernoulli)
contains
! ------------------------------------------------------------------------------
    subroutine setup(model, section)
        !! Set up a straight beam of length two and an asymmetric section.
        type(mesh), intent(out) :: model
            !! One-element reference beam mesh.
        type(beam_section), intent(out) :: section
            !! Material and section properties.

        model%coordinates = reshape([0d0,0d0,0d0,2d0,0d0,0d0],[3,2])
        model%node_ids = [10_int64,20_int64]
        model%cell_ids = [100_int64]
        model%cell_types = [cell_line]
        model%offsets = [1,3]
        model%connectivity = [1,2]
        section%young = 100d0
        section%shear = 40d0
        section%area = 3d0
        section%iy = 2d0
        section%iz = 4d0
        section%torsion_constant = 1.5d0
        section%shear_area_y = 2d0
        section%shear_area_z = 1d0
        section%orientation = [0d0,1d0,0d0]
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_mass_and_dynamics(formulation)
        !! Check rigid-motion inertia and an analytical axial transient.
        integer, intent(in) :: formulation
            !! Beam formulation under test.
        type(mesh) :: model
        type(beam_section) :: section
        type(beam_dynamic_problem) :: problem
        type(csr_matrix) :: mass
        type(constraint_manager) :: constraints
        type(csr_gmres_solver) :: linear
        type(newton_solver) :: newton
        type(generalized_alpha_options) :: options
        type(generalized_alpha_info) :: info
        type(bdf) :: bdf_solver
        real(real64), allocatable :: dense(:,:), times(:), us(:,:), &
            vs(:,:), accelerations(:,:)
        real(real64) :: velocity(12), displacement(12), acceleration(12), &
            force(12), omega, expected
        integer :: i, status
        character(:), allocatable :: error

        call setup(model,section)
        call assemble_beam_mass_3d(model,[section],formulation,[2d0],mass,error)
        call require(error == '', 'assemble consistent beam mass: '//error)
        dense = csr_to_dense(mass)
        call require(maxval(abs(dense-transpose(dense))) < 1d-11, &
            'beam mass is symmetric')
        if (formulation == beam_euler_bernoulli) then
            expected = 2d0*section%area*2d0*156d0/420d0 + &
                2d0*section%iz*6d0/(5d0*2d0)
            call require(abs(dense(2,2)-expected) < 1d-10, &
                'Euler--Bernoulli bending and rotary consistent mass')
        end if
        do i = 1, 3
            velocity = 0d0
            velocity(i) = 1d0
            velocity(i+6) = 1d0
            call require(abs(dot_product(velocity,matmul(dense,velocity))- &
                2d0*section%area*2d0) < 1d-10, &
                'uniform translational inertia')
        end do
        velocity = 0d0
        velocity(6) = 1d0
        velocity(8) = 2d0
        velocity(12) = 1d0
        expected = 2d0*(section%area*2d0**3/3d0+section%iz*2d0)
        call require(abs(dot_product(velocity,matmul(dense,velocity))- &
            expected) < 1d-10, 'rigid beam rotation includes rotary inertia')
        velocity = 0d0
        velocity(4) = 1d0
        velocity(10) = 1d0
        expected = 2d0*(section%iy+section%iz)*2d0
        call require(abs(dot_product(velocity,matmul(dense,velocity))- &
            expected) < 1d-10, 'torsional mass uses polar area moment')
        call assemble_beam_3d(model,[section],formulation,problem%stiffness, &
            problem%load,error)
        call require(error == '', 'assemble dynamic stiffness: '//error)
        allocate(ramp_load :: problem%varying_load)
        call problem%residual(0.25d0,spread(0d0,1,12),force,status,error)
        call require(error == '' .and. status == nonlinear_ok .and. &
            abs(force(7)+0.5d0) < 1d-12, 'time-dependent beam load')
        deallocate(problem%varying_load)
        call constraints%initialize_relations(12,[1,2,3,4,5,6,8,9,10,11,12], &
            spread(0d0,1,11),spread(1,1,12),[integer ::], &
            [real(real64) ::],error)
        call require(error == '', 'initialize dynamic beam constraints: '//error)
        displacement = 0d0
        displacement(7) = 0.01d0
        velocity = 0d0
        acceleration = 0d0
        omega = sqrt(3d0*section%young/(2d0*2d0**2))
        acceleration(7) = -omega**2*displacement(7)
        linear%relative_tolerance = 1d-12
        newton%absolute_tolerance = 1d-11
        options%adaptive = .false.
        options%step = 1d0/1024d0
        call integrate_generalized_alpha(problem,mass,constraints,linear, &
            newton,options,[0d0,0.125d0],displacement,velocity,acceleration, &
            times,us,vs,accelerations,info,error)
        call require(error == '', 'integrate beam generalized-alpha: '//error)
        expected = 0.01d0*cos(omega*0.125d0)
        call require(abs(us(7,size(times))-expected) < 1d-7, &
            'beam axial oscillator trajectory')
        call bdf_solver%set_absolute_tolerance(1d-10)
        call bdf_solver%set_relative_tolerance(1d-9)
        call integrate_bdf_dynamics(problem,mass,constraints,bdf_solver, &
            [0d0,0.125d0],displacement,velocity,times,us,vs,error)
        call require(error == '', 'integrate beam BDF: '//error)
        call require(abs(us(7,size(times))-expected) < 1d-7, &
            'BDF beam axial oscillator trajectory')
        i = problem%stiffness%column_indices(1)
        problem%stiffness%column_indices(1) = 13
        call problem%residual(0d0,displacement,force,status,error)
        call require(index(error,'stiffness') > 0, &
            'reject a pattern corrupted after earlier evaluations')
        problem%stiffness%column_indices(1) = i
        call problem%residual(0d0,displacement,force,status,error)
        call require(error == '', 'accept the restored pattern: '//error)
        call assemble_beam_mass_3d(model,[section],formulation,[0d0],mass,error)
        call require(index(error,'density') > 0, 'reject invalid beam density')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_cantilever(formulation)
        !! Check analytical tip deflections, torsion, and rigid-body modes.
        integer, intent(in) :: formulation
            !! Beam formulation under test.
        type(mesh) :: model
        type(beam_section) :: section
        type(csr_matrix) :: matrix
        type(beam_end_report) :: recovered
        real(real64), allocatable :: rhs(:), solution(:), dense(:,:)
        real(real64) :: expected_y, expected_z, rigid(12)
        integer :: i
        character(:), allocatable :: error

        call setup(model,section)
        call assemble_beam_3d(model,[section],formulation,matrix,rhs,error)
        call require(error == '', 'assemble cantilever: '//error)
        dense = csr_to_dense(matrix)
        call require(maxval(abs(dense-transpose(dense))) < 1d-12, &
            'beam stiffness is symmetric')
        do i = 1, 3
            rigid = 0d0
            rigid(i) = 1d0
            rigid(i+6) = 1d0
            call require(maxval(abs(matmul(dense,rigid))) < 1d-10, &
                'rigid beam translation produces no force')
            rigid = 0d0
            rigid(i+3) = 1d0
            rigid(i+9) = 1d0
            if (i == 2) rigid(9) = -2d0
            if (i == 3) rigid(8) = 2d0
            call require(maxval(abs(matmul(dense,rigid))) < 1d-10, &
                'rigid beam rotation produces no force')
        end do
        rhs(8) = 1d0
        rhs(9) = 1d0
        rhs(10) = 1d0
        call solve_cantilever(matrix,rhs,solution)
        call recover_beam_end_results( &
            model, &
            [section], &
            formulation, &
            solution, &
            recovered, &
            error &
        )
        call require(error == '', 'recover beam end results: '//error)
        call require(all(recovered%valid), 'beam result cell is valid')
        call require(maxval(abs(recovered%actions(:,2,1)- &
            [0d0,1d0,1d0,1d0,0d0,0d0])) < 1d-10, &
            'beam tip section actions match applied loads')
        call require(maxval(abs(recovered%actions(:,1,1)- &
            [0d0,1d0,1d0,1d0,-2d0,2d0])) < 1d-10, &
            'beam root actions include bending moments')
        call require(abs(recovered%strains(5,1,1)+ &
            2d0/(section%young*section%iy)) < 1d-10 .and. &
            abs(recovered%strains(6,1,1)- &
            2d0/(section%young*section%iz)) < 1d-10, &
            'beam root curvatures match bending moments')
        if (formulation == beam_timoshenko) then
            call require(maxval(abs(recovered%strains(2,:,1)- &
                1d0/(section%shear*section%shear_area_y))) < 1d-10 .and. &
                maxval(abs(recovered%strains(3,:,1)- &
                1d0/(section%shear*section%shear_area_z))) < 1d-10, &
                'Timoshenko shear strains match section shear forces')
        else
            call require(maxval(abs(recovered%strains(2:3,:,1))) < 1d-10, &
                'Euler-Bernoulli transverse shear strains vanish')
        end if
        expected_y = 8d0/(3d0*section%young*section%iz)
        expected_z = 8d0/(3d0*section%young*section%iy)
        if (formulation == beam_timoshenko) then
            expected_y = expected_y+2d0/(section%shear*section%shear_area_y)
            expected_z = expected_z+2d0/(section%shear*section%shear_area_z)
        end if
        call require(abs(solution(8)-expected_y) < 1d-10, &
            'cantilever y tip displacement')
        call require(abs(solution(9)-expected_z) < 1d-10, &
            'cantilever z tip displacement')
        call require(abs(solution(10)-2d0/(section%shear* &
            section%torsion_constant)) < 1d-10, 'cantilever torsion')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_thermal()
        !! Test free thermal expansion and thermal bending resultants.
        type(mesh) :: model
        type(beam_section) :: section
        type(csr_matrix) :: matrix
        type(beam_end_report) :: recovered
        real(real64), allocatable :: rhs(:), solution(:)
        real(real64) :: thermal(4,1)
        integer :: formulation
        character(:), allocatable :: error

        call setup(model,section)
        thermal(:,1) = [3d0,0d0,2d0,4d0]
        do formulation = beam_timoshenko, beam_euler_bernoulli
            call assemble_beam_3d(model,[section],formulation,matrix,rhs, &
                error,thermal)
            call require(error == '', 'assemble thermal beam: '//error)
            call solve_cantilever(matrix,rhs,solution)
            call require(abs(solution(7)-thermal(1,1)*2d0/ &
                (section%young*section%area)) < 1d-10, &
                'free axial thermal extension')
            call require(abs(solution(11)-thermal(3,1)*2d0/ &
                (section%young*section%iy)) < 1d-10 .and. &
                abs(solution(9)+thermal(3,1)*2d0/ &
                (section%young*section%iy)) < 1d-10, &
                'free thermal bending about local y')
            call require(abs(solution(12)-thermal(4,1)*2d0/ &
                (section%young*section%iz)) < 1d-10 .and. &
                abs(solution(8)-thermal(4,1)*2d0/ &
                (section%young*section%iz)) < 1d-10, &
                'free thermal bending about local z')
            call recover_beam_end_results( &
                model, &
                [section], &
                formulation, &
                solution, &
                recovered, &
                error, &
                thermal_resultants=thermal &
            )
            call require(error == '', 'recover thermal beam: '//error)
            call require(maxval(abs(recovered%actions)) < 1d-10, &
                'free thermal beam has zero recovered end actions')
            call require(maxval(abs(recovered%strains(1,:,1)- &
                thermal(1,1)/(section%young*section%area))) < 1d-10, &
                'free thermal beam retains kinematic axial strain')
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_rotation()
        !! Rotate a beam in space and verify its local axes and load response.
        type(mesh) :: model
        type(beam_section) :: section
        type(csr_matrix) :: matrix
        real(real64), allocatable :: rhs(:), solution(:)
        real(real64) :: expected
        character(:), allocatable :: error

        call setup(model,section)
        model%coordinates(:,2) = [0d0,2d0,0d0]
        section%orientation = [0d0,0d0,1d0]
        call assemble_beam_3d(model,[section],beam_timoshenko,matrix,rhs,error)
        call require(error == '', 'assemble rotated beam: '//error)
        rhs(9) = 1d0
        call solve_cantilever(matrix,rhs,solution)
        expected = 8d0/(3d0*section%young*section%iz) + &
            2d0/(section%shear*section%shear_area_y)
        call require(abs(solution(9)-expected) < 1d-10 .and. &
            abs(solution(8)) < 1d-10, 'rotated local-y deflection')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_multiple_elements()
        !! Check per-cell section and thermal data on a connected two-cell beam.
        type(mesh) :: model
        type(beam_section) :: sections(3)
        type(csr_matrix) :: matrix
        real(real64), allocatable :: rhs(:), solution(:)
        real(real64) :: thermal(4,3), exact
        character(:), allocatable :: error

        call setup(model,sections(1))
        sections(2) = sections(1)
        sections(3) = sections(1)
        sections(3)%young = 2d0*sections(1)%young
        model%coordinates = reshape([0d0,0d0,0d0,1d0,0d0,0d0, &
            2d0,0d0,0d0],[3,3])
        model%node_ids = [10_int64,20_int64,30_int64]
        model%cell_ids = [90_int64,100_int64,110_int64]
        model%cell_types = [cell_point,cell_line,cell_line]
        model%offsets = [1,2,4,6]
        model%connectivity = [1,1,2,2,3]
        thermal = 0d0
        thermal(1,2) = 2d0
        thermal(1,3) = 4d0
        call assemble_beam_3d(model,sections,beam_timoshenko,matrix,rhs, &
            error,thermal)
        call require(error == '', 'assemble per-cell beams: '//error)
        call solve_cantilever(matrix,rhs,solution)
        exact = 2d0/(sections(2)%young*sections(2)%area) + &
            4d0/(sections(3)%young*sections(3)%area)
        call require(abs(solution(13)-exact) < 1d-10, &
            'cell-indexed thermal resultants and sections')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_slender()
        !! Check Timoshenko converges to Euler--Bernoulli without locking.
        type(mesh) :: model
        type(beam_section) :: section
        type(csr_matrix) :: matrix
        real(real64), allocatable :: rhs(:), solution(:)
        real(real64) :: expected
        character(:), allocatable :: error

        call setup(model,section)
        model%coordinates(1,2) = 100d0
        call assemble_beam_3d(model,[section],beam_timoshenko,matrix,rhs,error)
        call require(error == '', 'assemble slender beam: '//error)
        rhs(8) = 1d0
        call solve_cantilever(matrix,rhs,solution)
        expected = 100d0**3/(3d0*section%young*section%iz) + &
            100d0/(section%shear*section%shear_area_y)
        call require(abs(solution(8)/expected-1d0) < 1d-8, &
            'slender Timoshenko cantilever avoids shear locking')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_invalid()
        !! Verify invalid geometry and section data report failures.
        type(mesh) :: model
        type(beam_section) :: section
        type(csr_matrix) :: matrix
        real(real64), allocatable :: rhs(:)
        character(:), allocatable :: error

        call setup(model,section)
        section%orientation = [1d0,0d0,0d0]
        call assemble_beam_3d(model,[section],beam_timoshenko,matrix,rhs,error)
        call require(index(error,'parallel') > 0 .and. .not. allocated(rhs), &
            'reject parallel section orientation')
        section%orientation = [0d0,1d0,0d0]
        section%shear_area_y = 0d0
        call assemble_beam_3d(model,[section],beam_timoshenko,matrix,rhs,error)
        call require(index(error,'shear') > 0 .and. .not. allocated(rhs), &
            'reject missing Timoshenko shear area')
        call assemble_beam_3d(model,[section],beam_euler_bernoulli, &
            matrix,rhs,error)
        call require(error == '', 'Euler--Bernoulli does not need shear area')
        model%coordinates(:,2) = model%coordinates(:,1)
        call assemble_beam_3d(model,[section],beam_euler_bernoulli, &
            matrix,rhs,error)
        call require(index(error,'length') > 0 .and. .not. allocated(rhs), &
            'reject zero-length beam')
        model%coordinates(1,2) = 2d0
        call assemble_beam_3d(model,[section],beam_euler_bernoulli, &
            matrix,rhs,error,reshape([1d0,2d0,3d0],[3,1]))
        call require(index(error,'shape') > 0 .and. .not. allocated(rhs), &
            'reject invalid thermal resultant dimensions')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine solve_cantilever(matrix, rhs, solution)
        !! Clamp the first beam node and solve the resulting linear system.
        type(csr_matrix), intent(in) :: matrix
            !! Unconstrained beam matrix.
        real(real64), intent(in) :: rhs(:)
            !! Nodal forces and moments.
        real(real64), allocatable, intent(out) :: solution(:)
            !! Solved displacements and rotations.
        type(csr_matrix) :: constrained
        type(csr_gmres_solver) :: solver
        type(iterative_solver_info) :: info
        real(real64), allocatable :: constrained_rhs(:)
        character(:), allocatable :: error

        call apply_dirichlet_dofs(matrix,rhs,[1,2,3,4,5,6], &
            [0d0,0d0,0d0,0d0,0d0,0d0],constrained,constrained_rhs,error)
        call require(error == '', 'apply cantilever clamp: '//error)
        solver%relative_tolerance = 1d-12
        solver%absolute_tolerance = 1d-13
        call solver%solve(constrained,constrained_rhs,solution,info,error)
        call require(error == '' .and. info%converged, &
            'solve cantilever: '//error)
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
