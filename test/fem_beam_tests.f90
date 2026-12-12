! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program fem_beam_tests
    !! Test spatial small-strain beam mechanics and thermal loads.
    use iso_fortran_env, only : real64, int64
    use linalg_sparse, only : csr_matrix, csr_to_dense
    use fem_kernel, only : mesh, cell_line, cell_point, apply_dirichlet_dofs, &
        csr_gmres_solver, iterative_solver_info
    use fem_physics, only : beam_section, beam_timoshenko, &
        beam_euler_bernoulli, assemble_beam_3d
    implicit none

    call test_cantilever(beam_timoshenko)
    call test_cantilever(beam_euler_bernoulli)
    call test_thermal()
    call test_rotation()
    call test_multiple_elements()
    call test_slender()
    call test_invalid()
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
    subroutine test_cantilever(formulation)
        !! Check analytical tip deflections, torsion, and rigid-body modes.
        integer, intent(in) :: formulation
            !! Beam formulation under test.
        type(mesh) :: model
        type(beam_section) :: section
        type(csr_matrix) :: matrix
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
