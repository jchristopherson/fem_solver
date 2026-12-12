! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program beam_cantilever
    !! Solve a 3D Timoshenko cantilever with thermal axial expansion.
    use iso_fortran_env, only : real64, int64
    use linalg_sparse, only : csr_matrix
    use fem_kernel, only : mesh, cell_line, apply_dirichlet_dofs, &
        csr_gmres_solver, iterative_solver_info
    use fem_physics, only : beam_section, beam_timoshenko, assemble_beam_3d
    implicit none
    type(mesh) :: model
    type(beam_section) :: section
    type(csr_matrix) :: matrix, constrained
    type(csr_gmres_solver) :: solver
    type(iterative_solver_info) :: info
    real(real64), allocatable :: rhs(:), constrained_rhs(:), solution(:)
    real(real64) :: thermal(4,1), expected
    character(:), allocatable :: error

    model%coordinates = reshape([0d0,0d0,0d0,1d0,0d0,0d0],[3,2])
    model%node_ids = [10_int64,20_int64]
    model%cell_ids = [100_int64]
    model%cell_types = [cell_line]
    model%offsets = [1,3]
    model%connectivity = [1,2]

    section%young = 200d9
    section%shear = 80d9
    section%area = 1d-2
    section%iy = 8d-6
    section%iz = 8d-6
    section%torsion_constant = 1.4d-5
    section%shear_area_y = 5d-3
    section%shear_area_z = 5d-3
    section%orientation = [0d0,1d0,0d0]

    ! A uniform temperature change produces the section resultant E*A*alpha*dT.
    thermal(:,1) = [section%young*section%area*12d-6*50d0,0d0,0d0,0d0]
    call assemble_beam_3d(model,[section],beam_timoshenko,matrix,rhs,error, &
        thermal)
    call check(error)
    rhs(8) = rhs(8)-1000d0
    call apply_dirichlet_dofs(matrix,rhs,[1,2,3,4,5,6], &
        [0d0,0d0,0d0,0d0,0d0,0d0],constrained,constrained_rhs,error)
    call check(error)
    solver%relative_tolerance = 1d-12
    call solver%solve(constrained,constrained_rhs,solution,info,error)
    call check(error)
    expected = -1000d0*(1d0/(3d0*section%young*section%iz) + &
        1d0/(section%shear*section%shear_area_y))
    if (abs(solution(8)-expected) > 1d-10 .or. &
        abs(solution(7)-12d-6*50d0) > 1d-10) &
        error stop 'Beam solution does not match the analytical cantilever'
    write(*,'(a,es14.6)') 'Axial tip displacement: ',solution(7)
    write(*,'(a,es14.6)') 'Transverse tip displacement: ',solution(8)
contains
! ------------------------------------------------------------------------------
    subroutine check(message)
        !! Stop with the reported diagnostic if an operation fails.
        character(*), intent(in) :: message
            !! Empty on success, otherwise a diagnostic.

        if (len(message) /= 0) error stop message
    end subroutine
end program
