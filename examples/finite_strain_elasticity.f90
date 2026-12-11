! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program finite_strain_elasticity
    !! Solve a plane-stress St. Venant--Kirchhoff tension patch.
    use iso_fortran_env, only : real64, int64
    use fem_kernel, only : cell_quadrilateral, cell_line, &
        constant_boundary_value, constraint_manager, csr_gmres_solver, &
        newton_solver, nonlinear_solver_info
    use fem_physics, only : finite_strain_problem, plane_stress
    implicit none
    type(finite_strain_problem) :: problem
    type(constraint_manager) :: constraints
    type(csr_gmres_solver) :: linear
    type(newton_solver) :: solver
    type(nonlinear_solver_info) :: info
    real(real64) :: displacement(8), lateral, traction
    real(real64), allocatable :: residual(:)
    character(:), allocatable :: error

    ! The line identifies the right edge, where the traction is a dead load
    ! per unit reference area. Connectivity uses node positions, not IDs.
    problem%model%coordinates = reshape([0d0,0d0,0d0, 1d0,0d0,0d0, &
        1d0,1d0,0d0, 0d0,1d0,0d0],[3,4])
    problem%model%node_ids = [1_int64,2_int64,3_int64,4_int64]
    problem%model%cell_ids = [10_int64,20_int64]
    problem%model%cell_types = [cell_quadrilateral,cell_line]
    problem%model%offsets = [1,5,7]
    problem%model%connectivity = [1,2,3,4,2,3]
    problem%dimension = 2
    problem%formulation = plane_stress
    problem%thickness = 1d0
    problem%field_name = 'u'
    allocate(problem%isotropic(1),problem%traction(1))
    problem%isotropic(1)%young = 100d0
    problem%isotropic(1)%poisson = 0.25d0

    ! For axial stretch 1.5, Sxx=E*(1.5**2-1)/2 and Pxx=1.5*Sxx.
    traction = 1.5d0*100d0*(1.5d0**2-1d0)/2d0
    problem%traction(1)%field_name = 'u'
    problem%traction(1)%component = 1
    problem%traction(1)%target_ids = [20_int64]
    problem%traction(1)%flux = constant_boundary_value(traction)

    ! Fix horizontal displacement on the left and vertical displacement
    ! along the bottom. The remaining DOFs can contract freely.
    call constraints%initialize_relations(8,[1,2,4,7],[0d0,0d0,0d0,0d0], &
        [1,1,1,1,1],[integer ::],[real(real64) ::],error)
    call check(error)
    linear%relative_tolerance = 1d-12
    solver%relative_tolerance = 1d-11
    displacement = 0d0
    call solver%solve(problem,linear,constraints,displacement,info,error, &
        residual)
    call check(error)

    ! The returned full residual includes the support reactions.
    lateral = sqrt(1d0-0.25d0*(1.5d0**2-1d0))-1d0
    if (.not. info%converged .or. &
        maxval(abs(displacement(1::2)- &
        0.5d0*problem%model%coordinates(1,:))) > 1d-9 .or. &
        maxval(abs(displacement(2::2)- &
        lateral*problem%model%coordinates(2,:))) > 1d-9) &
        error stop 'Finite-strain solution does not match the analytical patch'
    write(*,'(a,i0,a,i0)') 'Newton iterations: ',info%iterations, &
        ', rejected trials: ',info%rejected_trials
    write(*,'(a,es14.6)') 'Total horizontal reaction: ',sum(residual(1::2))
contains
    subroutine check(message)
        !! Stop if an API call reports an error.
        character(*), intent(in) :: message
            !! Empty on success, otherwise a diagnostic.
        if (len(message) /= 0) error stop message
    end subroutine
end program
