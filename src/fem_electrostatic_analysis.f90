! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_electrostatic_analysis
    !! End-to-end linear dielectric electrostatic analysis.
    use iso_fortran_env, only : real64
    use linalg_sparse, only : csr_matrix
    use fem_constraints, only : constraint_manager
    use fem_linear_solvers, only : linear_system_solver, iterative_solver_info
    use fem_boundary_conditions, only : neumann_condition, robin_condition
    use fem_electrostatics, only : electrostatic_problem, &
        electrostatic_field_report, assemble_electrostatic_potential, &
        report_electrostatic_fields
    use fem_linear_analysis, only : solve_constrained_linear_system
    implicit none
    private
    public :: solve_electrostatics
contains
! ------------------------------------------------------------------------------
    subroutine solve_electrostatics(problem, constraints, solver, time, &
        potential, fields, info, error, neumann, robin, boundary_degree, &
        volume_degree)
        !! Assemble, solve, and recover fields for a dielectric model.
        type(electrostatic_problem), intent(in) :: problem
            !! Mesh, dielectric permittivity, and free-charge data.
        type(constraint_manager), intent(in) :: constraints
            !! Affine constraints for one potential DOF per mesh node.
        class(linear_system_solver), intent(in) :: solver
            !! Solver for the reduced sparse system.
        real(real64), intent(in) :: time
            !! Finite evaluation time passed to material data.
        real(real64), allocatable, intent(out) :: potential(:)
            !! Nodal electric potential, unallocated on failure.
        type(electrostatic_field_report), intent(out) :: fields
            !! Electric field and displacement at volume quadrature points.
        type(iterative_solver_info), intent(out) :: info
            !! Linear solver diagnostics.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        type(neumann_condition), optional, intent(in) :: neumann(:)
            !! Prescribed outward electric-displacement flux.
        type(robin_condition), optional, intent(in) :: robin(:)
            !! Generalized potential/displacement boundary data.
        integer, optional, intent(in) :: boundary_degree
            !! Boundary quadrature degree, 2 through 13.
        integer, optional, intent(in) :: volume_degree
            !! Volume quadrature degree, 2 through 13.
        type(csr_matrix) :: matrix
        real(real64), allocatable :: rhs(:), full_potential(:)
        type(electrostatic_field_report) :: recovered_fields

        info = iterative_solver_info()
        call assemble_electrostatic_potential(problem,time,matrix,rhs,error, &
            neumann,robin,boundary_degree,volume_degree)
        if (len(error) /= 0) return
        call solve_constrained_linear_system(matrix,rhs,constraints,solver, &
            full_potential,info,error)
        if (len(error) /= 0) return
        call report_electrostatic_fields(problem,full_potential,time, &
            recovered_fields,error,neumann,robin,boundary_degree,volume_degree)
        if (len(error) /= 0) return
        call move_alloc(full_potential,potential)
        fields = recovered_fields
    end subroutine
end module
