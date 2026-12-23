! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_thermal_analysis
    !! Application-level steady-state thermal conduction workflows.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix
    use fem_constraints, only : constraint_manager
    use fem_linear_solvers, only : linear_system_solver, iterative_solver_info
    use fem_boundary_conditions, only : neumann_condition, robin_condition
    use fem_thermal, only : thermal_problem, assemble_thermal_conduction
    use fem_diffusion, only : diffusion_report, report_diffusion
    use fem_diffusion_neumann, only : solve_diffusion_neumann
    use fem_linear_analysis, only : solve_constrained_linear_system
    implicit none
    private
    public :: solve_steady_thermal
    public :: report_thermal_state
contains
! ------------------------------------------------------------------------------
    subroutine solve_steady_thermal(problem, solver, time, temperature, report, &
        info, error, constraints, neumann, robin, boundary_degree, volume_degree, &
        gauge_node_ids, gauge_values, compatibility_tolerance, fixed_dofs)
        !! Assemble, solve, and report a steady thermal-conduction problem.
        type(thermal_problem), intent(in) :: problem
            !! Thermal mesh, source, field name, and conductivity data.
        class(linear_system_solver), intent(in) :: solver
            !! Linear solver for the reduced or gauge-pinned system.
        real(real64), intent(in) :: time
            !! Finite evaluation time passed to thermal data.
        real(real64), allocatable, intent(out) :: temperature(:)
            !! Nodal temperature in mesh node order, unallocated on failure.
        type(diffusion_report), intent(out) :: report
            !! Heat-flux samples and weak-form conservation quantities.
        type(iterative_solver_info), intent(out) :: info
            !! Linear solver diagnostics.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        type(constraint_manager), optional, intent(in) :: constraints
            !! Affine constraints; omit for unconstrained Robin or Neumann solves.
        type(neumann_condition), optional, intent(in) :: neumann(:)
            !! Applied natural thermal-flux descriptions.
        type(robin_condition), optional, intent(in) :: robin(:)
            !! Applied convective or mixed heat-transfer descriptions.
        integer, optional, intent(in) :: boundary_degree
            !! Boundary quadrature degree, 2 through 13.
        integer, optional, intent(in) :: volume_degree
            !! Volume quadrature degree, 2 through 13.
        integer(int64), optional, intent(in) :: gauge_node_ids(:)
            !! External node IDs defining the pure-Neumann temperature gauge.
        real(real64), optional, intent(in) :: gauge_values(:)
            !! Gauge temperatures corresponding to gauge_node_ids.
        real(real64), optional, intent(in) :: compatibility_tolerance
            !! Relative load compatibility tolerance for pure-Neumann solves.
        integer, optional, intent(in) :: fixed_dofs(:)
            !! Prescribed DOFs whose thermal reactions are included in report.
        type(csr_matrix) :: matrix
        real(real64), allocatable :: rhs(:), full_temperature(:)
        type(iterative_solver_info) :: solve_info
        type(diffusion_report) :: recovered_report
        logical :: pure_neumann

        info = iterative_solver_info()
        if (.not. ieee_is_finite(time)) then
            error = 'Thermal evaluation time must be finite'
            return
        end if
        pure_neumann = .true.
        if (present(robin)) pure_neumann = size(robin) == 0
        if (.not. present(constraints)) then
            if (present(fixed_dofs)) then
                if (size(fixed_dofs) > 0) then
                    error = 'Thermal reaction DOFs require prescribed constraints'
                    return
                end if
            end if
            if (.not. pure_neumann .and. &
                (present(gauge_node_ids) .or. present(gauge_values) .or. &
                present(compatibility_tolerance))) then
                error = 'Pure-Neumann gauge options cannot accompany Robin data'
                return
            end if
        else if (present(gauge_node_ids) .or. present(gauge_values) .or. &
            present(compatibility_tolerance)) then
            error = 'Pure-Neumann gauge options cannot accompany constraints'
            return
        end if
        call assemble_thermal_conduction(problem,time,matrix,rhs,error, &
            neumann=neumann,robin=robin,boundary_degree=boundary_degree, &
            volume_degree=volume_degree)
        if (len(error) /= 0) return
        if (present(constraints)) then
            call solve_constrained_linear_system(matrix,rhs,constraints,solver, &
                full_temperature,solve_info,error)
        else if (pure_neumann) then
            call solve_diffusion_neumann(problem%model,matrix,rhs,solver, &
                full_temperature,solve_info,error, &
                gauge_node_ids=gauge_node_ids,gauge_values=gauge_values, &
                compatibility_tolerance=compatibility_tolerance)
        else
            call solver%solve(matrix,rhs,full_temperature,solve_info,error)
        end if
        info = solve_info
        if (len(error) /= 0) return
        call report_thermal_state(problem,full_temperature,time,recovered_report, &
            error,neumann,robin,boundary_degree,volume_degree,fixed_dofs)
        if (len(error) /= 0) return
        call move_alloc(full_temperature,temperature)
        report = recovered_report
    end subroutine
! ------------------------------------------------------------------------------
    subroutine report_thermal_state(problem, temperature, time, report, error, &
        neumann, robin, boundary_degree, volume_degree, fixed_dofs)
        !! Recover heat flux and conservation data, or return a diagnostic.
        type(thermal_problem), intent(in) :: problem
            !! Thermal mesh, source, field name, and conductivity.
        real(real64), intent(in) :: temperature(:)
            !! Nodal temperature in mesh node order.
        real(real64), intent(in) :: time
            !! Evaluation time passed to thermal data.
        type(diffusion_report), intent(out) :: report
            !! Heat-flux samples and weak-form conservation quantities.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(neumann_condition), optional, intent(in) :: neumann(:)
            !! Applied natural thermal-flux descriptions.
        type(robin_condition), optional, intent(in) :: robin(:)
            !! Applied convective or mixed heat-transfer descriptions.
        integer, optional, intent(in) :: boundary_degree
            !! Boundary quadrature degree.
        integer, optional, intent(in) :: volume_degree
            !! Volume quadrature degree.
        integer, optional, intent(in) :: fixed_dofs(:)
            !! Prescribed DOFs whose thermal reactions are reported.
        integer, allocatable :: reactions(:)

        error = ''
        if (.not. allocated(problem%source) .or. &
            .not. allocated(problem%field_name)) then
            error = 'Thermal source and field name must be allocated'
            return
        end if
        if (len(problem%field_name) == 0) then
            error = 'Thermal field name must not be empty'
            return
        end if
        if (count([allocated(problem%conductivity), &
            allocated(problem%tensor),allocated(problem%tensor_3d)]) /= 1) then
            error = 'Allocate exactly one thermal conductivity model'
            return
        end if
        if (.not. ieee_is_finite(time)) then
            error = 'Thermal evaluation time must be finite'
            return
        end if
        if (present(fixed_dofs)) then
            reactions = fixed_dofs
        else
            allocate(reactions(0))
        end if
        if (allocated(problem%conductivity)) then
            call report_diffusion(problem%model,problem%source,temperature, &
                problem%field_name,time,reactions,report,error, &
                conductivity=problem%conductivity,neumann=neumann,robin=robin, &
                boundary_degree=boundary_degree,volume_degree=volume_degree)
        else if (allocated(problem%tensor)) then
            call report_diffusion(problem%model,problem%source,temperature, &
                problem%field_name,time,reactions,report,error, &
                tensor=problem%tensor,neumann=neumann,robin=robin, &
                boundary_degree=boundary_degree,volume_degree=volume_degree)
        else if (allocated(problem%tensor_3d)) then
            call report_diffusion(problem%model,problem%source,temperature, &
                problem%field_name,time,reactions,report,error, &
                tensor_3d=problem%tensor_3d,neumann=neumann,robin=robin, &
                boundary_degree=boundary_degree,volume_degree=volume_degree)
        else
            error = 'Thermal conductivity data is not allocated'
        end if
    end subroutine
end module
