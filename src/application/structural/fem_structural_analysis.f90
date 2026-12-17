! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_structural_analysis
    !! Static and modal workflows for small-strain beams and shells.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix
    use fem_mesh, only : mesh
    use fem_constraints, only : constraint_manager
    use fem_linear_solvers, only : linear_system_solver, iterative_solver_info
    use fem_modal, only : modal_options, modal_info, solve_modes
    use fem_beam, only : beam_section, assemble_beam_3d, &
        assemble_beam_mass_3d
    use fem_shell, only : assemble_shell_3d
    use fem_shell_mass, only : assemble_shell_mass_3d
    use fem_elasticity_materials, only : isotropic_elastic_material
    use fem_linear_analysis, only : solve_constrained_linear_system
    use fem_modal_participation, only : modal_participation_report, &
        compute_modal_participation
    implicit none
    private
    public :: solve_beam_static, solve_shell_static
    public :: solve_beam_modes, solve_shell_modes
contains
! ------------------------------------------------------------------------------
    subroutine solve_beam_static(model, sections, formulation, constraints, &
        solver, displacement, info, error, applied_loads, thermal_resultants, &
        temperature_nodes, temperature_gradients)
        !! Assemble and solve a linear static spatial beam model.
        type(mesh), intent(in) :: model
            !! Mesh of straight two-node beam cells.
        type(beam_section), intent(in) :: sections(:)
            !! One beam section or one section per mesh cell.
        integer, intent(in) :: formulation
            !! Timoshenko or Euler--Bernoulli beam formulation.
        type(constraint_manager), intent(in) :: constraints
            !! Affine constraints for six DOFs per node.
        class(linear_system_solver), intent(in) :: solver
            !! Linear solver for the reduced system.
        real(real64), allocatable, intent(out) :: displacement(:)
            !! Full nodal displacement and rotation vector.
        type(iterative_solver_info), intent(out) :: info
            !! Linear solver diagnostics.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), optional, intent(in) :: applied_loads(:)
            !! Additional global nodal force and moment vector.
        real(real64), optional, intent(in) :: thermal_resultants(:,:)
            !! Local thermal section resultants, uniform or per cell.
        real(real64), optional, intent(in) :: temperature_nodes(:)
            !! Nodal beam-axis temperatures.
        real(real64), optional, intent(in) :: temperature_gradients(:,:)
            !! Cartesian nodal temperature gradients.
        type(csr_matrix) :: stiffness
        real(real64), allocatable :: rhs(:)

        info = iterative_solver_info()
        call assemble_beam_3d(model,sections,formulation,stiffness,rhs,error, &
            thermal_resultants=thermal_resultants, &
            temperature_nodes=temperature_nodes, &
            temperature_gradients=temperature_gradients)
        if (len(error) /= 0) return
        call add_applied_loads(rhs,applied_loads,error)
        if (len(error) /= 0) return
        call solve_constrained_linear_system(stiffness,rhs,constraints,solver, &
            displacement,info,error)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine solve_shell_static(model, directors, thickness, materials, &
        constraints, solver, displacement, info, error, applied_loads, &
        temperature_nodes, temperature_gradient_nodes)
        !! Assemble and solve a linear static quadratic director-shell model.
        type(mesh), intent(in) :: model
            !! Mesh consisting of eight-node quadrilateral shell cells.
        real(real64), intent(in) :: directors(:,:)
            !! Unit nodal directors, shape (3, number of nodes).
        real(real64), intent(in) :: thickness(:)
            !! Positive thickness, uniform or per mesh cell.
        type(isotropic_elastic_material), intent(in) :: materials(:)
            !! One isotropic material or one per mesh cell.
        type(constraint_manager), intent(in) :: constraints
            !! Affine constraints for six DOFs per node.
        class(linear_system_solver), intent(in) :: solver
            !! Linear solver for the reduced system.
        real(real64), allocatable, intent(out) :: displacement(:)
            !! Full nodal displacement and rotation vector.
        type(iterative_solver_info), intent(out) :: info
            !! Linear solver diagnostics.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), optional, intent(in) :: applied_loads(:)
            !! Additional global nodal force and moment vector.
        real(real64), optional, intent(in) :: temperature_nodes(:)
            !! Mid-surface nodal temperatures.
        real(real64), optional, intent(in) :: temperature_gradient_nodes(:)
            !! Temperature derivatives along the reference directors.
        type(csr_matrix) :: stiffness
        real(real64), allocatable :: rhs(:)

        info = iterative_solver_info()
        call assemble_shell_3d(model,directors,thickness,materials,stiffness, &
            rhs,error,temperature_nodes=temperature_nodes, &
            temperature_gradient_nodes=temperature_gradient_nodes)
        if (len(error) /= 0) return
        call add_applied_loads(rhs,applied_loads,error)
        if (len(error) /= 0) return
        call solve_constrained_linear_system(stiffness,rhs,constraints,solver, &
            displacement,info,error)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine solve_beam_modes(model, sections, formulation, density, &
        constraints, options, eigenvalues, modes, info, error, participation)
        !! Assemble and solve the linear modal problem for a beam model.
        type(mesh), intent(in) :: model
            !! Mesh of straight two-node beam cells.
        type(beam_section), intent(in) :: sections(:)
            !! One beam section or one section per mesh cell.
        integer, intent(in) :: formulation
            !! Timoshenko or Euler--Bernoulli beam formulation.
        real(real64), intent(in) :: density(:)
            !! Positive mass density, uniform or per mesh cell.
        type(constraint_manager), intent(in) :: constraints
            !! Affine constraints; modal shapes use the homogeneous transform.
        type(modal_options), intent(in) :: options
            !! Eigensolver and shifted linear solver controls.
        real(real64), allocatable, intent(out) :: eigenvalues(:)
            !! Eigenvalues in ascending order, unallocated on failure.
        real(real64), allocatable, intent(out) :: modes(:,:)
            !! Full mass-normalized mode vectors, unallocated on failure.
        type(modal_info), intent(out) :: info
            !! Modal solver diagnostics.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(modal_participation_report), optional, intent(out) :: participation
            !! Translational effective masses and ratios, empty on failure.
        type(csr_matrix) :: stiffness, mass
        real(real64), allocatable :: unused_load(:)

        info = modal_info()
        call assemble_beam_3d(model,sections,formulation,stiffness, &
            unused_load,error)
        if (len(error) /= 0) return
        call assemble_beam_mass_3d(model,sections,formulation,density,mass, &
            error)
        if (len(error) /= 0) return
        call solve_modes(stiffness,mass,constraints,options,eigenvalues,modes, &
            info,error)
        if (len(error) /= 0) return
        if (present(participation)) then
            call compute_modal_participation( &
                mass, modes, 6, 3, participation, error &
            )
            if (len(error) /= 0) then
                deallocate(eigenvalues,modes)
                return
            end if
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine solve_shell_modes(model, directors, thickness, materials, &
        density, constraints, options, eigenvalues, modes, info, error, &
        participation)
        !! Assemble and solve the linear modal problem for a shell model.
        type(mesh), intent(in) :: model
            !! Mesh consisting of eight-node quadrilateral shell cells.
        real(real64), intent(in) :: directors(:,:)
            !! Unit nodal directors, shape (3, number of nodes).
        real(real64), intent(in) :: thickness(:)
            !! Positive thickness, uniform or per mesh cell.
        type(isotropic_elastic_material), intent(in) :: materials(:)
            !! One isotropic material or one per mesh cell.
        real(real64), intent(in) :: density(:)
            !! Positive volume density, uniform or per mesh cell.
        type(constraint_manager), intent(in) :: constraints
            !! Affine constraints; modal shapes use the homogeneous transform.
        type(modal_options), intent(in) :: options
            !! Eigensolver and shifted linear solver controls.
        real(real64), allocatable, intent(out) :: eigenvalues(:)
            !! Eigenvalues in ascending order, unallocated on failure.
        real(real64), allocatable, intent(out) :: modes(:,:)
            !! Full mass-normalized mode vectors, unallocated on failure.
        type(modal_info), intent(out) :: info
            !! Modal solver diagnostics.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(modal_participation_report), optional, intent(out) :: participation
            !! Translational effective masses and ratios, empty on failure.
        type(csr_matrix) :: stiffness, mass
        real(real64), allocatable :: unused_load(:)

        info = modal_info()
        call assemble_shell_3d(model,directors,thickness,materials,stiffness, &
            unused_load,error)
        if (len(error) /= 0) return
        call assemble_shell_mass_3d(model,directors,thickness,density,mass, &
            error)
        if (len(error) /= 0) return
        call solve_modes(stiffness,mass,constraints,options,eigenvalues,modes, &
            info,error)
        if (len(error) /= 0) return
        if (present(participation)) then
            call compute_modal_participation( &
                mass, modes, 6, 3, participation, error &
            )
            if (len(error) /= 0) then
                deallocate(eigenvalues,modes)
                return
            end if
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine add_applied_loads(rhs, applied_loads, error)
        !! Add and validate a full global nodal load vector.
        real(real64), intent(inout) :: rhs(:)
            !! Assembled thermal or zero load vector.
        real(real64), optional, intent(in) :: applied_loads(:)
            !! Additional nodal loads in global DOF order.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.

        error = ''
        if (.not. present(applied_loads)) return
        if (size(applied_loads) /= size(rhs) .or. &
            .not. all(ieee_is_finite(applied_loads))) then
            error = 'Applied structural loads have invalid dimensions or values'
            return
        end if
        rhs = rhs+applied_loads
        if (.not. all(ieee_is_finite(rhs))) &
            error = 'Combined structural load vector is nonfinite'
    end subroutine
end module
