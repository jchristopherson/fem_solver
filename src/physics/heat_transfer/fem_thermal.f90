! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_thermal
    !! Thermal conduction and transient heat transfer.
    use iso_fortran_env, only : real64
    use linalg_sparse, only : csr_matrix
    use diffeq, only : ode_integrator
    use fem_mesh, only : mesh
    use fem_constraints, only : constraint_manager
    use fem_boundary_conditions, only : neumann_condition, robin_condition
    use fem_diffusion, only : scalar_diffusion_data, tensor_diffusion_data, &
        tensor_diffusion_data_3d, assemble_diffusion_with_fields, &
        assemble_diffusion_with_tensor, assemble_diffusion_with_tensor_3d
    use fem_diffusion_transient, only : transient_diffusion_problem, &
        solve_transient_diffusion
    implicit none
    private
    public :: thermal_problem, assemble_thermal_conduction
    public :: solve_transient_thermal

    type :: thermal_problem
        !! Data for steady or transient heat conduction.
        type(mesh) :: model
            !! Reference planar or spatial mesh.
        class(scalar_diffusion_data), allocatable :: capacity, source
            !! Volumetric heat capacity and volumetric heat source.
        class(scalar_diffusion_data), allocatable :: conductivity
            !! Isotropic thermal conductivity.
        class(tensor_diffusion_data), allocatable :: tensor
            !! Planar anisotropic thermal conductivity.
        class(tensor_diffusion_data_3d), allocatable :: tensor_3d
            !! Spatial anisotropic thermal conductivity.
        character(:), allocatable :: field_name
            !! Temperature field name matched to boundary conditions.
        logical :: constant_capacity = .false.
            !! Declare that CAPACITY does not vary with time.
        logical :: constant_conductivity = .false.
            !! Declare that the conductivity and the Robin A and B
            !! coefficients do not vary with time.
        logical :: constant_load = .false.
            !! Declare that SOURCE, the Neumann fluxes, and all Robin data do
            !! not vary with time.
    end type
contains
! ------------------------------------------------------------------------------
    subroutine assemble_thermal_conduction(problem, time, matrix, rhs, error, &
        neumann, robin, boundary_degree, volume_degree)
        !! Assemble steady heat conduction without applying essential data.
        type(thermal_problem), intent(in) :: problem
            !! Thermal material, source, and mesh data.
        real(real64), intent(in) :: time
            !! Evaluation time passed to material and boundary data.
        type(csr_matrix), intent(out) :: matrix
            !! Assembled conductivity matrix, empty on failure.
        real(real64), allocatable, intent(out) :: rhs(:)
            !! Assembled heat-source and natural-load vector.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(neumann_condition), optional, intent(in) :: neumann(:)
            !! Applied outward heat-flux descriptions.
        type(robin_condition), optional, intent(in) :: robin(:)
            !! Applied convective or mixed heat-transfer descriptions.
        integer, optional, intent(in) :: boundary_degree
            !! Boundary quadrature degree, 2 through 13.
        integer, optional, intent(in) :: volume_degree
            !! Volume quadrature degree, 2 through 13.
        integer :: models

        call validate_thermal_problem(problem,error,.false.)
        if (len(error) /= 0) return
        models = count([allocated(problem%conductivity), &
            allocated(problem%tensor),allocated(problem%tensor_3d)])
        if (models /= 1) then
            error = 'Allocate exactly one thermal conductivity model'
            return
        end if
        if (allocated(problem%conductivity)) then
            call assemble_diffusion_with_fields(problem%model, &
                problem%conductivity,problem%source,problem%field_name,time, &
                matrix,rhs,error,neumann,robin,boundary_degree,volume_degree)
        else if (allocated(problem%tensor)) then
            call assemble_diffusion_with_tensor(problem%model,problem%tensor, &
                problem%source,problem%field_name,time,matrix,rhs,error, &
                neumann,robin,boundary_degree,volume_degree)
        else
            call assemble_diffusion_with_tensor_3d(problem%model, &
                problem%tensor_3d,problem%source,problem%field_name,time, &
                matrix,rhs,error,neumann,robin,boundary_degree,volume_degree)
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine solve_transient_thermal(problem, constraints, times, initial, &
        solver, output_times, temperatures, error, neumann, robin, &
        boundary_degree, volume_degree)
        !! Integrate transient heat conduction with a configured integrator.
        type(thermal_problem), intent(in) :: problem
            !! Thermal material, source, and mesh data.
        type(constraint_manager), intent(in) :: constraints
            !! Fixed affine temperature constraints.
        real(real64), intent(in) :: times(:)
            !! Increasing integration time grid.
        real(real64), intent(in) :: initial(:)
            !! Constraint-consistent initial nodal temperatures.
        class(ode_integrator), intent(inout) :: solver
            !! BDF or ROSENBROCK controls and diagnostics. ROSENBROCK requires
            !! a capacity that is known not to vary with time.
        real(real64), allocatable, intent(out) :: output_times(:)
            !! Output times, unallocated on failure.
        real(real64), allocatable, intent(out) :: temperatures(:,:)
            !! Full nodal temperatures, one column per output time.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(neumann_condition), optional, intent(in) :: neumann(:)
            !! Applied outward heat-flux descriptions.
        type(robin_condition), optional, intent(in) :: robin(:)
            !! Applied convective or mixed heat-transfer descriptions.
        integer, optional, intent(in) :: boundary_degree
            !! Boundary quadrature degree, 2 through 13.
        integer, optional, intent(in) :: volume_degree
            !! Volume quadrature degree, 2 through 13.
        type(transient_diffusion_problem) :: diffusion
        integer :: models

        call validate_thermal_problem(problem,error,.true.)
        if (len(error) /= 0) return
        models = count([allocated(problem%conductivity), &
            allocated(problem%tensor),allocated(problem%tensor_3d)])
        if (models /= 1) then
            error = 'Allocate exactly one thermal conductivity model'
            return
        end if
        diffusion%model = problem%model
        diffusion%capacity = problem%capacity
        diffusion%source = problem%source
        diffusion%field_name = problem%field_name
        if (allocated(problem%conductivity)) &
            diffusion%conductivity = problem%conductivity
        if (allocated(problem%tensor)) diffusion%tensor = problem%tensor
        if (allocated(problem%tensor_3d)) &
            diffusion%tensor_3d = problem%tensor_3d
        if (present(neumann)) diffusion%neumann = neumann
        if (present(robin)) diffusion%robin = robin
        if (present(boundary_degree)) &
            diffusion%boundary_degree = boundary_degree
        if (present(volume_degree)) diffusion%volume_degree = volume_degree
        diffusion%constant_capacity = problem%constant_capacity
        diffusion%constant_conductivity = problem%constant_conductivity
        diffusion%constant_load = problem%constant_load
        call solve_transient_diffusion(diffusion,constraints,times,initial, &
            solver,output_times,temperatures,error)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine validate_thermal_problem(problem, error, require_capacity)
        !! Check required thermal data before dispatching to diffusion.
        type(thermal_problem), intent(in) :: problem
            !! Problem data to validate.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        logical, intent(in) :: require_capacity
            !! True for transient heat transfer.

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
        if (require_capacity .and. .not. allocated(problem%capacity)) &
            error = 'Thermal capacity must be allocated for transient heat transfer'
    end subroutine
end module
