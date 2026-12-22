! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_finite_strain_problem
    !! Adapter between finite-strain assembly and the kernel Newton solver.
    use iso_fortran_env, only : real64
    use linalg_sparse, only : csr_matrix
    use fem_mesh, only : mesh
    use fem_assembly, only : csr_pattern
    use fem_boundary_conditions, only : neumann_condition
    use fem_nonlinear_solvers, only : nonlinear_problem, nonlinear_ok, &
        nonlinear_retry, nonlinear_error
    use fem_elasticity, only : plane_strain, assemble_finite_strain_2d
    use fem_elasticity_3d, only : assemble_finite_strain_3d
    use fem_elasticity_materials, only : isotropic_elastic_material, &
        anisotropic_elastic_material, elasticity_temperature_data
    implicit none
    private
    public :: finite_strain_problem

    type, extends(nonlinear_problem) :: finite_strain_problem
        !! Owns reference data for a finite-strain elasticity solve.
        type(mesh) :: model
            !! Reference planar or solid mesh.
        integer :: dimension = 0
            !! Spatial displacement dimension, either 2 or 3.
        integer :: formulation = plane_strain
            !! For dimension 2, plane_stress or plane_strain.
        real(real64) :: thickness = 1d0
            !! Positive reference thickness for 2D.
        type(isotropic_elastic_material), allocatable :: isotropic(:)
            !! Uniform or cell-indexed isotropic material; exclusive below.
        type(anisotropic_elastic_material), allocatable :: anisotropic(:)
            !! Uniform or cell-indexed anisotropic material; exclusive above.
        real(real64) :: body_force(3) = 0d0
            !! Dead body force per unit reference volume.
        character(:), allocatable :: field_name
            !! Displacement field name.
        real(real64) :: time = 0d0
            !! Prescribed load and temperature evaluation time.
        type(neumann_condition), allocatable :: traction(:)
            !! Dead Cartesian tractions per reference surface area.
        real(real64), allocatable :: temperature_nodes(:)
            !! Optional nodal temperature; exclusive with callback.
        class(elasticity_temperature_data), allocatable :: temperature_function
            !! Optional prescribed temperature callback.
        integer, allocatable :: volume_degree, boundary_degree
            !! Optional volume and boundary quadrature degrees.
        type(csr_pattern), private :: pattern
            !! Tangent structure reused between Newton iterations.
    contains
        procedure :: residual => finite_residual
        procedure :: tangent => finite_tangent
    end type
contains
! ------------------------------------------------------------------------------
    subroutine finite_residual(this, x, residual, status, error)
        !! Evaluate a trial residual without constructing a global tangent.
        class(finite_strain_problem), intent(inout) :: this
            !! Problem data.
        real(real64), intent(in), dimension(:) :: x
            !! Trial nodal displacement.
        real(real64), intent(out), dimension(:) :: residual
            !! Full unconstrained residual on success.
        integer, intent(out) :: status
            !! Kernel status; invalid trial orientation can be retried.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(csr_matrix) :: unused
        real(real64), allocatable :: values(:)
        logical :: retry

        status = nonlinear_error
        if (size(residual) /= size(x)) then
            error = 'Residual and displacement dimensions must match'
            return
        end if
        call evaluate_problem(this,x,unused,values,error,retry,.true.)
        if (len(error) /= 0) then
            if (retry) status = nonlinear_retry
            return
        end if
        residual = values
        status = nonlinear_ok
    end subroutine
! ------------------------------------------------------------------------------
    subroutine finite_tangent(this, x, tangent, error)
        !! Assemble the consistent global tangent at the current iterate.
        class(finite_strain_problem), intent(inout) :: this
            !! Problem data.
        real(real64), intent(in), dimension(:) :: x
            !! Current nodal displacement.
        type(csr_matrix), intent(out) :: tangent
            !! Full consistent tangent, empty on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), allocatable :: residual(:)
        logical :: retry
        call evaluate_problem(this,x,tangent,residual,error,retry,.false.)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine evaluate_problem(this, x, tangent, residual, error, retry, &
        residual_only)
        !! Dispatch the selected dimensionality and material type.
        class(finite_strain_problem), intent(inout) :: this
            !! Problem data and its reusable tangent structure.
        real(real64), intent(in), dimension(:) :: x
            !! Nodal trial displacement.
        type(csr_matrix), intent(out) :: tangent
            !! Full tangent unless residual_only is true.
        real(real64), allocatable, intent(out), dimension(:) :: residual
            !! Full residual on success.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        logical, intent(out) :: retry
            !! True for a retryable trial.
        logical, intent(in) :: residual_only
            !! True to skip global tangent construction.

        error = ''
        retry = .false.
        if (this%dimension /= 2 .and. this%dimension /= 3) then
            error = 'Finite-strain dimension must be 2 or 3'
            return
        end if
        if (allocated(this%isotropic) .eqv. allocated(this%anisotropic)) then
            error = 'Allocate exactly one finite-strain material array'
            return
        end if
        if (.not. allocated(this%field_name)) then
            error = 'Displacement field name must be allocated'
            return
        end if
        if (this%dimension == 2) then
            if (allocated(this%isotropic)) then
                call assemble_finite_strain_2d(this%model,this%isotropic, &
                    this%formulation,this%thickness,x,this%body_force(:2), &
                    this%field_name,this%time,tangent,residual,error, &
                    this%traction,this%volume_degree,this%boundary_degree, &
                    this%temperature_nodes,this%temperature_function, &
                    retry,residual_only,this%pattern)
            else
                call assemble_finite_strain_2d(this%model,this%anisotropic, &
                    this%formulation,this%thickness,x,this%body_force(:2), &
                    this%field_name,this%time,tangent,residual,error, &
                    this%traction,this%volume_degree,this%boundary_degree, &
                    this%temperature_nodes,this%temperature_function, &
                    retry,residual_only,this%pattern)
            end if
        else
            if (allocated(this%isotropic)) then
                call assemble_finite_strain_3d(this%model,this%isotropic,x, &
                    this%body_force,this%field_name,this%time,tangent, &
                    residual,error,this%traction,this%volume_degree, &
                    this%boundary_degree,this%temperature_nodes, &
                    this%temperature_function,retry,residual_only, &
                    this%pattern)
            else
                call assemble_finite_strain_3d(this%model,this%anisotropic,x, &
                    this%body_force,this%field_name,this%time,tangent, &
                    residual,error,this%traction,this%volume_degree, &
                    this%boundary_degree,this%temperature_nodes, &
                    this%temperature_function,retry,residual_only, &
                    this%pattern)
            end if
        end if
    end subroutine
end module
