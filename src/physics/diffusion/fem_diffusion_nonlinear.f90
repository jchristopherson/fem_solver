! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_diffusion_nonlinear
    !! Adapter between nonlinear diffusion assembly and the kernel solver.
    use iso_fortran_env, only : real64
    use linalg_sparse, only : csr_matrix
    use fem_mesh, only : mesh
    use fem_assembly, only : csr_pattern
    use fem_boundary_conditions, only : neumann_condition, robin_condition
    use fem_nonlinear_solvers, only : nonlinear_problem, nonlinear_ok, &
        nonlinear_retry, nonlinear_error
    use fem_diffusion, only : nonlinear_diffusion_data, scalar_diffusion_data, &
        assemble_nonlinear_diffusion, assemble_nonlinear_diffusion_residual
    implicit none
    private
    public :: nonlinear_diffusion_problem

    type, extends(nonlinear_problem) :: nonlinear_diffusion_problem
        !! Owns the data used by a steady nonlinear diffusion solve.
        type(mesh) :: model
            !! Supported diffusion mesh.
        class(nonlinear_diffusion_data), allocatable :: conductivity
            !! Memoryless scalar conductivity.
        class(scalar_diffusion_data), allocatable :: source
            !! State-independent source.
        character(:), allocatable :: field_name
            !! Field name matching the natural boundary conditions.
        real(real64) :: time = 0d0
            !! Data evaluation time.
        type(neumann_condition), allocatable :: neumann(:)
            !! Optional prescribed natural flux descriptions.
        type(robin_condition), allocatable :: robin(:)
            !! Optional Robin descriptions.
        integer, allocatable :: boundary_degree
            !! Optional boundary integration degree.
        integer, allocatable :: volume_degree
            !! Optional volume integration degree.
        type(csr_pattern), private :: pattern
            !! Tangent structure reused between Newton iterations.
    contains
        procedure :: residual => diffusion_residual
        procedure :: tangent => diffusion_tangent
    end type
contains
! ------------------------------------------------------------------------------
    subroutine diffusion_residual(this, x, residual, status, error)
        !! Evaluate a trial residual without constructing a tangent.
        class(nonlinear_diffusion_problem), intent(inout) :: this
            !! Problem data.
        real(real64), intent(in), dimension(:) :: x
            !! Trial nodal state.
        real(real64), intent(out), dimension(:) :: residual
            !! Full residual on success.
        integer, intent(out) :: status
            !! Kernel status; nonpositive conductivity is retryable.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), allocatable :: values(:)
        logical :: retry

        status = nonlinear_error
        call validate_data(this,error)
        if (len(error) /= 0) return
        if (size(residual) /= size(x)) then
            error = 'Residual and state dimensions must match'
            return
        end if
        call assemble_nonlinear_diffusion_residual(this%model, &
            this%conductivity,this%source,x,this%field_name,this%time, &
            values,error,this%neumann,this%robin,this%boundary_degree, &
            this%volume_degree,retry)
        if (len(error) /= 0) then
            if (retry) status = nonlinear_retry
            return
        end if
        residual = values
        status = nonlinear_ok
    end subroutine
! ------------------------------------------------------------------------------
    subroutine diffusion_tangent(this, x, tangent, error)
        !! Assemble the consistent tangent at the current iterate.
        class(nonlinear_diffusion_problem), intent(inout) :: this
            !! Problem data.
        real(real64), intent(in), dimension(:) :: x
            !! Current nodal state.
        type(csr_matrix), intent(out) :: tangent
            !! Full tangent, empty on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), allocatable :: residual(:)

        call validate_data(this,error)
        if (len(error) /= 0) return
        call assemble_nonlinear_diffusion(this%model,this%conductivity, &
            this%source,x,this%field_name,this%time,tangent,residual,error, &
            this%neumann,this%robin,this%boundary_degree,this%volume_degree, &
            pattern=this%pattern)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine validate_data(this, error)
        !! Check required problem data before using allocatable components.
        class(nonlinear_diffusion_problem), intent(in) :: this
            !! Problem data.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.

        error = ''
        if (.not. allocated(this%conductivity)) then
            error = 'Nonlinear conductivity must be allocated'
        else if (.not. allocated(this%source)) then
            error = 'Diffusion source must be allocated'
        else if (.not. allocated(this%field_name)) then
            error = 'Diffusion field name must be allocated'
        end if
    end subroutine
end module
