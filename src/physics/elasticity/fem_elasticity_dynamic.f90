! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_elasticity_dynamic
    !! Elastic force adapter for second-order kernel integrators.
    use iso_fortran_env, only : real64
    use linalg_sparse, only : csr_matrix, matmul
    use fem_generalized_alpha, only : dynamic_problem
    use fem_nonlinear_solvers, only : nonlinear_ok, nonlinear_error
    use fem_elasticity, only : assemble_elasticity_2d
    use fem_elasticity_3d, only : assemble_elasticity_3d
    use fem_finite_strain_problem, only : finite_strain_problem
    implicit none
    private
    public :: elasticity_dynamic_problem

    type, extends(dynamic_problem) :: elasticity_dynamic_problem
        !! Reference data shared by linear and finite-strain dynamics.
        type(finite_strain_problem) :: data
            !! Mesh, material, loads and temperature descriptions.
        logical :: finite_strain = .false.
            !! True for total-Lagrangian rather than small-strain mechanics.
    contains
        procedure :: residual => elastic_dynamic_residual
        procedure :: tangent => elastic_dynamic_tangent
    end type
contains
! ------------------------------------------------------------------------------
    subroutine elastic_dynamic_residual(this, time, x, residual, status, error)
        !! Evaluate elastic internal minus external force.
        class(elasticity_dynamic_problem), intent(inout) :: this
            !! Elastic problem data.
        real(real64), intent(in) :: time
            !! Evaluation time.
        real(real64), intent(in), dimension(:) :: x
            !! Trial displacement vector.
        real(real64), intent(out), dimension(:) :: residual
            !! Full force residual on success.
        integer, intent(out) :: status
            !! Kernel nonlinear status.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(csr_matrix) :: matrix
        real(real64), allocatable :: rhs(:)
        real(real64) :: saved_time

        status = nonlinear_error
        if (size(x) /= size(residual)) then
            error = 'Elastic displacement and residual dimensions differ'
            return
        end if
        if (this%finite_strain) then
            saved_time = this%data%time
            this%data%time = time
            call this%data%residual(x,residual,status,error)
            this%data%time = saved_time
        else
            call assemble_linear(this%data,time,matrix,rhs,error)
            if (len(error) /= 0) return
            if (size(rhs) /= size(x)) then
                error = 'Elastic displacement and mesh dimensions differ'
                return
            end if
            residual = matmul(matrix,x)-rhs
            status = nonlinear_ok
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine elastic_dynamic_tangent(this, time, x, tangent, error)
        !! Evaluate the elastic force tangent.
        class(elasticity_dynamic_problem), intent(inout) :: this
            !! Elastic problem data.
        real(real64), intent(in) :: time
            !! Evaluation time.
        real(real64), intent(in), dimension(:) :: x
            !! Trial displacement vector.
        type(csr_matrix), intent(out) :: tangent
            !! Full sparse elastic tangent on success.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), allocatable :: rhs(:)
        real(real64) :: saved_time

        if (this%finite_strain) then
            saved_time = this%data%time
            this%data%time = time
            call this%data%tangent(x,tangent,error)
            this%data%time = saved_time
        else
            call assemble_linear(this%data,time,tangent,rhs,error)
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assemble_linear(data, time, tangent, rhs, error)
        !! Dispatch small-strain assembly using the stored material type.
        type(finite_strain_problem), intent(in) :: data
            !! Mesh, material and loads.
        real(real64), intent(in) :: time
            !! Evaluation time.
        type(csr_matrix), intent(out) :: tangent
            !! Full stiffness matrix.
        real(real64), allocatable, intent(out), dimension(:) :: rhs
            !! Full load vector.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.

        error = ''
        if (data%dimension /= 2 .and. data%dimension /= 3) then
            error = 'Elasticity dimension must be 2 or 3'
            return
        end if
        if (allocated(data%isotropic) .eqv. allocated(data%anisotropic)) then
            error = 'Allocate exactly one elasticity material array'
            return
        end if
        if (.not. allocated(data%field_name)) then
            error = 'Displacement field name must be allocated'
            return
        end if
        if (data%dimension == 2) then
            if (allocated(data%isotropic)) then
                call assemble_elasticity_2d(data%model,data%isotropic, &
                    data%formulation,data%thickness,data%body_force(:2), &
                    data%field_name,time,tangent,rhs,error,data%traction, &
                    data%volume_degree,data%boundary_degree, &
                    data%temperature_nodes,data%temperature_function)
            else
                call assemble_elasticity_2d(data%model,data%anisotropic, &
                    data%formulation,data%thickness,data%body_force(:2), &
                    data%field_name,time,tangent,rhs,error,data%traction, &
                    data%volume_degree,data%boundary_degree, &
                    data%temperature_nodes,data%temperature_function)
            end if
        else
            if (allocated(data%isotropic)) then
                call assemble_elasticity_3d(data%model,data%isotropic, &
                    data%body_force,data%field_name,time,tangent,rhs,error, &
                    data%traction,data%volume_degree,data%boundary_degree, &
                    data%temperature_nodes,data%temperature_function)
            else
                call assemble_elasticity_3d(data%model,data%anisotropic, &
                    data%body_force,data%field_name,time,tangent,rhs,error, &
                    data%traction,data%volume_degree,data%boundary_degree, &
                    data%temperature_nodes,data%temperature_function)
            end if
        end if
    end subroutine
end module
