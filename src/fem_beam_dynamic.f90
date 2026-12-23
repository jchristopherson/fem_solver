! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_beam_dynamic
    !! Linear structural force adapter for structural time integrators.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix, matmul, size, validate_csr_storage
    use fem_generalized_alpha, only : dynamic_problem
    use fem_nonlinear_solvers, only : nonlinear_ok, nonlinear_error
    implicit none
    private
    public :: structural_dynamic_problem, structural_dynamic_load
    public :: beam_dynamic_problem, beam_dynamic_load

    type, abstract :: beam_dynamic_load
        !! Extensible prescribed nodal force and moment history.
    contains
        procedure(evaluate_load), deferred :: evaluate
    end type

    type, abstract, extends(beam_dynamic_load) :: structural_dynamic_load
        !! Prescribed structural load callback.
    end type

    type, extends(dynamic_problem) :: beam_dynamic_problem
        !! Linear stiffness with constant and optional time-varying loads.
        type(csr_matrix) :: stiffness
            !! Unconstrained small-strain stiffness.
        real(real64), allocatable :: load(:)
            !! Constant full nodal load, including thermal loads.
        class(beam_dynamic_load), allocatable :: varying_load
            !! Optional additional time-dependent full nodal load.
        integer, allocatable, private :: valid_rows(:)
            !! Row pointers of the last stiffness that passed validation.
        integer, allocatable, private :: valid_columns(:)
            !! Column indices of the last stiffness that passed validation.
    contains
        procedure :: residual => beam_dynamic_residual
        procedure :: tangent => beam_dynamic_tangent
    end type

    type, extends(beam_dynamic_problem) :: structural_dynamic_problem
        !! Linear structural force adapter.
    end type

    abstract interface
        subroutine evaluate_load(this, time, load, error)
            !! Evaluate an additional prescribed nodal load without mutation.
            import :: beam_dynamic_load, real64
            class(beam_dynamic_load), intent(in) :: this
                !! Load implementation.
            real(real64), intent(in) :: time
                !! Evaluation time.
            real(real64), allocatable, intent(out) :: load(:)
                !! Finite full nodal force and moment vector.
            character(:), allocatable, intent(out) :: error
                !! Allocated empty string on success, diagnostic otherwise.
        end subroutine
    end interface
contains
! ------------------------------------------------------------------------------
    subroutine beam_dynamic_residual(this, time, x, residual, status, error)
        !! Evaluate stiffness times displacement minus applied nodal loads.
        class(beam_dynamic_problem), intent(inout) :: this
            !! Structural stiffness and prescribed load data.
        real(real64), intent(in) :: time
            !! Current force evaluation time.
        real(real64), intent(in) :: x(:)
            !! Full trial displacements and rotations.
        real(real64), intent(out) :: residual(:)
            !! Full internal minus external force on success.
        integer, intent(out) :: status
            !! Kernel status.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), allocatable :: force(:), varying(:)
        character(:), allocatable :: callback_error

        status = nonlinear_error
        call validate_problem(this,time,x,error)
        if (len(error) /= 0) return
        if (size(residual) /= size(x)) then
            error = 'Structural dynamic residual dimensions differ'
            return
        end if
        force = matmul(this%stiffness,x)-this%load
        if (allocated(this%varying_load)) then
            call this%varying_load%evaluate(time,varying,callback_error)
            if (.not. allocated(callback_error)) then
                error = 'Structural dynamic load did not return an error status'
                return
            else if (len(callback_error) /= 0) then
                error = 'Structural dynamic load failed: '//callback_error
                return
            end if
            if (.not. allocated(varying)) then
                error = 'Structural dynamic load did not return a vector'
                return
            end if
            if (size(varying) /= size(x)) then
                error = 'Structural dynamic load dimensions differ'
                return
            end if
            if (.not. all(ieee_is_finite(varying))) then
                error = 'Structural dynamic load must be finite'
                return
            end if
            force = force-varying
        end if
        if (.not. all(ieee_is_finite(force))) then
            error = 'Structural dynamic residual is not finite'
            return
        end if
        residual = force
        status = nonlinear_ok
    end subroutine
! ------------------------------------------------------------------------------
    subroutine beam_dynamic_tangent(this, time, x, tangent, error)
        !! Return the constant structural stiffness as the force tangent.
        class(beam_dynamic_problem), intent(inout) :: this
            !! Structural stiffness and prescribed load data.
        real(real64), intent(in) :: time
            !! Current force evaluation time.
        real(real64), intent(in) :: x(:)
            !! Full trial displacements and rotations.
        type(csr_matrix), intent(out) :: tangent
            !! Unconstrained stiffness on success.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.

        call validate_problem(this,time,x,error)
        if (len(error) /= 0) return
        tangent = this%stiffness
    end subroutine
! ------------------------------------------------------------------------------
    subroutine validate_problem(this, time, x, error)
        !! Check matrix, load, and trial state dimensions and finiteness.
        class(beam_dynamic_problem), intent(inout) :: this
            !! Structural stiffness and load data.
        real(real64), intent(in) :: time
            !! Force evaluation time.
        real(real64), intent(in) :: x(:)
            !! Trial displacements and rotations.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.

        error = ''
        ! Integrators evaluate the force thousands of times. Comparing with a
        ! pattern already known to be valid is much cheaper than a full check.
        ! A nonfinite stiffness value then shows up as a nonfinite force.
        if (.not. has_valid_pattern(this)) then
            if (validate_csr_storage(this%stiffness) /= 0) then
                error = 'Invalid structural dynamic stiffness matrix'
                return
            end if
            this%valid_rows = this%stiffness%row_indices
            this%valid_columns = this%stiffness%column_indices
        end if
        if (.not. allocated(this%load)) then
            error = 'Structural dynamic constant load must be allocated'
            return
        end if
        if (size(this%stiffness,1) /= size(x) .or. &
            size(this%stiffness,2) /= size(x) .or. &
            size(this%load) /= size(x)) then
            error = 'Structural dynamic dimensions differ'
            return
        end if
        if (.not. ieee_is_finite(time) .or. &
            .not. all(ieee_is_finite(x)) .or. &
            .not. all(ieee_is_finite(this%load))) &
            error = 'Structural dynamic time, state, and load must be finite'
    end subroutine
! ------------------------------------------------------------------------------
    logical function has_valid_pattern(this) result(valid)
        !! Check for the sparsity pattern that last passed full validation.
        class(beam_dynamic_problem), intent(in) :: this
            !! Structural stiffness and any earlier validated pattern.

        valid = .false.
        if (.not. allocated(this%valid_rows)) return
        associate(matrix => this%stiffness)
            if (.not. allocated(matrix%row_indices) .or. &
                .not. allocated(matrix%column_indices) .or. &
                .not. allocated(matrix%values)) return
            if (size(matrix%row_indices) /= size(this%valid_rows) .or. &
                size(matrix%column_indices) /= size(this%valid_columns) .or. &
                size(matrix%values) /= size(this%valid_columns)) return
            valid = all(matrix%row_indices == this%valid_rows)
            if (valid) &
                valid = all(matrix%column_indices == this%valid_columns)
        end associate
    end function
end module
