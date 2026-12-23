! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_boundary_conditions
    !! Physics-independent descriptions of scalar boundary conditions.
    use iso_fortran_env, only : real64, int64
    implicit none
    private
    public :: boundary_value
    public :: constant_boundary_value
    public :: boundary_condition
    public :: dirichlet_condition
    public :: neumann_condition
    public :: robin_condition

    type, abstract :: boundary_value
        !! Extend this type to provide spatially or temporally varying data.
    contains
        procedure(evaluate_boundary_value), deferred :: evaluate
    end type

    type, extends(boundary_value) :: constant_boundary_value
        !! A boundary value independent of position and time.
        real(real64) :: value = 0.0d0
            !! Constant value, in the units required by the condition.
    contains
        procedure :: evaluate => evaluate_constant
    end type

    type, abstract :: boundary_condition
        !! Common field and target information for one scalar component.
        character(:), allocatable :: field_name
            !! Nonempty name of the field to which the condition applies.
        integer :: component = 1
            !! One-based component within the field; scalar fields use one.
        integer(int64), allocatable, dimension(:) :: target_ids
            !! Nonempty set of mesh IDs. Dirichlet conditions use
            !! node IDs; Neumann and Robin conditions use boundary-cell IDs.
    contains
        procedure(validate_boundary_condition), deferred :: validate
    end type

    type, extends(boundary_condition) :: dirichlet_condition
        !! Prescribe the field component as \(u = u_D\) on the target nodes.
        class(boundary_value), allocatable :: value
            !! Prescribed field value.
    contains
        procedure :: validate => validate_dirichlet
    end type

    type, extends(boundary_condition) :: neumann_condition
        !! Prescribe the physics-defined outward natural quantity \(q\)
        !! on boundary cells.
        class(boundary_value), allocatable :: flux
            !! Prescribed scalar component of the natural boundary quantity.
    contains
        procedure :: validate => validate_neumann
    end type

    type, extends(boundary_condition) :: robin_condition
        !! Describe \(a u + b q = g\) on boundary cells. Here \(q\) is the
        !! physics-defined outward natural quantity for the field component.
        class(boundary_value), allocatable :: a
            !! Coefficient of the field value.
        class(boundary_value), allocatable :: b
            !! Coefficient of the natural boundary quantity.
        class(boundary_value), allocatable :: g
            !! Right-hand side of the boundary relation.
    contains
        procedure :: validate => validate_robin
    end type

    abstract interface
        function evaluate_boundary_value(this, position, time) result(value)
            !! Evaluate the scalar data at a position and time.
            import :: boundary_value, real64
            class(boundary_value), intent(in) :: this
                !! Boundary data implementation.
            real(real64), intent(in) :: position(3)
                !! Physical coordinates; planar meshes still use three values.
            real(real64), intent(in) :: time
                !! Time in the units used by the physical model.
            real(real64) :: value
                !! Data value in the units required by the condition.
        end function

        subroutine validate_boundary_condition(this, error)
            !! Check the structure of the description without applying it.
            import :: boundary_condition
            class(boundary_condition), intent(in) :: this
                !! Description to check.
            character(:), allocatable, intent(out) :: error
                !! Empty on success; otherwise a description of the problem.
        end subroutine
    end interface
contains
! ------------------------------------------------------------------------------
    function evaluate_constant(this, position, time) result(value)
        !! Return the stored constant for any position and time.
        class(constant_boundary_value), intent(in) :: this
            !! Constant boundary data.
        real(real64), intent(in) :: position(3)
            !! Physical coordinates; ignored for constant data.
        real(real64), intent(in) :: time
            !! Time; ignored for constant data.
        real(real64) :: value
            !! Stored constant.
        value = this%value
    end function
! ------------------------------------------------------------------------------
    subroutine validate_common(this, error)
        !! Check metadata shared by all boundary conditions. Mesh membership
        !! and field/component existence require a model and are not checked.
        class(boundary_condition), intent(in) :: this
            !! Description to check.
        character(:), allocatable, intent(out) :: error
            !! Empty on success; otherwise a description of the problem.

        error = ''
        if (.not. allocated(this%field_name)) then
            error = 'Boundary condition field name must be allocated'
            return
        end if
        if (len_trim(this%field_name) == 0) then
            error = 'Boundary condition field name must not be empty'
            return
        end if
        if (this%component < 1) then
            error = 'Boundary condition component must be positive'
            return
        end if
        if (.not. allocated(this%target_ids)) then
            error = 'Boundary condition target IDs must be allocated'
            return
        end if
        if (size(this%target_ids) == 0) then
            error = 'Boundary condition must have at least one target ID'
            return
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine validate_dirichlet(this, error)
        !! Check common metadata and the presence of the prescribed value.
        class(dirichlet_condition), intent(in) :: this
            !! Dirichlet description to check.
        character(:), allocatable, intent(out) :: error
            !! Empty on success; otherwise a description of the problem.

        call validate_common(this, error)
        if (len(error) /= 0) return
        if (.not. allocated(this%value)) then
            error = 'Dirichlet boundary value must be allocated'
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine validate_neumann(this, error)
        !! Check common metadata and the presence of the prescribed flux.
        class(neumann_condition), intent(in) :: this
            !! Neumann description to check.
        character(:), allocatable, intent(out) :: error
            !! Empty on success; otherwise a description of the problem.

        call validate_common(this, error)
        if (len(error) /= 0) return
        if (.not. allocated(this%flux)) then
            error = 'Neumann boundary flux must be allocated'
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine validate_robin(this, error)
        !! Check common metadata and the presence of all three terms.
        !! Coefficient values, including whether b is nonzero, are not checked.
        class(robin_condition), intent(in) :: this
            !! Robin description to check.
        character(:), allocatable, intent(out) :: error
            !! Empty on success; otherwise a description of the problem.

        call validate_common(this, error)
        if (len(error) /= 0) return
        if (.not. allocated(this%a)) then
            error = 'Robin coefficient a must be allocated'
        else if (.not. allocated(this%b)) then
            error = 'Robin coefficient b must be allocated'
        else if (.not. allocated(this%g)) then
            error = 'Robin right-hand side g must be allocated'
        end if
    end subroutine
end module
