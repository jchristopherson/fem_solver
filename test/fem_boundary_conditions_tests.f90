! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module boundary_test_values
    !! Position- and time-dependent boundary data for tests.
    use iso_fortran_env, only : real64
    use fem_kernel, only : boundary_value
    implicit none

    type, extends(boundary_value) :: varying_value
        !! Boundary value linear in position and time.
        real(real64) :: scale
            !! Coefficient multiplying the first position component.
    contains
        procedure :: evaluate => evaluate_varying
    end type
contains
    function evaluate_varying(this, position, time) result(value)
        !! Evaluate a position- and time-dependent test boundary value.
        class(varying_value), intent(in) :: this
            !! Boundary value and scale.
        real(real64), intent(in) :: position(3)
            !! Physical evaluation position.
        real(real64), intent(in) :: time
            !! Evaluation time.
        real(real64) :: value
        value = this%scale * position(1) + time
    end function
end module

program fem_boundary_conditions_tests
    !! Verify boundary condition construction and validation.
    use iso_fortran_env, only : real64, int64
    use fem_kernel, only : boundary_condition, constant_boundary_value, &
        dirichlet_condition, neumann_condition, robin_condition
    use boundary_test_values, only : varying_value
    implicit none
    type(dirichlet_condition) :: fixed
    type(neumann_condition) :: natural
    type(robin_condition) :: mixed
    class(boundary_condition), allocatable :: polymorphic
    character(:), allocatable :: error
    real(real64) :: position(3), result_value

    ! Invalid metadata is reported before condition-specific data is inspected.
    call fixed%validate(error)
    call require(len(error) > 0, 'missing field name')
    fixed%field_name = '  '
    call fixed%validate(error)
    call require(len(error) > 0, 'blank field name')
    fixed%field_name = 'displacement'
    fixed%component = 0
    call fixed%validate(error)
    call require(len(error) > 0, 'invalid component')
    fixed%component = 2
    call fixed%validate(error)
    call require(len(error) > 0, 'missing targets')
    allocate(fixed%target_ids(0))
    call fixed%validate(error)
    call require(len(error) > 0, 'empty targets')
    ! Mesh IDs are format-independent and need not be positive.
    fixed%target_ids = [0_int64, -20_int64]
    call fixed%validate(error)
    call require(len(error) > 0, 'missing Dirichlet value')

    fixed%value = constant_boundary_value(2.5d0)
    call fixed%validate(error)
    call require(error == '', 'valid signed-ID Dirichlet condition: ' // error)
    position = [1.0d0, 2.0d0, 3.0d0]
    result_value = fixed%value%evaluate(position, 4.0d0)
    call require(abs(result_value - 2.5d0) < 1.0d-12, 'constant value')

    natural%field_name = 'temperature'
    natural%target_ids = [101_int64]
    call natural%validate(error)
    call require(len(error) > 0, 'missing Neumann flux')
    natural%flux = varying_value(3.0d0)
    call natural%validate(error)
    call require(error == '', 'valid Neumann condition: ' // error)
    result_value = natural%flux%evaluate(position, 4.0d0)
    call require(abs(result_value - 7.0d0) < 1.0d-12, &
        'custom spatial and time-dependent value')
    allocate(polymorphic, source=natural)
    call polymorphic%validate(error)
    call require(error == '', 'polymorphic validation: ' // error)
    select type (polymorphic)
    type is (neumann_condition)
        result_value = polymorphic%flux%evaluate(position, 4.0d0)
        call require(abs(result_value - 7.0d0) < 1.0d-12, &
            'polymorphic copy retains custom data')
    class default
        call require(.false., 'preserve dynamic condition type')
    end select

    mixed%field_name = 'temperature'
    mixed%target_ids = [101_int64, 102_int64]
    call mixed%validate(error)
    call require(index(error, 'coefficient a') > 0, 'missing Robin a')
    mixed%a = constant_boundary_value(2.0d0)
    call mixed%validate(error)
    call require(index(error, 'coefficient b') > 0, 'missing Robin b')
    mixed%b = varying_value(1.0d0)
    call mixed%validate(error)
    call require(index(error, 'right-hand side g') > 0, 'missing Robin g')
    mixed%g = constant_boundary_value(8.0d0)
    call mixed%validate(error)
    call require(error == '', 'valid Robin condition: ' // error)
    call require(abs(mixed%a%evaluate(position, 4.0d0) - 2.0d0) < 1.0d-12, &
        'evaluate Robin a')
    call require(abs(mixed%b%evaluate(position, 4.0d0) - 5.0d0) < 1.0d-12, &
        'evaluate Robin b')
    call require(abs(mixed%g%evaluate(position, 4.0d0) - 8.0d0) < 1.0d-12, &
        'evaluate Robin g')
contains
    subroutine require(condition, message)
        !! Stop the test with a diagnostic when the assertion fails.
        logical, intent(in) :: condition
            !! Assertion to check.
        character(*), intent(in) :: message
            !! Failure description.
        if (.not. condition) then
            write(*, '(a)') 'FAIL: ' // message
            error stop 1
        end if
    end subroutine
end program
