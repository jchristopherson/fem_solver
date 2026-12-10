! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program fem_mapping_tests
    !! Exercise physical gradient mapping and invalid geometric inputs.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use fem_kernel, only : map_gradients_2d
    implicit none
    real(real64) :: xy(2,3), reference(3,2), det, nan
    real(real64), allocatable, dimension(:,:) :: gradients
    character(:), allocatable :: error

    reference = reshape([-1d0,1d0,0d0,-1d0,0d0,1d0],[3,2])
    xy = reshape([1d0,2d0,4d0,3d0,2d0,5d0],[2,3])
    call map_gradients_2d(xy, reference, gradients, det, error)
    call require(error == '', 'map skew triangle: ' // error)
    call require(abs(det-8d0) < 1d-13, 'skew determinant')
    call require(all(abs(gradients-reshape([ &
        -0.25d0,0.375d0,-0.125d0, &
        -0.25d0,-0.125d0,0.375d0],[3,2])) < 1d-13), &
        'skew physical gradients')
    xy = xy + 1d9
    call map_gradients_2d(xy, reference, gradients, det, error)
    call require(error == '' .and. abs(det-8d0) < 1d-13, &
        'mapping is translation independent')
    xy = reshape([0d0,0d0,1d-9,0d0,0d0,1d-9],[2,3])
    call map_gradients_2d(xy, reference, gradients, det, error)
    call require(error == '' .and. abs(det/1d-18-1d0) < 1d-13, &
        'small valid cell')
    xy = reshape([0d0,0d0,0d0,1d0,1d0,0d0],[2,3])
    call map_gradients_2d(xy, reference, gradients, det, error)
    call require(len(error) > 0 .and. .not. allocated(gradients) .and. &
        det == 0d0, 'reject inverted cell')
    xy = reshape([0d0,0d0,1d0,0d0,1d0,1d-16],[2,3])
    call map_gradients_2d(xy, reference, gradients, det, error)
    call require(len(error) > 0, 'reject nearly singular cell')
    call map_gradients_2d(xy(:,1:2), reference, gradients, det, error)
    call require(len(error) > 0, 'reject inconsistent dimensions')
    reference(1,1) = 0d0
    call map_gradients_2d(xy, reference, gradients, det, error)
    call require(len(error) > 0, 'reject invalid reference derivatives')
    nan = ieee_value(0d0,ieee_quiet_nan)
    xy(1,1) = nan
    call map_gradients_2d(xy, reference, gradients, det, error)
    call require(len(error) > 0, 'reject nonfinite coordinates')
contains
! ------------------------------------------------------------------------------
    subroutine require(condition, message)
        !! Fail the test with a diagnostic when a condition is false.
        logical, intent(in) :: condition
            !! Test assertion.
        character(*), intent(in) :: message
            !! Failure description.
        if (.not. condition) then
            write(*,'(a)') 'FAIL: '//message
            error stop 1
        end if
    end subroutine
end program
