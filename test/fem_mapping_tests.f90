! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program fem_mapping_tests
    !! Exercise physical gradient mapping and invalid geometric inputs.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use fem_kernel, only : map_gradients_2d, map_gradients_3d, &
        map_gradients_surface, reference_element, create_element, &
        cell_quadrilateral8
    implicit none
    real(real64) :: xy(2,3), reference(3,2), det, nan
    real(real64) :: xyz(3,4), reference3(4,3)
    real(real64) :: surface(3,8), tangents(3,2), normal(3), expected(3)
    real(real64), allocatable, dimension(:,:) :: gradients, nodes, deriv
    real(real64), allocatable :: values(:)
    class(reference_element), allocatable :: element
    character(:), allocatable :: error
    integer :: i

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

    reference3 = reshape([-1d0,1d0,0d0,0d0, -1d0,0d0,1d0,0d0, &
        -1d0,0d0,0d0,1d0],[4,3])
    xyz = reshape([0d0,0d0,0d0, 2d0,0d0,0d0, &
        1d0,3d0,0d0, 1d0,1d0,4d0],[3,4])
    call map_gradients_3d(xyz,reference3,gradients,det,error)
    call require(error == '', 'map skew tetrahedron: '//error)
    call require(abs(det-24d0) < 1d-12, '3D skew determinant')
    call require(all(abs(gradients-reshape([ &
        -0.5d0,0.5d0,0d0,0d0, &
        -1d0/6d0,-1d0/6d0,1d0/3d0,0d0, &
        -1d0/12d0,-1d0/12d0,-1d0/12d0,0.25d0],[4,3])) < 1d-13), &
        '3D skew physical gradients')
    xyz = xyz+1d9
    call map_gradients_3d(xyz,reference3,gradients,det,error)
    call require(error == '' .and. abs(det-24d0) < 1d-12, &
        '3D mapping is translation independent')
    xyz(:,2:3) = xyz(:,3:2:-1)
    call map_gradients_3d(xyz,reference3,gradients,det,error)
    call require(len(error) > 0 .and. .not. allocated(gradients) .and. &
        det == 0d0, 'reject inverted tetrahedron')
    call map_gradients_3d(xyz(:,1:3),reference3,gradients,det,error)
    call require(len(error) > 0, 'reject inconsistent 3D dimensions')
    reference3(1,1) = 0d0
    call map_gradients_3d(xyz,reference3,gradients,det,error)
    call require(index(error,'sum to zero') > 0, &
        'reject invalid 3D reference derivatives')

    call create_element(cell_quadrilateral8,element,error)
    call require(error == '', 'create quadratic surface element')
    call element%reference_nodes(nodes)
    do i = 1, 8
        surface(:,i) = [nodes(1,i),nodes(2,i),0.5d0*nodes(1,i)**2]
    end do
    call element%evaluate([0.5d0,0.25d0],values,error,deriv)
    call require(error == '', 'evaluate quadratic surface element')
    call map_gradients_surface(surface,deriv,gradients,tangents,normal,det,error)
    call require(error == '', 'map curved surface: '//error)
    expected = [-0.5d0,0d0,1d0]/sqrt(1.25d0)
    call require(abs(det-sqrt(1.25d0)) < 1d-13 .and. &
        all(abs(normal-expected) < 1d-13), 'curved surface area and normal')
    call require(all(abs(tangents(:,1)-[1d0,0d0,0.5d0]) < 1d-13) .and. &
        all(abs(tangents(:,2)-[0d0,1d0,0d0]) < 1d-13), &
        'curved surface tangents')
    call require(all(abs(matmul(gradients,tangents)-deriv) < 1d-13) .and. &
        all(abs(matmul(gradients,normal)) < 1d-13), &
        'surface gradients reproduce derivatives and are tangential')
    surface = surface+1d9
    call map_gradients_surface(surface,deriv,gradients,tangents,normal,det,error)
    call require(error == '' .and. abs(det-sqrt(1.25d0)) < 1d-13, &
        'surface mapping is translation independent')
    call map_gradients_surface(surface,deriv(:,2:1:-1), &
        gradients,tangents,normal,det,error)
    call require(error == '' .and. all(abs(normal+expected) < 1d-13), &
        'reversing surface coordinates reverses normal')
    do i = 1, 8
        surface(:,i) = 1d-9*[nodes(1,i),nodes(2,i),0.5d0*nodes(1,i)**2]
    end do
    call map_gradients_surface(surface,deriv,gradients,tangents,normal,det,error)
    call require(error == '' .and. abs(det/1d-18-sqrt(1.25d0)) < 1d-13, &
        'small valid curved surface')
    surface(2,:) = 1d-25*nodes(2,:)
    call map_gradients_surface(surface,deriv,gradients,tangents,normal,det,error)
    call require(len(error) > 0, 'reject nearly singular surface')
    surface(2,:) = 0d0
    surface(3,:) = 0d0
    call map_gradients_surface(surface,deriv,gradients,tangents,normal,det,error)
    call require(len(error) > 0 .and. .not. allocated(gradients) .and. &
        all(tangents == 0d0) .and. all(normal == 0d0) .and. det == 0d0, &
        'reject degenerate surface without partial outputs')
    call map_gradients_surface(surface(:,1:3),deriv, &
        gradients,tangents,normal,det,error)
    call require(len(error) > 0, 'reject inconsistent surface dimensions')
    deriv(1,1) = deriv(1,1)+1d0
    call map_gradients_surface(surface,deriv,gradients,tangents,normal,det,error)
    call require(index(error,'sum to zero') > 0, &
        'reject invalid surface reference derivatives')
    surface(1,1) = nan
    call map_gradients_surface(surface,deriv,gradients,tangents,normal,det,error)
    call require(index(error,'finite') > 0, 'reject nonfinite surface coordinates')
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
