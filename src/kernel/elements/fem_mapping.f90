! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_mapping
    !! Physical gradients and integration measures for planar, surface and solid cells.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    public :: map_gradients_2d
    public :: map_gradients_surface
    public :: map_gradients_3d
contains
! ------------------------------------------------------------------------------
    subroutine map_gradients_surface(coordinates, reference_gradients, &
        gradients, tangents, normal, measure, error)
        !! Map reference derivatives onto a surface embedded in 3D at one point.
        !! The normal follows the cross product of the two reference tangents.
        !! On failure gradients are unallocated and other outputs are zero.
        real(real64), intent(in) :: coordinates(:,:)
            !! Finite XYZ nodal coordinates, shape (3, node count).
        real(real64), intent(in) :: reference_gradients(:,:)
            !! Finite reference derivatives, shape (node count, 2).
        real(real64), allocatable, intent(out) :: gradients(:,:)
            !! Cartesian surface gradients, shape (node count, 3).
        real(real64), intent(out) :: tangents(3,2)
            !! Derivatives of position with respect to the reference coordinates.
        real(real64), intent(out) :: normal(3)
            !! Unit normal in reference-coordinate orientation.
        real(real64), intent(out) :: measure
            !! Positive surface integration factor.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        real(real64) :: jac(3,2), scaled(3,2), cross(3), unit(3)
        real(real64) :: dual1(3), dual2(3), scale, norm_cross, area
        real(real64), allocatable :: result(:,:)
        integer :: i, j, n

        error = ''
        tangents = 0d0
        normal = 0d0
        measure = 0d0
        n = size(coordinates,2)
        if (size(coordinates,1) /= 3 .or. n < 3 .or. &
            size(reference_gradients,1) /= n .or. &
            size(reference_gradients,2) /= 2) then
            error = 'Invalid surface mapping dimensions'
            return
        end if
        if (.not. all(ieee_is_finite(coordinates)) .or. &
            .not. all(ieee_is_finite(reference_gradients))) then
            error = 'Surface mapping coordinates and derivatives must be finite'
            return
        end if
        do j = 1, 2
            if (abs(sum(reference_gradients(:,j))) > 64d0*epsilon(1d0)* &
                max(1d0,sum(abs(reference_gradients(:,j))))) then
                error = 'Reference derivatives must sum to zero'
                return
            end if
        end do
        jac = 0d0
        do i = 2, n
            do j = 1, 2
                jac(:,j) = jac(:,j) + (coordinates(:,i)-coordinates(:,1))* &
                    reference_gradients(i,j)
            end do
        end do
        if (.not. all(ieee_is_finite(jac))) then
            error = 'Surface mapping Jacobian is not finite'
            return
        end if
        scale = maxval(abs(jac))
        if (scale == 0d0) then
            error = 'Degenerate surface mapping'
            return
        end if
        scaled = jac/scale
        cross = [scaled(2,1)*scaled(3,2)-scaled(3,1)*scaled(2,2), &
                 scaled(3,1)*scaled(1,2)-scaled(1,1)*scaled(3,2), &
                 scaled(1,1)*scaled(2,2)-scaled(2,1)*scaled(1,2)]
        norm_cross = norm2(cross)
        if (norm_cross <= 64d0*epsilon(1d0)) then
            error = 'Surface mapping is numerically singular'
            return
        end if
        area = (norm_cross*scale)*scale
        if (.not. ieee_is_finite(area) .or. area <= 0d0) then
            error = 'Surface mapping measure is not representable'
            return
        end if
        unit = cross/norm_cross
        dual1 = [scaled(2,2)*unit(3)-scaled(3,2)*unit(2), &
                 scaled(3,2)*unit(1)-scaled(1,2)*unit(3), &
                 scaled(1,2)*unit(2)-scaled(2,2)*unit(1)]
        dual2 = [unit(2)*scaled(3,1)-unit(3)*scaled(2,1), &
                 unit(3)*scaled(1,1)-unit(1)*scaled(3,1), &
                 unit(1)*scaled(2,1)-unit(2)*scaled(1,1)]
        allocate(result(n,3))
        do j = 1, 3
            result(:,j) = (reference_gradients(:,1)*dual1(j) + &
                reference_gradients(:,2)*dual2(j))/norm_cross/scale
        end do
        if (.not. all(ieee_is_finite(result))) then
            error = 'Surface gradients are not finite'
            return
        end if
        tangents = jac
        normal = unit
        measure = area
        call move_alloc(result,gradients)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine map_gradients_2d(coordinates, reference_gradients, &
        gradients, determinant, error)
        !! Map reference derivatives to physical XY derivatives at one point.
        !! Shape functions must form a partition of unity. The Jacobian must
        !! be positively oriented and numerically nonsingular. An error leaves
        !! gradients unallocated and determinant zero.
        real(real64), intent(in), dimension(:,:) :: coordinates
            !! Finite XY nodal coordinates, shape (2, node count).
        real(real64), intent(in), dimension(:,:) :: reference_gradients
            !! Finite derivatives, shape (node count, 2), in node order.
        real(real64), allocatable, intent(out), dimension(:,:) :: gradients
            !! Physical derivatives, shape (node count, 2), on success.
        real(real64), intent(out) :: determinant
            !! Positive reference-to-physical integration factor on success.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        real(real64) :: jac(2,2), scaled(2,2), scale, det_scaled, det
        real(real64), allocatable, dimension(:,:) :: result
        integer :: n, i, j

        error = ''
        determinant = 0d0
        n = size(coordinates,2)
        if (size(coordinates,1) /= 2 .or. n < 2 .or. &
            size(reference_gradients,1) /= n .or. &
            size(reference_gradients,2) /= 2) then
            error = 'Invalid planar mapping dimensions'
            return
        end if
        if (.not. all(ieee_is_finite(coordinates)) .or. &
            .not. all(ieee_is_finite(reference_gradients))) then
            error = 'Mapping coordinates and derivatives must be finite'
            return
        end if
        do j = 1, 2
            if (abs(sum(reference_gradients(:,j))) > 64d0*epsilon(1d0)* &
                max(1d0, sum(abs(reference_gradients(:,j))))) then
                error = 'Reference derivatives must sum to zero'
                return
            end if
        end do
        ! Centering prevents loss of precision from a large global origin.
        jac = 0d0
        do i = 2, n
            do j = 1, 2
                jac(:,j) = jac(:,j) + (coordinates(:,i)-coordinates(:,1))* &
                    reference_gradients(i,j)
            end do
        end do
        if (.not. all(ieee_is_finite(jac))) then
            error = 'Mapping Jacobian is not finite'
            return
        end if
        scale = maxval(abs(jac))
        if (scale == 0d0) then
            error = 'Degenerate planar mapping'
            return
        end if
        scaled = jac/scale
        det_scaled = scaled(1,1)*scaled(2,2)-scaled(1,2)*scaled(2,1)
        if (det_scaled <= 64d0*epsilon(1d0)) then
            error = 'Planar mapping is inverted or numerically singular'
            return
        end if
        det = (det_scaled*scale)*scale
        if (.not. ieee_is_finite(det) .or. det <= 0d0) then
            error = 'Planar mapping determinant is not representable'
            return
        end if
        allocate(result(n,2))
        result(:,1) = (reference_gradients(:,1)*scaled(2,2) - &
            reference_gradients(:,2)*scaled(2,1))/det_scaled/scale
        result(:,2) = (reference_gradients(:,2)*scaled(1,1) - &
            reference_gradients(:,1)*scaled(1,2))/det_scaled/scale
        if (.not. all(ieee_is_finite(result))) then
            error = 'Physical gradients are not finite'
            return
        end if
        determinant = det
        call move_alloc(result, gradients)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine map_gradients_3d(coordinates, reference_gradients, &
        gradients, determinant, error)
        !! Map reference derivatives to physical XYZ derivatives at one point.
        !! The Jacobian must be positively oriented and numerically nonsingular.
        !! An error leaves gradients unallocated and determinant zero.
        real(real64), intent(in), contiguous :: coordinates(:,:)
            !! Finite XYZ nodal coordinates, shape (3, node count).
        real(real64), intent(in), contiguous :: reference_gradients(:,:)
            !! Finite reference derivatives, shape (node count, 3).
        real(real64), allocatable, intent(out), dimension(:,:) :: gradients
            !! Physical derivatives, shape (node count, 3), on success.
        real(real64), intent(out) :: determinant
            !! Positive reference-to-physical integration factor on success.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        real(real64) :: jac(3,3), scaled(3,3), inverse(3,3), scale, det
        real(real64) :: det_scaled
        real(real64), allocatable :: result(:,:)
        integer :: n, i, j

        error = ''
        determinant = 0d0
        n = size(coordinates,2)
        if (size(coordinates,1) /= 3 .or. n < 4 .or. &
            size(reference_gradients,1) /= n .or. &
            size(reference_gradients,2) /= 3) then
            error = 'Invalid spatial mapping dimensions'
            return
        end if
        if (.not. all(ieee_is_finite(coordinates)) .or. &
            .not. all(ieee_is_finite(reference_gradients))) then
            error = 'Mapping coordinates and derivatives must be finite'
            return
        end if
        do j = 1, 3
            if (abs(sum(reference_gradients(:,j))) > 64d0*epsilon(1d0)* &
                max(1d0,sum(abs(reference_gradients(:,j))))) then
                error = 'Reference derivatives must sum to zero'
                return
            end if
        end do
        ! Centering reduces cancellation for meshes far from the origin.
        jac = 0d0
        do i = 2, n
            do j = 1, 3
                jac(:,j) = jac(:,j) + (coordinates(:,i)-coordinates(:,1))* &
                    reference_gradients(i,j)
            end do
        end do
        if (.not. all(ieee_is_finite(jac))) then
            error = 'Mapping Jacobian is not finite'
            return
        end if
        scale = maxval(abs(jac))
        if (scale == 0d0) then
            error = 'Degenerate spatial mapping'
            return
        end if
        scaled = jac/scale
        inverse(1,1) = scaled(2,2)*scaled(3,3)-scaled(2,3)*scaled(3,2)
        inverse(1,2) = scaled(1,3)*scaled(3,2)-scaled(1,2)*scaled(3,3)
        inverse(1,3) = scaled(1,2)*scaled(2,3)-scaled(1,3)*scaled(2,2)
        inverse(2,1) = scaled(2,3)*scaled(3,1)-scaled(2,1)*scaled(3,3)
        inverse(2,2) = scaled(1,1)*scaled(3,3)-scaled(1,3)*scaled(3,1)
        inverse(2,3) = scaled(1,3)*scaled(2,1)-scaled(1,1)*scaled(2,3)
        inverse(3,1) = scaled(2,1)*scaled(3,2)-scaled(2,2)*scaled(3,1)
        inverse(3,2) = scaled(1,2)*scaled(3,1)-scaled(1,1)*scaled(3,2)
        inverse(3,3) = scaled(1,1)*scaled(2,2)-scaled(1,2)*scaled(2,1)
        det_scaled = dot_product(scaled(1,:),inverse(:,1))
        if (det_scaled <= 64d0*epsilon(1d0)) then
            error = 'Spatial mapping is inverted or numerically singular'
            return
        end if
        det = ((det_scaled*scale)*scale)*scale
        if (.not. ieee_is_finite(det) .or. det <= 0d0) then
            error = 'Spatial mapping determinant is not representable'
            return
        end if
        inverse = inverse/det_scaled/scale
        allocate(result(n,3))
        do j = 1, 3
            result(:,j) = reference_gradients(:,1)*inverse(1,j) + &
                reference_gradients(:,2)*inverse(2,j) + &
                reference_gradients(:,3)*inverse(3,j)
        end do
        if (.not. all(ieee_is_finite(result))) then
            error = 'Physical gradients are not finite'
            return
        end if
        determinant = det
        call move_alloc(result,gradients)
    end subroutine
end module
