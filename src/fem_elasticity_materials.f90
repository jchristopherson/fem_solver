! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_elasticity_materials
    !! Small-strain constitutive and prescribed temperature data.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    public :: isotropic_elastic_material, anisotropic_elastic_material
    public :: elasticity_temperature_data, elastic_coefficients
    public :: plane_elastic_coefficients
    public :: cell_id_text

    type :: isotropic_elastic_material
        !! Three-dimensional isotropic elastic and thermal constants.
        real(real64) :: young = 0d0
            !! Young's modulus, finite and strictly positive.
        real(real64) :: poisson = 0d0
            !! Poisson ratio, strictly between -1 and 0.5.
        real(real64) :: expansion = 0d0
            !! Isotropic linear thermal expansion coefficient.
        real(real64) :: reference_temperature = 0d0
            !! Stress-free reference temperature.
    end type

    type :: anisotropic_elastic_material
        !! Global XYZ stiffness and thermal expansion in engineering Voigt form.
        !! Ordering is xx, yy, zz, xy, yz, xz, with engineering shear strains.
        real(real64) :: stiffness(6,6) = 0d0
            !! Finite symmetric positive-definite stiffness matrix.
        real(real64) :: expansion(6) = 0d0
            !! Thermal strain per unit temperature, including engineering shear.
        real(real64) :: reference_temperature = 0d0
            !! Stress-free reference temperature.
    end type

    type, abstract :: elasticity_temperature_data
        !! Extend to evaluate a prescribed temperature at volume points.
    contains
        procedure(evaluate_temperature), deferred :: evaluate
    end type

    abstract interface
        subroutine evaluate_temperature(this, position, time, cell_index, &
            cell_id, value, error)
            !! Evaluate a prescribed temperature without mutating state.
            import :: elasticity_temperature_data, real64, int64
            class(elasticity_temperature_data), intent(in) :: this
                !! Temperature data object.
            real(real64), intent(in) :: position(3)
                !! Physical evaluation position.
            real(real64), intent(in) :: time
                !! Evaluation time.
            integer, intent(in) :: cell_index
                !! One-based mesh cell array position.
            integer(int64), intent(in) :: cell_id
                !! External mesh cell ID.
            real(real64), intent(out) :: value
                !! Temperature at this point.
            character(:), allocatable, intent(out) :: error
                !! Allocated empty string on success, otherwise a diagnostic.
        end subroutine
    end interface
contains
! ------------------------------------------------------------------------------
    pure function cell_id_text(id) result(text)
        !! Format a cell ID for a diagnostic. Formatting is slow, so call this
        !! only on failure and not once per cell. The length is fixed because
        !! gfortran keeps the length of a deferred-length function result in
        !! static storage, which is unsafe when threads report failures.
        integer(int64), intent(in) :: id
            !! External cell ID.
        character(20) :: text
            !! Left-justified digits of ID, padded with blanks.

        write(text,'(i0)') id
    end function
! ------------------------------------------------------------------------------
    subroutine elastic_coefficients(materials, index, stiffness, expansion, &
        reference_temperature, error)
        !! Resolve and validate one isotropic or anisotropic material.
        class(*), intent(in), dimension(:) :: materials
            !! Array of one of the supported material types.
        integer, intent(in) :: index
            !! One-based material index.
        real(real64), intent(out) :: stiffness(6,6)
            !! Stiffness in engineering Voigt notation.
        real(real64), intent(out) :: expansion(6)
            !! Thermal expansion coefficients.
        real(real64), intent(out) :: reference_temperature
            !! Stress-free temperature.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64) :: young, poisson, lambda, mu, scale, l(6,6), v
        integer :: i, j, k

        error = ''
        stiffness = 0d0
        expansion = 0d0
        reference_temperature = 0d0
        select type (materials)
        type is (isotropic_elastic_material)
            young = materials(index)%young
            poisson = materials(index)%poisson
            if (.not. ieee_is_finite(young) .or. &
                .not. ieee_is_finite(poisson) .or. young <= 0d0 .or. &
                poisson <= -1d0 .or. poisson >= 0.5d0) then
                error = 'Invalid isotropic elastic constants'
                return
            end if
            mu = (young/(1d0+poisson))/2d0
            lambda = ((young/(1d0+poisson))/(1d0-2d0*poisson))*poisson
            stiffness(:3,:3) = lambda
            do i = 1, 3
                stiffness(i,i) = lambda+2d0*mu
                stiffness(i+3,i+3) = mu
            end do
            expansion(:3) = materials(index)%expansion
            reference_temperature = materials(index)%reference_temperature
        type is (anisotropic_elastic_material)
            stiffness = materials(index)%stiffness
            expansion = materials(index)%expansion
            reference_temperature = materials(index)%reference_temperature
        class default
            error = 'Unsupported elastic material type'
            return
        end select
        if (.not. all(ieee_is_finite(stiffness)) .or. &
            .not. all(ieee_is_finite(expansion)) .or. &
            .not. ieee_is_finite(reference_temperature)) then
            error = 'Elastic and thermal constants must be finite'
            return
        end if
        scale = maxval(abs(stiffness))
        if (scale <= 0d0) then
            error = 'Elastic stiffness must be positive definite'
            return
        end if
        if (maxval(abs(stiffness/scale-transpose(stiffness)/scale)) > &
            64d0*epsilon(1d0)) then
            error = 'Elastic stiffness must be symmetric'
            return
        end if
        stiffness = (stiffness/2d0+transpose(stiffness)/2d0)
        l = 0d0
        do i = 1, 6
            do j = 1, i
                v = stiffness(i,j)/scale
                do k = 1, j-1
                    v = v-l(i,k)*l(j,k)
                end do
                if (i == j) then
                    if (.not. ieee_is_finite(v) .or. v <= 0d0) then
                        error = 'Elastic stiffness must be positive definite'
                        return
                    end if
                    l(i,j) = sqrt(v)
                else
                    l(i,j) = v/l(j,j)
                end if
            end do
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine plane_elastic_coefficients(stiffness, expansion, stress_plane, &
        reduced, thermal, error)
        !! Reduce the 3D stiffness and thermal stress to XY components.
        real(real64), intent(in) :: stiffness(6,6)
            !! Stiffness in engineering Voigt notation.
        real(real64), intent(in) :: expansion(6)
            !! Thermal expansion coefficients.
        logical, intent(in) :: stress_plane
            !! True for zero out-of-plane stresses; false for zero strains.
        real(real64), intent(out) :: reduced(3,3)
            !! Reduced in-plane stiffness.
        real(real64), intent(out) :: thermal(3)
            !! Thermal stress per unit temperature change.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        integer, parameter :: a(3) = [1,2,4], z(3) = [3,5,6]
        real(real64) :: block(3,3), cross(3,3), work(3,4), factor, scale
        real(real64) :: full_thermal(6)
        integer :: i, j

        error = ''
        full_thermal = matmul(stiffness,expansion)
        reduced = stiffness(a,a)
        thermal = full_thermal(a)
        if (stress_plane) then
            block = stiffness(z,z)
            cross = stiffness(a,z)
            scale = maxval(abs(block))
            block = block/scale
            work(:,:3) = stiffness(z,a)/scale
            work(:,4) = full_thermal(z)/scale
            do i = 1, 3
                if (block(i,i) <= 0d0) then
                    error = 'Cannot reduce plane stress material'
                    return
                end if
                do j = i+1, 3
                    factor = block(j,i)/block(i,i)
                    block(j,:) = block(j,:)-factor*block(i,:)
                    work(j,:) = work(j,:)-factor*work(i,:)
                end do
            end do
            do i = 3, 1, -1
                work(i,:) = work(i,:)/block(i,i)
                do j = 1, i-1
                    work(j,:) = work(j,:)-block(j,i)*work(i,:)
                end do
            end do
            reduced = reduced-matmul(cross,work(:,:3))
            thermal = thermal-matmul(cross,work(:,4))
        end if
        if (.not. all(ieee_is_finite(reduced)) .or. &
            .not. all(ieee_is_finite(thermal))) &
            error = 'Plane elastic coefficients are not finite'
    end subroutine
end module
