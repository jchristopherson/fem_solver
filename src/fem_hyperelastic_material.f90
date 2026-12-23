! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_hyperelastic_material
    !! Isotropic mixed Mooney--Rivlin material-point response.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    public :: mooney_rivlin_material
    public :: mixed_hyperelastic_response

    type :: mooney_rivlin_material
        !! Isochoric energy c10*(I1_bar-3)+c01*(I2_bar-3).
        real(real64) :: c10 = 0d0, c01 = 0d0
            !! Material coefficients; c01=0 gives neo-Hookean elasticity.
        real(real64) :: bulk_modulus = 0d0
            !! Positive bulk modulus unless incompressible is true.
        logical :: incompressible = .false.
            !! Enforce the incompressible limit using pressure as a multiplier.
    end type
contains
! ------------------------------------------------------------------------------
    subroutine mixed_hyperelastic_response(material, deformation, pressure, &
        plane_stress, stress, tangent, coupling, constraint, pressure_tangent, &
        energy, error, retry, compute_tangent)
        !! Evaluate stress, constraint, and the consistent mixed derivatives.
        !! Pressure is positive in tension. Plane stress relaxes F(3,3) locally.
        type(mooney_rivlin_material), intent(in) :: material
            !! Finite material parameters.
        real(real64), intent(in) :: deformation(3,3)
            !! Total deformation gradient.
        real(real64), intent(in) :: pressure
            !! Physical pressure, positive in tension.
        logical, intent(in) :: plane_stress
            !! Relax the out-of-plane stretch to enforce P(3,3)=0.
        real(real64), intent(out) :: stress(3,3)
            !! First Piola stress.
        real(real64), intent(out) :: tangent(3,3,3,3)
            !! Derivative of stress with respect to deformation.
        real(real64), intent(out) :: coupling(3,3)
            !! Derivative of stress with respect to pressure.
        real(real64), intent(out) :: constraint
            !! Pressure residual per unit reference volume.
        real(real64), intent(out) :: pressure_tangent
            !! Derivative of the pressure residual with respect to pressure.
        real(real64), intent(out) :: energy
            !! Mixed potential per unit reference volume.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        logical, intent(out) :: retry
            !! True if a different trial may permit evaluation.
        logical, optional, intent(in) :: compute_tangent
            !! False skips the final derivative calculations when possible.
        real(real64) :: f(3,3), trial(3,3), trial_stress(3,3)
        real(real64) :: a(3,3,3,3), b(3,3), trial_a(3,3,3,3), trial_b(3,3)
        real(real64) :: trial_constraint, trial_pt, trial_energy, denom
        real(real64) :: step, delta, old_norm, tol, scale
        integer :: iteration, backtrack, i, j, k, l
        logical :: want_tangent, trial_retry, accepted
        character(:), allocatable :: trial_error

        stress = 0d0
        tangent = 0d0
        coupling = 0d0
        constraint = 0d0
        pressure_tangent = 0d0
        energy = 0d0
        retry = .false.
        error = ''
        if (.not. ieee_is_finite(material%c10) .or. &
            .not. ieee_is_finite(material%c01) .or. &
            .not. ieee_is_finite(material%bulk_modulus) .or. &
            .not. ieee_is_finite(material%c10+material%c01)) then
            error = 'Hyperelastic material parameters must be finite'
            return
        end if
        if (material%c10+material%c01 <= 0d0) then
            error = 'Hyperelastic initial shear modulus must be positive'
            return
        end if
        if (.not. material%incompressible) then
            if (material%bulk_modulus <= 0d0) then
                error = 'Hyperelastic bulk modulus must be positive'
                return
            end if
            if (1d0/material%bulk_modulus == 0d0 .or. &
                .not. ieee_is_finite(1d0/material%bulk_modulus)) then
                error = 'Hyperelastic bulk compliance is not representable'
                return
            end if
        end if
        if (.not. all(ieee_is_finite(deformation)) .or. &
            .not. ieee_is_finite(pressure)) then
            error = 'Hyperelastic deformation and pressure must be finite'
            return
        end if
        want_tangent = .true.
        if (present(compute_tangent)) want_tangent = compute_tangent
        f = deformation
        if (plane_stress) then
            if (any(f(1:2,3) /= 0d0) .or. any(f(3,1:2) /= 0d0)) then
                error = 'Plane stress requires planar deformation gradients'
                return
            end if
            if (f(3,3) <= 0d0) then
                error = 'Plane stress initial thickness must be positive'
                retry = .true.
                return
            end if
            scale = max(abs(material%c10),abs(material%c01),abs(pressure))
            tol = max(tiny(1d0),1d-11*scale)
            do iteration = 1, 50
                call evaluate_point( &
                    material, &
                    f, &
                    pressure, &
                    stress, &
                    a, &
                    b, &
                    constraint, &
                    pressure_tangent, &
                    energy, &
                    error, &
                    retry, &
                    .true. &
                )
                if (len(error) /= 0) return
                old_norm = abs(stress(3,3))
                if (old_norm <= tol) exit
                denom = a(3,3,3,3)
                if (.not. ieee_is_finite(denom) .or. &
                    abs(denom) <= tiny(1d0)) then
                    error = 'Plane stress thickness tangent is singular'
                    retry = .true.
                    return
                end if
                delta = -stress(3,3)/denom
                if (.not. ieee_is_finite(delta)) then
                    error = 'Plane stress correction is not finite'
                    retry = .true.
                    return
                end if
                accepted = .false.
                step = 1d0
                do backtrack = 1, 40
                    trial = f
                    trial(3,3) = f(3,3)+step*delta
                    if (trial(3,3) > 0d0) then
                        call evaluate_point( &
                            material, &
                            trial, &
                            pressure, &
                            trial_stress, &
                            trial_a, &
                            trial_b, &
                            trial_constraint, &
                            trial_pt, &
                            trial_energy, &
                            trial_error, &
                            trial_retry, &
                            .false. &
                        )
                        if (len(trial_error) == 0) then
                            if (abs(trial_stress(3,3)) < old_norm) then
                                f = trial
                                accepted = .true.
                                exit
                            end if
                        end if
                    end if
                    step = step/2d0
                end do
                if (.not. accepted) then
                    error = 'Plane stress thickness relaxation failed'
                    retry = .true.
                    return
                end if
            end do
            if (iteration > 50) then
                error = 'Plane stress thickness relaxation did not converge'
                retry = .true.
                return
            end if
            denom = a(3,3,3,3)
            if (abs(denom) <= tiny(1d0)) then
                error = 'Plane stress thickness tangent is singular'
                retry = .true.
                return
            end if
            coupling = b-a(:,:,3,3)*b(3,3)/denom
            pressure_tangent = pressure_tangent-b(3,3)**2/denom
            if (want_tangent) then
                do i = 1, 3
                    do j = 1, 3
                        do k = 1, 3
                            do l = 1, 3
                                tangent(i,j,k,l) = a(i,j,k,l) - &
                                    a(i,j,3,3)*a(3,3,k,l)/denom
                            end do
                        end do
                    end do
                end do
            end if
            if (.not. all(ieee_is_finite(coupling)) .or. &
                .not. all(ieee_is_finite(tangent)) .or. &
                .not. ieee_is_finite(pressure_tangent)) then
                error = 'Condensed plane stress response is not finite'
                retry = .true.
            end if
        else
            call evaluate_point( &
                material, &
                f, &
                pressure, &
                stress, &
                tangent, &
                coupling, &
                constraint, &
                pressure_tangent, &
                energy, &
                error, &
                retry, &
                want_tangent &
            )
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine evaluate_point(material, f, pressure, stress, tangent, &
        coupling, constraint, pressure_tangent, energy, error, retry, &
        want_tangent)
        !! Evaluate the three-dimensional mixed potential; invalid trials
        !! return a diagnostic and set retry.
        type(mooney_rivlin_material), intent(in) :: material
            !! Validated material parameters.
        real(real64), intent(in) :: f(3,3)
            !! Total deformation gradient.
        real(real64), intent(in) :: pressure
            !! Physical pressure, positive in tension.
        real(real64), intent(out) :: stress(3,3)
            !! First Piola stress.
        real(real64), intent(out) :: tangent(3,3,3,3)
            !! Derivative of stress with respect to deformation.
        real(real64), intent(out) :: coupling(3,3)
            !! Derivative of stress with respect to pressure.
        real(real64), intent(out) :: constraint
            !! Pressure residual per unit reference volume.
        real(real64), intent(out) :: pressure_tangent
            !! Derivative of the pressure residual with respect to pressure.
        real(real64), intent(out) :: energy
            !! Mixed potential per unit reference volume.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        logical, intent(out) :: retry
            !! True if a different trial may permit evaluation.
        logical, intent(in) :: want_tangent
            !! True to compute the deformation derivative.
        real(real64) :: fs(3,3), inverse(3,3), invt(3,3), c(3,3), fc(3,3)
        real(real64) :: d1(3,3), d2(3,3), h(3,3), dc(3,3), dinvt(3,3)
        real(real64) :: dd1(3,3), dd2(3,3), dcof(3,3), cof(3,3)
        real(real64) :: magnitude, ds, jac, i1, i2, q, di1, di2, dj, dq
        real(real64) :: compliance
        integer :: k, l

        stress = 0d0
        tangent = 0d0
        coupling = 0d0
        constraint = 0d0
        pressure_tangent = 0d0
        energy = 0d0
        retry = .false.
        error = ''
        magnitude = maxval(abs(f))
        if (magnitude == 0d0) then
            error = 'Hyperelastic deformation is singular'
            retry = .true.
            return
        end if
        fs = f/magnitude
        inverse(1,1) = fs(2,2)*fs(3,3)-fs(2,3)*fs(3,2)
        inverse(1,2) = fs(1,3)*fs(3,2)-fs(1,2)*fs(3,3)
        inverse(1,3) = fs(1,2)*fs(2,3)-fs(1,3)*fs(2,2)
        inverse(2,1) = fs(2,3)*fs(3,1)-fs(2,1)*fs(3,3)
        inverse(2,2) = fs(1,1)*fs(3,3)-fs(1,3)*fs(3,1)
        inverse(2,3) = fs(1,3)*fs(2,1)-fs(1,1)*fs(2,3)
        inverse(3,1) = fs(2,1)*fs(3,2)-fs(2,2)*fs(3,1)
        inverse(3,2) = fs(1,2)*fs(3,1)-fs(1,1)*fs(3,2)
        inverse(3,3) = fs(1,1)*fs(2,2)-fs(1,2)*fs(2,1)
        ds = dot_product(fs(1,:),inverse(:,1))
        if (ds <= 64d0*epsilon(1d0)) then
            error = 'Hyperelastic deformation is inverted or singular'
            retry = .true.
            return
        end if
        jac = ((ds*magnitude)*magnitude)*magnitude
        invt = transpose(inverse)/ds/magnitude
        if (.not. ieee_is_finite(jac) .or. jac <= 0d0 .or. &
            .not. all(ieee_is_finite(invt))) then
            error = 'Hyperelastic deformation is not representable'
            retry = .true.
            return
        end if
        c = matmul(transpose(f),f)
        fc = matmul(f,c)
        i1 = sum(f*f)
        i2 = (i1*i1-sum(c*transpose(c)))/2d0
        q = exp((-2d0/3d0)*log(jac))
        cof = jac*invt
        d1 = 2d0*f-(2d0/3d0)*i1*invt
        d2 = 2d0*(i1*f-fc)-(4d0/3d0)*i2*invt
        compliance = 0d0
        if (.not. material%incompressible) &
            compliance = 1d0/material%bulk_modulus
        stress = material%c10*q*d1+material%c01*q*q*d2+pressure*cof
        coupling = cof
        constraint = jac-1d0-compliance*pressure
        pressure_tangent = -compliance
        energy = material%c10*(q*i1-3d0) + &
            material%c01*(q*q*i2-3d0) + pressure*(jac-1d0) - &
            0.5d0*compliance*pressure*pressure
        if (want_tangent) then
            do l = 1, 3
                do k = 1, 3
                    h = 0d0
                    h(k,l) = 1d0
                    dj = cof(k,l)
                    dq = -(2d0/3d0)*q*dj/jac
                    dc = matmul(transpose(h),f)+matmul(transpose(f),h)
                    dinvt = -matmul(matmul(invt,transpose(h)),invt)
                    di1 = 2d0*f(k,l)
                    di2 = 2d0*(i1*f(k,l)-fc(k,l))
                    dd1 = 2d0*h-(2d0/3d0)*(di1*invt+i1*dinvt)
                    dd2 = 2d0*(di1*f+i1*h-matmul(h,c)-matmul(f,dc)) - &
                        (4d0/3d0)*(di2*invt+i2*dinvt)
                    dcof = dj*invt+jac*dinvt
                    tangent(:,:,k,l) = material%c10*(dq*d1+q*dd1) + &
                        material%c01*(2d0*q*dq*d2+q*q*dd2) + pressure*dcof
                end do
            end do
        end if
        if (.not. all(ieee_is_finite(stress)) .or. &
            .not. all(ieee_is_finite(tangent)) .or. &
            .not. all(ieee_is_finite(coupling)) .or. &
            .not. ieee_is_finite(constraint) .or. &
            .not. ieee_is_finite(pressure_tangent) .or. &
            .not. ieee_is_finite(energy)) then
            error = 'Hyperelastic material response is not finite'
            retry = .true.
        end if
    end subroutine
end module
