! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_finite_strain_material
    !! Total-Lagrangian St. Venant--Kirchhoff material-point calculations.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    public :: finite_thermal_inverse, finite_material_response
    public :: finite_plane_stress_response
contains
! ------------------------------------------------------------------------------
    subroutine finite_thermal_inverse(expansion, delta, inverse, error)
        !! Compute inverse(exp(delta*alpha)) for a symmetric expansion tensor.
        !! The expansion vector uses engineering shear ordering
        !! xx,yy,zz,xy,yz,xz.
        real(real64), intent(in) :: expansion(6)
            !! Thermal expansion coefficients.
        real(real64), intent(in) :: delta
            !! Temperature change from the reference temperature.
        real(real64), intent(out) :: inverse(3,3)
            !! Inverse thermal deformation gradient in the material frame.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64) :: tensor(3,3), term(3,3), work(3,3), magnitude
        integer :: i, n, k

        error = ''
        inverse = 0d0
        if (.not. all(ieee_is_finite(expansion)) .or. &
            .not. ieee_is_finite(delta)) then
            error = 'Thermal expansion and temperature change must be finite'
            return
        end if
        if (delta == 0d0 .or. all(expansion == 0d0)) then
            do i = 1, 3
                inverse(i,i) = 1d0
            end do
            return
        end if
        tensor = 0d0
        tensor(1,1) = expansion(1)
        tensor(2,2) = expansion(2)
        tensor(3,3) = expansion(3)
        tensor(1,2) = expansion(4)/2d0
        tensor(2,1) = tensor(1,2)
        tensor(2,3) = expansion(5)/2d0
        tensor(3,2) = tensor(2,3)
        tensor(1,3) = expansion(6)/2d0
        tensor(3,1) = tensor(1,3)
        tensor = -delta*tensor
        if (.not. all(ieee_is_finite(tensor))) then
            error = 'Thermal deformation exponent is not finite'
            return
        end if
        magnitude = maxval(abs(tensor))
        n = 0
        if (magnitude > 0.125d0) &
            n = max(0,ceiling((log(magnitude)-log(0.125d0))/log(2d0)))
        tensor = scale(tensor,-n)
        inverse = 0d0
        do i = 1, 3
            inverse(i,i) = 1d0
        end do
        term = inverse
        do k = 1, 24
            term = matmul(term,tensor)/real(k,real64)
            inverse = inverse+term
        end do
        do k = 1, n
            work = matmul(inverse,inverse)
            if (.not. all(ieee_is_finite(work))) then
                error = 'Thermal deformation is not representable'
                return
            end if
            inverse = work
        end do
        if (.not. all(ieee_is_finite(inverse)) .or. &
            .not. ieee_is_finite(determinant_scaled(inverse)) .or. &
            determinant_scaled(inverse) <= 0d0) &
            error = 'Thermal deformation is singular or not representable'
    end subroutine
! ------------------------------------------------------------------------------
    subroutine finite_material_response(deformation, thermal_inverse, &
        stiffness, stress, tangent, energy, error, compute_tangent, retry)
        !! Compute first Piola stress and its exact deformation derivative.
        !! Stiffness acts on elastic Green--Lagrange strain in engineering
        !! Voigt order xx,yy,zz,xy,yz,xz. Deformation must preserve orientation.
        real(real64), intent(in) :: deformation(3,3)
            !! Total deformation gradient.
        real(real64), intent(in) :: thermal_inverse(3,3)
            !! Inverse thermal deformation gradient.
        real(real64), intent(in) :: stiffness(6,6)
            !! Validated symmetric positive-definite reference stiffness.
        real(real64), intent(out) :: stress(3,3)
            !! First Piola stress.
        real(real64), intent(out) :: tangent(3,3,3,3)
            !! Consistent derivative of stress with respect to deformation.
        real(real64), intent(out) :: energy
            !! Energy per unit reference volume.
        character(:), allocatable, intent(out) :: error
            !! Empty on success; invalid deformation produces a diagnostic.
        logical, optional, intent(in) :: compute_tangent
            !! False to skip tangent calculation for a residual-only trial.
        logical, optional, intent(out) :: retry
            !! True if an orientation-reversing trial may be backtracked.
        real(real64) :: elastic(3,3), green(3,3), strain(6), s(6), second(3,3)
        real(real64) :: change(3,3), de(3,3), dv(6), ds(6), dsecond(3,3)
        integer :: i, j, k, l

        error = ''
        stress = 0d0
        tangent = 0d0
        energy = 0d0
        if (present(retry)) retry = .false.
        if (.not. all(ieee_is_finite(deformation)) .or. &
            .not. all(ieee_is_finite(thermal_inverse)) .or. &
            .not. all(ieee_is_finite(stiffness))) then
            error = 'Finite-strain material inputs must be finite'
            return
        end if
        if (determinant_scaled(deformation) <= 0d0) then
            error = 'Deformation gradient must preserve orientation'
            if (present(retry)) retry = .true.
            return
        end if
        elastic = matmul(deformation,thermal_inverse)
        green = matmul(transpose(elastic),elastic)/2d0
        do i = 1, 3
            green(i,i) = green(i,i)-0.5d0
        end do
        strain = [green(1,1),green(2,2),green(3,3), &
            2d0*green(1,2),2d0*green(2,3),2d0*green(1,3)]
        s = matmul(stiffness,strain)
        second = reshape([s(1),s(4),s(6), s(4),s(2),s(5), &
            s(6),s(5),s(3)],[3,3])
        energy = dot_product(strain,s)/2d0
        stress = matmul(matmul(elastic,second),transpose(thermal_inverse))
        if (present(compute_tangent)) then
            if (.not. compute_tangent) then
                if (.not. all(ieee_is_finite(stress)) .or. &
                    .not. ieee_is_finite(energy)) &
                    error = 'Finite-strain material response is not finite'
                return
            end if
        end if
        do l = 1, 3
            do k = 1, 3
                change = 0d0
                change(k,:) = thermal_inverse(l,:)
                de = matmul(transpose(elastic),change)
                dv = [de(1,1),de(2,2),de(3,3), &
                    de(1,2)+de(2,1),de(2,3)+de(3,2),de(1,3)+de(3,1)]
                ds = matmul(stiffness,dv)
                dsecond = reshape([ds(1),ds(4),ds(6), &
                    ds(4),ds(2),ds(5),ds(6),ds(5),ds(3)],[3,3])
                tangent(:,:,k,l) = matmul(matmul(change,second)+ &
                    matmul(elastic,dsecond),transpose(thermal_inverse))
            end do
        end do
        if (.not. all(ieee_is_finite(stress)) .or. &
            .not. all(ieee_is_finite(tangent)) .or. &
            .not. ieee_is_finite(energy)) &
            error = 'Finite-strain material response is not finite'
    end subroutine
! ------------------------------------------------------------------------------
    subroutine finite_plane_stress_response(deformation, thermal_inverse, &
        stiffness, stress, tangent, energy, error, compute_tangent, retry)
        !! Relax the out-of-plane deformation column until P(:,3) vanishes.
        !! The returned in-plane tangent includes the exact local condensation.
        real(real64), intent(inout) :: deformation(3,3)
            !! In-plane deformation on entry; relaxed full gradient on success.
        real(real64), intent(in) :: thermal_inverse(3,3)
            !! Inverse thermal deformation gradient.
        real(real64), intent(in) :: stiffness(6,6)
            !! Stiffness in engineering Voigt notation.
        real(real64), intent(out) :: stress(3,3)
            !! First Piola stress.
        real(real64), intent(out) :: tangent(3,3,3,3)
            !! Consistent derivative of stress with respect to deformation.
        real(real64), intent(out) :: energy
            !! Energy per unit reference volume.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        logical, optional, intent(in) :: compute_tangent
            !! False to omit the final condensed tangent.
        logical, optional, intent(out) :: retry
            !! True if a different trial may permit local relaxation.
        real(real64) :: trial(3,3), trial_stress(3,3), trial_tangent(3,3,3,3)
        real(real64) :: block(3,3), rhs(3), correction(3), derivatives(3,4)
        real(real64) :: trial_energy, residual, trial_norm, tolerance, step
        integer :: iteration, i, j, k, l, backtrack
        logical :: accepted, point_retry, singular
        character(:), allocatable :: trial_error

        if (present(retry)) retry = .false.
        tolerance = max(tiny(1d0),maxval(abs(stiffness))*1d-11)
        do iteration = 1, 50
            call finite_material_response(deformation,thermal_inverse, &
                stiffness,stress,tangent,energy,error,retry=point_retry)
            if (len(error) /= 0) then
                if (present(retry)) retry = point_retry
                return
            end if
            residual = norm2(stress(:,3))
            if (residual <= tolerance) exit
            do j = 1, 3
                block(:,j) = tangent(:,3,j,3)
            end do
            rhs = -stress(:,3)
            call solve_three(block,rhs,correction,error,singular)
            if (len(error) /= 0) then
                if (present(retry)) retry = singular
                return
            end if
            accepted = .false.
            step = 1d0
            do backtrack = 1, 30
                trial = deformation
                trial(:,3) = trial(:,3)+step*correction
                call finite_material_response(trial,thermal_inverse,stiffness, &
                    trial_stress,trial_tangent,trial_energy,trial_error,.false.)
                if (len(trial_error) == 0) then
                    trial_norm = norm2(trial_stress(:,3))
                    if (trial_norm < residual) then
                        deformation = trial
                        accepted = .true.
                        exit
                    end if
                end if
                step = step/2d0
            end do
            if (.not. accepted) then
                error = 'Plane stress relaxation failed to reduce its residual'
                if (present(retry)) retry = .true.
                return
            end if
        end do
        if (iteration > 50) then
            error = 'Plane stress relaxation did not converge'
            if (present(retry)) retry = .true.
            return
        end if
        if (present(compute_tangent)) then
            if (.not. compute_tangent) return
        end if
        do j = 1, 3
            block(:,j) = tangent(:,3,j,3)
        end do
        do k = 1, 2
            do l = 1, 2
                call solve_three(block,tangent(:,3,k,l),correction,error, &
                    singular)
                if (len(error) /= 0) then
                    if (present(retry)) retry = singular
                    return
                end if
                derivatives(:,2*(k-1)+l) = correction
            end do
        end do
        do k = 1, 2
            do l = 1, 2
                do j = 1, 2
                    do i = 1, 2
                        tangent(i,j,k,l) = tangent(i,j,k,l) - &
                            dot_product(tangent(i,j,:,3), &
                            derivatives(:,2*(k-1)+l))
                    end do
                end do
            end do
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine solve_three(matrix, rhs, solution, error, singular)
        !! Solve a three-by-three system with partial pivoting.
        real(real64), intent(in) :: matrix(3,3)
            !! Coefficient matrix.
        real(real64), intent(in) :: rhs(3)
            !! Right-hand-side vector.
        real(real64), intent(out) :: solution(3)
            !! Solution on success.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        logical, intent(out) :: singular
            !! True when the local tangent is singular or ill-conditioned.
        real(real64) :: work(3,4), row(4), factor, matrix_scale
        integer :: i, j, pivot
        error = ''
        singular = .false.
        solution = 0d0
        matrix_scale = maxval(abs(matrix))
        if (.not. ieee_is_finite(matrix_scale) .or. matrix_scale <= 0d0) then
            error = 'Plane stress tangent is singular'
            singular = ieee_is_finite(matrix_scale)
            return
        end if
        work(:,:3) = matrix/matrix_scale
        work(:,4) = rhs/matrix_scale
        do i = 1, 3
            pivot = i-1+maxloc(abs(work(i:3,i)),dim=1)
            if (abs(work(pivot,i)) <= 64d0*epsilon(1d0)) then
                error = 'Plane stress tangent is numerically singular'
                singular = .true.
                return
            end if
            row = work(i,:)
            work(i,:) = work(pivot,:)
            work(pivot,:) = row
            do j = i+1, 3
                factor = work(j,i)/work(i,i)
                work(j,:) = work(j,:)-factor*work(i,:)
            end do
        end do
        do i = 3, 1, -1
            solution(i) = (work(i,4)- &
                dot_product(work(i,i+1:3),solution(i+1:3)))/work(i,i)
        end do
        if (.not. all(ieee_is_finite(solution))) &
            error = 'Plane stress relaxation is not finite'
    end subroutine
! ------------------------------------------------------------------------------
    real(real64) function determinant_scaled(matrix) result(value)
        !! Return the determinant of a matrix scaled by its largest entry.
        real(real64), intent(in) :: matrix(3,3)
            !! Finite matrix whose determinant sign is required.
        real(real64) :: a(3,3), magnitude
        magnitude = maxval(abs(matrix))
        value = 0d0
        if (magnitude <= 0d0 .or. .not. ieee_is_finite(magnitude)) return
        a = matrix/magnitude
        value = a(1,1)*(a(2,2)*a(3,3)-a(2,3)*a(3,2)) - &
            a(1,2)*(a(2,1)*a(3,3)-a(2,3)*a(3,1)) + &
            a(1,3)*(a(2,1)*a(3,2)-a(2,2)*a(3,1))
    end function
end module
