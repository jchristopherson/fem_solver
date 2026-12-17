! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_frequency_response
    !! Harmonic structural response by modal superposition.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    public :: rayleigh_damping, modal_damping, hysteretic_damping
    public :: frequency_damping, frequency_response_report
    public :: solve_modal_frequency_response
    public :: validate_frequency_response

    integer, parameter :: rayleigh_damping = 1
        !! Viscous damping C = alpha*M + beta*K.
    integer, parameter :: modal_damping = 2
        !! Viscous modal damping ratios.
    integer, parameter :: hysteretic_damping = 3
        !! Constant structural loss factor.

    type :: frequency_damping
        !! Select one damping model and provide its nonnegative parameters.
        integer :: model = rayleigh_damping
            !! One of the three damping model constants.
        real(real64) :: alpha = 0d0
            !! Rayleigh mass coefficient, inverse model time.
        real(real64) :: beta = 0d0
            !! Rayleigh stiffness coefficient, model time.
        real(real64) :: loss_factor = 0d0
            !! Dimensionless hysteretic loss factor.
        real(real64), allocatable, dimension(:) :: ratios
            !! Dimensionless modal ratios, one value or one per mode.
    end type

    type :: frequency_response_report
        !! Requested complex-response amplitudes and signed phases.
        real(real64), allocatable, dimension(:) :: frequencies
            !! Cycles per model time unit.
        integer, allocatable, dimension(:) :: dofs
            !! One-based global DOF indices in request order.
        real(real64), allocatable, dimension(:,:) :: amplitude
            !! Response magnitude by requested DOF and frequency.
        real(real64), allocatable, dimension(:,:) :: phase
            !! Signed phase in radians relative to the cosine time reference.
        logical, allocatable, dimension(:,:) :: phase_valid
            !! False where amplitude is zero and phase is undefined.
    end type
contains
! ------------------------------------------------------------------------------
    subroutine solve_modal_frequency_response(eigenvalues, modes, modal_mass, &
        frequencies, loads, dofs, damping, report, error)
        !! Calculate a steady-state modal response or return a diagnostic.
        !! Modes must be mass-orthogonal, satisfy homogeneous constraints, and
        !! correspond to the supplied eigenvalues and positive modal masses.
        !! A truncated basis omits contributions from unselected modes.
        !! The report is empty on failure, including singular resonances.
        real(real64), intent(in), dimension(:) :: eigenvalues
            !! Nonnegative squared natural angular frequencies by mode.
        real(real64), intent(in), dimension(:,:) :: modes
            !! Full modal vectors in columns, with arbitrary nonzero scaling.
        real(real64), intent(in), dimension(:) :: modal_mass
            !! Generalized mass phi^T M phi for each supplied mode.
        real(real64), intent(in), dimension(:) :: frequencies
            !! Finite nonnegative frequencies in cycles per model time unit.
        complex(real64), intent(in), dimension(:,:) :: loads
            !! Global nodal force/moment phasors by DOF and frequency.
            !! The physical load is real(load*exp(i*2*pi*f*t)).
        integer, intent(in), dimension(:) :: dofs
            !! One-based global displacement/rotation DOFs to report.
        type(frequency_damping), intent(in) :: damping
            !! Selected Rayleigh, modal-ratio, or hysteretic damping.
        type(frequency_response_report), intent(out) :: report
            !! Output amplitudes and phases, unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(frequency_response_report) :: result
        complex(real64), allocatable, dimension(:) :: values
        complex(real64) :: modal_force, denominator, contribution
        real(real64) :: omega, omega2, imaginary, ratio
        integer :: nm, nf, n, i, j, k

        error = ''
        nm = size(eigenvalues)
        nf = size(frequencies)
        n = size(modes,1)
        if (nm < 1 .or. nf < 1 .or. n < 1 .or. size(dofs) < 1 .or. &
            size(modes,2) /= nm .or. size(modal_mass) /= nm .or. &
            any(shape(loads) /= [n,nf])) then
            error = 'Frequency response dimensions are inconsistent'
            return
        end if
        if (.not. all(ieee_is_finite(eigenvalues)) .or. &
            .not. all(ieee_is_finite(modes)) .or. &
            .not. all(ieee_is_finite(modal_mass)) .or. &
            .not. all(ieee_is_finite(frequencies)) .or. &
            .not. all(ieee_is_finite(real(loads,real64))) .or. &
            .not. all(ieee_is_finite(aimag(loads)))) then
            error = 'Frequency response inputs must be finite'
            return
        end if
        if (any(eigenvalues < 0d0) .or. any(modal_mass <= 0d0) .or. &
            any(frequencies < 0d0)) then
            error = 'Eigenvalues and frequencies must be nonnegative and '// &
                'modal masses positive'
            return
        end if
        if (any(dofs < 1) .or. any(dofs > n)) then
            error = 'Requested frequency response DOF is outside the model'
            return
        end if
        do i = 1, size(dofs)
            if (count(dofs == dofs(i)) /= 1) then
                error = 'Requested frequency response DOFs must be unique'
                return
            end if
        end do
        call validate_damping(damping,nm,error)
        if (len(error) /= 0) return
        if (damping%model == hysteretic_damping .and. &
            damping%loss_factor > 0d0 .and. any(frequencies == 0d0)) then
            error = 'Hysteretic damping requires positive frequencies'
            return
        end if
        result%frequencies = frequencies
        result%dofs = dofs
        allocate(result%amplitude(size(dofs),nf),result%phase(size(dofs),nf), &
            result%phase_valid(size(dofs),nf),values(size(dofs)))
        do j = 1, nf
            omega = 2d0*acos(-1d0)*frequencies(j)
            omega2 = omega*omega
            if (.not. ieee_is_finite(omega2)) then
                error = 'Frequency response angular frequency is too large'
                return
            end if
            values = cmplx(0d0,0d0,real64)
            do i = 1, nm
                select case (damping%model)
                case (rayleigh_damping)
                    imaginary = omega*(damping%alpha + &
                        damping%beta*eigenvalues(i))
                case (modal_damping)
                    ratio = damping%ratios(1)
                    if (size(damping%ratios) > 1) ratio = damping%ratios(i)
                    imaginary = 2d0*ratio*sqrt(eigenvalues(i))*omega
                case (hysteretic_damping)
                    imaginary = damping%loss_factor*eigenvalues(i)
                end select
                if (.not. ieee_is_finite(imaginary)) then
                    error = 'Frequency response damping is nonfinite'
                    return
                end if
                denominator = cmplx(eigenvalues(i)-omega2,imaginary,real64)
                if (real(denominator,real64) == 0d0 .and. &
                    aimag(denominator) == 0d0) then
                    error = 'Frequency response has an undamped singular mode'
                    return
                end if
                modal_force = sum(cmplx(modes(:,i),0d0,real64)*loads(:,j))
                contribution = (modal_force/modal_mass(i))/denominator
                values = values + modes(dofs,i)*contribution
            end do
            if (.not. all(ieee_is_finite(real(values,real64))) .or. &
                .not. all(ieee_is_finite(aimag(values)))) then
                error = 'Frequency response produced nonfinite values'
                return
            end if
            do k = 1, size(dofs)
                result%amplitude(k,j) = abs(values(k))
                result%phase_valid(k,j) = result%amplitude(k,j) > 0d0
                result%phase(k,j) = 0d0
                if (result%phase_valid(k,j)) result%phase(k,j) = &
                    atan2(aimag(values(k)),real(values(k),real64))
            end do
        end do
        call validate_frequency_response(result,error)
        if (len(error) /= 0) return
        report = result
    end subroutine
! ------------------------------------------------------------------------------
    subroutine validate_damping(damping, nmodes, error)
        !! Validate the selected damping model or return a diagnostic.
        type(frequency_damping), intent(in) :: damping
            !! Model and coefficients to validate.
        integer, intent(in) :: nmodes
            !! Number of supplied modes.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.

        error = ''
        if (.not. ieee_is_finite(damping%alpha) .or. &
            .not. ieee_is_finite(damping%beta) .or. &
            .not. ieee_is_finite(damping%loss_factor)) then
            error = 'Damping parameters must be finite'
            return
        end if
        if (damping%alpha < 0d0 .or. damping%beta < 0d0 .or. &
            damping%loss_factor < 0d0) then
            error = 'Damping parameters must be nonnegative'
            return
        end if
        select case (damping%model)
        case (rayleigh_damping)
            if (allocated(damping%ratios) .or. damping%loss_factor /= 0d0) &
                error = 'Rayleigh damping cannot include other damping models'
        case (modal_damping)
            if (.not. allocated(damping%ratios)) then
                error = 'Modal damping ratios must be allocated'
                return
            end if
            if (size(damping%ratios) /= 1 .and. &
                size(damping%ratios) /= nmodes) then
                error = 'Supply one modal damping ratio or one per mode'
                return
            end if
            if (.not. all(ieee_is_finite(damping%ratios)) .or. &
                any(damping%ratios < 0d0)) then
                error = 'Modal damping ratios must be finite and nonnegative'
                return
            end if
            if (damping%alpha /= 0d0 .or. damping%beta /= 0d0 .or. &
                damping%loss_factor /= 0d0) &
                error = 'Modal damping cannot include other damping models'
        case (hysteretic_damping)
            if (allocated(damping%ratios) .or. damping%alpha /= 0d0 .or. &
                damping%beta /= 0d0) &
                error = 'Hysteretic damping cannot include other damping models'
        case default
            error = 'Unknown frequency response damping model'
        end select
    end subroutine
! ------------------------------------------------------------------------------
    subroutine validate_frequency_response(report, error)
        !! Validate response arrays before writing, or return a diagnostic.
        type(frequency_response_report), intent(in) :: report
            !! Frequency response to validate.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        integer :: nd, nf, i

        error = ''
        if (.not. allocated(report%frequencies) .or. &
            .not. allocated(report%dofs) .or. &
            .not. allocated(report%amplitude) .or. &
            .not. allocated(report%phase) .or. &
            .not. allocated(report%phase_valid)) then
            error = 'Frequency response arrays must be allocated'
            return
        end if
        nd = size(report%dofs)
        nf = size(report%frequencies)
        if (nd < 1 .or. nf < 1 .or. &
            any(shape(report%amplitude) /= [nd,nf]) .or. &
            any(shape(report%phase) /= [nd,nf]) .or. &
            any(shape(report%phase_valid) /= [nd,nf])) then
            error = 'Frequency response array dimensions are inconsistent'
            return
        end if
        if (.not. all(ieee_is_finite(report%frequencies)) .or. &
            .not. all(ieee_is_finite(report%amplitude)) .or. &
            .not. all(ieee_is_finite(report%phase))) then
            error = 'Frequency response values must be finite'
            return
        end if
        if (any(report%frequencies < 0d0) .or. any(report%dofs < 1) .or. &
            any(report%amplitude < 0d0) .or. &
            any(report%phase_valid .neqv. (report%amplitude > 0d0))) then
            error = 'Frequency response values are invalid'
            return
        end if
        do i = 1, nd
            if (count(report%dofs == report%dofs(i)) /= 1) then
                error = 'Frequency response DOFs must be unique'
                return
            end if
        end do
    end subroutine
end module
