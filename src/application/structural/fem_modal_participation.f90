! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_modal_participation
    !! Translational effective mass and participation of structural modes.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix, validate_csr_storage, size, matmul
    implicit none
    private
    public :: modal_participation_report
    public :: compute_modal_participation
    public :: validate_modal_participation

    type :: modal_participation_report
        !! Results use global X, Y, Z order and the supplied mode order.
        real(real64), allocatable, dimension(:) :: total_mass
            !! Full assembled translational mass for each direction.
        real(real64), allocatable, dimension(:) :: generalized_mass
            !! Generalized mass of each supplied mode.
        real(real64), allocatable, dimension(:,:) :: effective_mass
            !! Effective mass by direction and mode.
        real(real64), allocatable, dimension(:,:) :: ratio
            !! Effective mass divided by full directional mass, as a fraction.
        real(real64), allocatable, dimension(:,:) :: cumulative_ratio
            !! Sum of ratios through each supplied mode, as a fraction.
    end type
contains
! ------------------------------------------------------------------------------
    subroutine compute_modal_participation(mass, modes, dofs, translations, &
        report, error)
        !! Compute participation using full mass and expanded modal vectors.
        !! Translational influence vectors include constrained nodes; modes
        !! must satisfy the homogeneous constraints. Report is empty on error.
        type(csr_matrix), intent(in) :: mass
            !! Full symmetric positive-semidefinite assembled mass matrix.
        real(real64), intent(in), dimension(:,:) :: modes
            !! Full modal vectors in columns, with arbitrary nonzero scaling.
        integer, intent(in) :: dofs
            !! Interleaved DOFs per node; translations occupy the first slots.
        integer, intent(in) :: translations
            !! Number of global translational directions, one through three.
        type(modal_participation_report), intent(out) :: report
            !! Participation and total masses; arrays unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(modal_participation_report) :: result
        real(real64), allocatable, dimension(:) :: influence, mass_vector
        real(real64), allocatable, dimension(:,:) :: mass_influence
        real(real64) :: projection, magnitude
        integer :: n, nm, d, i

        error = ''
        if (validate_csr_storage(mass) /= 0) then
            error = 'Invalid modal mass matrix'
            return
        end if
        n = size(mass,1)
        nm = size(modes,2)
        if (n <= 0 .or. size(mass,2) /= n .or. size(modes,1) /= n .or. &
            nm == 0 .or. dofs < 1 .or. translations < 1 .or. &
            translations > min(dofs,3)) then
            error = 'Modal participation dimensions are inconsistent'
            return
        end if
        if (mod(n,dofs) /= 0 .or. .not. all(ieee_is_finite(modes))) then
            error = 'Modal participation requires finite nodal modes'
            return
        end if
        allocate(result%total_mass(translations),result%generalized_mass(nm), &
            result%effective_mass(translations,nm), &
            result%ratio(translations,nm), &
            result%cumulative_ratio(translations,nm),influence(n), &
            mass_influence(n,translations))
        do d = 1, translations
            influence = 0d0
            influence(d::dofs) = 1d0
            mass_vector = matmul(mass,influence)
            mass_influence(:,d) = mass_vector
            result%total_mass(d) = dot_product(influence,mass_vector)
        end do
        if (.not. all(ieee_is_finite(result%total_mass)) .or. &
            any(result%total_mass <= 0d0)) then
            error = 'Directional translational mass must be finite and positive'
            return
        end if
        do i = 1, nm
            mass_vector = matmul(mass,modes(:,i))
            result%generalized_mass(i) = dot_product(modes(:,i),mass_vector)
            if (.not. ieee_is_finite(result%generalized_mass(i)) .or. &
                result%generalized_mass(i) <= 0d0) then
                error = 'Modal generalized mass must be finite and positive'
                return
            end if
            do d = 1, translations
                projection = dot_product(modes(:,i),mass_influence(:,d))
                magnitude = projection/sqrt(result%generalized_mass(i))
                result%effective_mass(d,i) = magnitude*magnitude
                result%ratio(d,i) = result%effective_mass(d,i)/ &
                    result%total_mass(d)
                result%cumulative_ratio(d,i) = result%ratio(d,i)
                if (i > 1) result%cumulative_ratio(d,i) = &
                    result%cumulative_ratio(d,i) + &
                    result%cumulative_ratio(d,i-1)
            end do
        end do
        call validate_modal_participation(result,nm,error)
        if (len(error) /= 0) return
        report = result
    end subroutine
! ------------------------------------------------------------------------------
    subroutine validate_modal_participation(report, nmodes, error)
        !! Validate participation data before output or return a diagnostic.
        type(modal_participation_report), intent(in) :: report
            !! Data to validate.
        integer, intent(in) :: nmodes
            !! Expected number of modes.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        integer :: nd

        error = ''
        if (.not. allocated(report%total_mass) .or. &
            .not. allocated(report%generalized_mass) .or. &
            .not. allocated(report%effective_mass) .or. &
            .not. allocated(report%ratio) .or. &
            .not. allocated(report%cumulative_ratio)) then
            error = 'Modal participation arrays must be allocated'
            return
        end if
        nd = size(report%total_mass)
        if (nmodes < 1 .or. nd < 1 .or. nd > 3 .or. &
            size(report%generalized_mass) /= nmodes .or. &
            any(shape(report%effective_mass) /= [nd,nmodes]) .or. &
            any(shape(report%ratio) /= [nd,nmodes]) .or. &
            any(shape(report%cumulative_ratio) /= [nd,nmodes])) then
            error = 'Modal participation array dimensions are inconsistent'
            return
        end if
        if (.not. all(ieee_is_finite(report%total_mass)) .or. &
            .not. all(ieee_is_finite(report%generalized_mass)) .or. &
            .not. all(ieee_is_finite(report%effective_mass)) .or. &
            .not. all(ieee_is_finite(report%ratio)) .or. &
            .not. all(ieee_is_finite(report%cumulative_ratio))) then
            error = 'Modal participation values must be finite'
            return
        end if
        if (any(report%total_mass <= 0d0) .or. &
            any(report%generalized_mass <= 0d0) .or. &
            any(report%effective_mass < 0d0) .or. &
            any(report%ratio < 0d0) .or. &
            any(report%cumulative_ratio < 0d0)) &
            error = 'Modal participation masses and ratios are invalid'
    end subroutine
end module
