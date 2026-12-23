! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_modal
    !! Constrained sparse symmetric structural eigenproblems.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix, msr_matrix, size, matmul, &
        operator(-), operator(*), validate_csr_storage, validate_msr_lu
    use linalg_lu, only : lu_factor
    use linalg_eigen, only : eigen_symmetric_checked
    use linalg_linear_operators, only : checked_linear_solver
    use linalg_iterative_solvers, only : csr_operator, ilu_preconditioner, &
        gmres_solve
    use fem_constraints, only : constraint_manager
    use fem_iteration_factors, only : iteration_factors
    implicit none
    private
    public :: modal_options, modal_info, solve_modes

    type :: modal_options
        !! Shift-invert eigensolver and inner linear solver controls.
        integer :: count = 1
            !! Number of eigenpairs nearest SHIFT.
        real(real64) :: shift = 0d0
            !! Spectral shift; the shifted stiffness must be nonsingular.
        integer :: basis_size = 0
            !! Lanczos basis size; zero selects the linalg default.
        integer :: max_iterations = 300
            !! Maximum ARPACK update iterations.
        real(real64) :: tolerance = 0d0
            !! Nonnegative ARPACK tolerance; zero selects machine precision.
        real(real64) :: linear_tolerance = 1d-11
            !! Relative true-residual tolerance for shifted GMRES solves.
        integer :: linear_restart = 0
            !! GMRES restart length; zero selects min(N,50).
        integer :: linear_max_matvecs = 1000
            !! Maximum GMRES operator products per shifted solve.
        real(real64) :: drop_tolerance = 1d-8
            !! ILUT drop tolerance for the shifted stiffness.
        real(real64) :: residual_tolerance = 1d-7
            !! Maximum relative residual of each returned eigenpair.
        logical :: use_sparse_direct = .false.
            !! Reuse a sparse direct factorization of the shifted stiffness.
    end type

    type :: modal_info
        !! Diagnostic statuses from the most recent solve.
        integer :: linalg_status = 0
            !! Linalg status, zero on successful eigensolve.
        integer :: arpack_status = 0
            !! Raw ARPACK status when available.
        integer :: linear_status = 0
            !! Status of a failed inner solve, otherwise zero.
    end type

    type, extends(checked_linear_solver) :: modal_shift_solver
        !! Prepared shifted system with either direct or iterative solves.
        integer :: n
            !! Order of the reduced shifted system.
        logical :: use_sparse_direct
            !! True when prepared with the direct backend.
        type(iteration_factors) :: direct
            !! Reusable sparse direct factors.
        type(csr_operator) :: matrix
            !! Shifted coefficient matrix.
        type(ilu_preconditioner) :: preconditioner
            !! Prepared ILUT factors.
        real(real64) :: tolerance
            !! Relative GMRES residual tolerance.
        integer :: restart
            !! GMRES restart length.
        integer :: max_matvecs
            !! GMRES operator-product budget.
    contains
        procedure :: size => shift_size
        procedure :: solve => shift_solve
    end type
contains
! ------------------------------------------------------------------------------
    subroutine solve_modes(stiffness, mass, constraints, options, values, &
        modes, info, error)
        !! Solve K*phi=lambda*M*phi in the homogeneous constraint space.
        !! Stiffness must be symmetric and mass symmetric positive semidefinite;
        !! these mathematical properties are caller responsibilities. The
        !! caller supplies the equilibrium tangent for prestressed solids.
        class(csr_matrix), intent(in) :: stiffness
            !! Full unconstrained tangent stiffness.
        class(csr_matrix), intent(in) :: mass
            !! Full consistent mass matrix.
        type(constraint_manager), intent(in) :: constraints
            !! Initialized affine constraints; offsets are omitted from modes.
        type(modal_options), intent(in) :: options
            !! Spectral shift and numerical controls.
        real(real64), allocatable, intent(out) :: values(:)
            !! Real eigenvalues in ascending order, unallocated on failure.
        real(real64), allocatable, intent(out) :: modes(:,:)
            !! Full mass-normalized mode columns, unallocated on failure.
        type(modal_info), intent(out) :: info
            !! Solver diagnostics, including raw failure statuses.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(csr_matrix) :: kr, mr, shifted
        type(msr_matrix) :: factors
        type(csr_operator) :: kop, mop
        type(modal_shift_solver) :: solver
        integer, allocatable :: upper(:)
        real(real64), allocatable :: eigenvalues(:), reduced(:,:), full(:)
        real(real64), allocatable :: kx(:), mx(:), result(:,:)
        real(real64) :: mass_norm, scale, residual
        integer :: n, nc, restart, flag, i, stat
        character(128) :: details
        character(512) :: message

        info = modal_info()
        error = ''
        if (validate_csr_storage(stiffness) /= 0 .or. &
            validate_csr_storage(mass) /= 0) then
            error = 'Invalid modal stiffness or mass matrix'
            return
        end if
        if (constraints%size() /= size(stiffness,1) .or. &
            size(stiffness,2) /= size(stiffness,1) .or. &
            size(mass,1) /= size(stiffness,1) .or. &
            size(mass,2) /= size(stiffness,1)) then
            error = 'Modal matrices and constraints have incompatible dimensions'
            return
        end if
        n = constraints%free_size()
        if (n < 2 .or. options%count < 1 .or. options%count >= n) then
            error = 'Modal count must be positive and smaller than the free DOF count'
            return
        end if
        nc = options%basis_size
        if (nc == 0) nc = int(min(int(n,int64), &
            max(2_int64*options%count+1_int64,20_int64)))
        restart = options%linear_restart
        if (restart == 0) restart = min(n,50)
        if (.not. ieee_is_finite(options%shift) .or. &
            .not. ieee_is_finite(options%tolerance) .or. &
            .not. ieee_is_finite(options%linear_tolerance) .or. &
            .not. ieee_is_finite(options%drop_tolerance) .or. &
            .not. ieee_is_finite(options%residual_tolerance)) then
            error = 'Modal controls must be finite'
            return
        end if
        if (nc <= options%count .or. nc > n .or. &
            options%max_iterations < 1 .or. options%tolerance < 0d0 .or. &
            options%linear_tolerance <= 0d0 .or. &
            options%linear_tolerance >= 1d0 .or. &
            options%drop_tolerance < 0d0 .or. &
            options%residual_tolerance <= 0d0 .or. restart < 1 .or. &
            restart > n .or. options%linear_max_matvecs < 1) then
            error = 'Invalid modal solver controls'
            return
        end if
        call constraints%reduce_matrix(stiffness,kr,error)
        if (len(error) /= 0) return
        call constraints%reduce_matrix(mass,mr,error)
        if (len(error) /= 0) return
        shifted = kr - options%shift*mr
        if (validate_csr_storage(shifted) /= 0) then
            error = 'Shifted modal stiffness is invalid or nonfinite'
            return
        end if
        solver%n = n
        solver%use_sparse_direct = options%use_sparse_direct
        if (solver%use_sparse_direct) then
            call solver%direct%set_pattern(shifted)
            solver%direct%matrix%values = 0d0
            solver%direct%matrix%values(solver%direct%locate(shifted)) = &
                shifted%values
            call solver%direct%factor(flag)
            if (flag /= 0) then
                info%linear_status = flag
                write(details,'(i0)') flag
                error = 'Modal shifted direct factorization failed (status '// &
                    trim(details)//')'
                return
            end if
        else
            allocate(upper(n),stat=stat,errmsg=message)
            if (stat /= 0) then
                error = 'Cannot allocate modal solver workspace: '//trim(message)
                return
            end if
            call lu_factor(shifted,factors,upper, &
                droptol=options%drop_tolerance,flag=flag)
            if (flag == 0) flag = validate_msr_lu(factors,upper)
            if (flag /= 0) then
                info%linear_status = flag
                write(details,'(i0)') flag
                error = 'Modal shifted ILUT factorization failed (linalg status '// &
                    trim(details)//')'
                return
            end if
            solver%matrix = csr_operator(shifted)
            solver%preconditioner = ilu_preconditioner(factors,upper)
            solver%tolerance = options%linear_tolerance
            solver%restart = restart
            solver%max_matvecs = options%linear_max_matvecs
        end if
        kop = csr_operator(kr)
        mop = csr_operator(mr)
        call eigen_symmetric_checked(kop,mop,solver,options%count, &
            options%shift,eigenvalues,reduced,info%linalg_status, &
            info%arpack_status,info%linear_status,ncv=nc, &
            maxiter=options%max_iterations,tol=options%tolerance)
        if (info%linalg_status /= 0) then
            write(details,'(i0,a,i0,a,i0)') info%linalg_status, &
                ', ARPACK ',info%arpack_status,', inner ',info%linear_status
            error = 'Modal eigensolve failed (linalg '//trim(details)//')'
            return
        end if
        allocate(result(constraints%size(),options%count),stat=stat,errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate modal results: '//trim(message)
            return
        end if
        do i = 1, options%count
            mx = matmul(mr,reduced(:,i))
            mass_norm = dot_product(reduced(:,i),mx)
            if (.not. ieee_is_finite(mass_norm)) then
                error = 'Modal mass normalization is nonfinite'
                return
            end if
            if (mass_norm <= 0d0) then
                error = 'Mode has nonpositive generalized mass'
                return
            end if
            reduced(:,i) = reduced(:,i)/sqrt(mass_norm)
            kx = matmul(kr,reduced(:,i))
            mx = matmul(mr,reduced(:,i))
            residual = norm2(kx-eigenvalues(i)*mx)
            scale = (norm2(kr%values)+abs(eigenvalues(i))* &
                norm2(mr%values))*norm2(reduced(:,i))
            if (.not. ieee_is_finite(residual) .or. &
                .not. ieee_is_finite(scale)) then
                error = 'Modal residual is nonfinite'
                return
            end if
            if (residual > options%residual_tolerance*scale) then
                error = 'Modal eigenpair residual exceeds tolerance'
                return
            end if
            call constraints%expand(reduced(:,i),full,error,homogeneous=.true.)
            if (len(error) /= 0) return
            result(:,i) = full
        end do
        call move_alloc(eigenvalues,values)
        call move_alloc(result,modes)
    end subroutine
! ------------------------------------------------------------------------------
    pure function shift_size(this, dim) result(n)
        !! Return a dimension of the prepared shifted operator.
        class(modal_shift_solver), intent(in) :: this
            !! Prepared shifted solver.
        integer, intent(in) :: dim
            !! Dimension to query.
        integer :: n
            !! Requested dimension.
        n = 0
        if (dim == 1 .or. dim == 2) n = this%n
    end function
! ------------------------------------------------------------------------------
    subroutine shift_solve(this, rhs, x, status)
        !! Solve the shifted system with the prepared backend.
        class(modal_shift_solver), intent(in) :: this
            !! Prepared shifted solver.
        real(real64), intent(in) :: rhs(:)
            !! Shifted-system right-hand side.
        real(real64), intent(out) :: x(:)
            !! Solution on success.
        integer, intent(out) :: status
            !! Linalg solve status.
        real(real64), allocatable :: result(:)

        if (this%use_sparse_direct) then
            call this%direct%solve(rhs,x,status)
            return
        end if
        call gmres_solve(this%matrix,rhs,result, &
            preconditioner=this%preconditioner,tol=this%tolerance, &
            im=this%restart,maxits=this%max_matvecs,flag=status)
        if (status == 0) x = result
    end subroutine
end module
