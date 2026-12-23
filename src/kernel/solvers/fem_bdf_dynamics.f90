! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_bdf_dynamics
    !! BDF integration of second-order systems with fixed affine constraints.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix, matmul, size, &
        create_empty_csr_matrix, validate_csr_storage
    use diffeq, only : bdf, ode_container, ode_callback_error
    use fem_constraints, only : constraint_manager
    use fem_generalized_alpha, only : dynamic_problem
    use fem_nonlinear_solvers, only : nonlinear_ok, nonlinear_retry
    implicit none
    private
    public :: integrate_bdf_dynamics
    integer, parameter :: callback_fatal = 701, callback_retry = 702

    type :: bdf_context
        !! Borrowed problem and precomputed reduced matrices for one solve.
        class(dynamic_problem), pointer :: problem => null()
            !! Borrowed force and tangent callbacks.
        type(constraint_manager), pointer :: constraints => null()
            !! Borrowed fixed affine constraints.
        type(csr_matrix) :: mass, damping
            !! Reduced mass and damping matrices.
        logical :: has_damping = .false.
            !! True when damping was supplied.
        character(:), allocatable :: message
            !! Diagnostic retained across callback boundaries.
    end type
    type :: bdf_argument
        !! Indirection allows callbacks to preserve a diagnostic.
        type(bdf_context), pointer :: context => null()
            !! Context for the current BDF integration.
    end type
contains
! ------------------------------------------------------------------------------
    subroutine integrate_bdf_dynamics(problem, mass, constraints, solver, &
        times, initial_u, initial_v, output_times, displacements, velocities, &
        error, damping)
        !! Integrate M*a+C*v+force=0 after eliminating fixed constraints.
        class(dynamic_problem), target, intent(inout) :: problem
            !! Force and tangent callbacks; trial evaluations must not commit.
        type(csr_matrix), intent(in) :: mass
            !! Constant full mass matrix.
        type(constraint_manager), target, intent(in) :: constraints
            !! Fixed affine constraints, with at least one free coordinate.
        type(bdf), intent(inout) :: solver
            !! DIFFEQ BDF controls and diagnostics.
        real(real64), intent(in), dimension(:) :: times
            !! Increasing integration time grid.
        real(real64), intent(in), dimension(:) :: initial_u
            !! Constraint-consistent initial displacement.
        real(real64), intent(in), dimension(:) :: initial_v
            !! Constraint-consistent initial velocity.
        real(real64), allocatable, intent(out), dimension(:) :: output_times
            !! Output times, unallocated on failure.
        real(real64), allocatable, intent(out), dimension(:,:) :: displacements
            !! Full displacement at each output time.
        real(real64), allocatable, intent(out), dimension(:,:) :: velocities
            !! Full velocity at each output time.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(csr_matrix), optional, intent(in) :: damping
            !! Optional constant full viscous damping matrix.
        type(ode_container) :: equations
        type(ode_callback_error) :: status
        type(bdf_context), target :: context
        type(bdf_argument) :: argument
        real(real64), allocatable :: q(:), v(:), expanded(:), state(:)
        real(real64), allocatable :: result(:,:), tt(:), us(:,:), vs(:,:)
        integer :: n, nf, i
        character(32) :: code

        call solver%clear_buffer()
        error = ''
        if (size(times) < 2) then
            error = 'At least two BDF times are required'
            return
        end if
        if (.not. all(ieee_is_finite(times))) then
            error = 'BDF times must be finite'
            return
        end if
        if (any(times(2:) <= times(:size(times)-1))) then
            error = 'BDF times must be strictly increasing'
            return
        end if
        n = constraints%size()
        nf = constraints%free_size()
        if (nf < 1 .or. nf > huge(nf)/2 .or. &
            size(initial_u) /= n .or. size(initial_v) /= n) then
            error = 'Invalid BDF initial state or free coordinate count'
            return
        end if
        if (validate_csr_storage(mass) /= 0) then
            error = 'Invalid BDF mass matrix'
            return
        end if
        if (size(mass,1) /= n .or. size(mass,2) /= n) then
            error = 'BDF mass dimensions do not match constraints'
            return
        end if
        call constraints%coordinates(initial_u,q,error)
        if (len(error) /= 0) return
        call constraints%expand(q,expanded,error)
        if (len(error) /= 0) return
        if (.not. compatible(initial_u,expanded)) then
            error = 'Initial BDF displacement violates the constraints'
            return
        end if
        call constraints%coordinates(initial_v,v,error)
        if (len(error) /= 0) return
        call constraints%expand(v,expanded,error,homogeneous=.true.)
        if (len(error) /= 0) return
        if (.not. compatible(initial_v,expanded)) then
            error = 'Initial BDF velocity violates the constraints'
            return
        end if
        call constraints%reduce_matrix(mass,context%mass,error)
        if (len(error) /= 0) return
        if (present(damping)) then
            if (validate_csr_storage(damping) /= 0) then
                error = 'Invalid BDF damping matrix'
                return
            end if
            if (size(damping,1) /= n .or. size(damping,2) /= n) then
                error = 'BDF damping dimensions do not match constraints'
                return
            end if
            call constraints%reduce_matrix(damping,context%damping,error)
            if (len(error) /= 0) return
            context%has_damping = .true.
        end if
        context%problem => problem
        context%constraints => constraints
        context%message = ''
        argument%context => context
        equations%fcn_aware => bdf_rhs
        equations%sparse_jacobian_aware => bdf_jacobian
        equations%sparse_mass_matrix_aware => bdf_mass
        state = [q,v]
        call solver%solve(equations,times,state,err=status,args=argument)
        if (status%error_flag /= 0 .or. &
            .not. solver%get_integration_successful()) then
            write(code,'(i0)') status%error_flag
            error = 'Structural BDF integration failed (status '// &
                trim(code)//')'
            if (status%error_flag == callback_fatal .or. &
                status%error_flag == callback_retry) then
                if (len(context%message) > 0) &
                    error = error//': '//context%message
            end if
            return
        end if
        result = solver%get_solution()
        if (size(result,2) /= 2*nf+1 .or. size(result,1) < 2) then
            error = 'BDF returned an invalid structural solution shape'
            return
        end if
        if (.not. all(ieee_is_finite(result))) then
            error = 'BDF returned nonfinite structural solution data'
            return
        end if
        if (any(result(2:,1) <= result(:size(result,1)-1,1))) then
            error = 'BDF returned non-increasing output times'
            return
        end if
        if (size(times) > 2) then
            if (size(result,1) /= size(times)) then
                error = 'BDF did not return every requested time'
                return
            end if
            if (any(result(:,1) /= times)) then
                error = 'BDF returned unexpected output times'
                return
            end if
        end if
        if (result(1,1) /= times(1) .or. &
            abs(result(size(result,1),1)-times(size(times))) > &
            64d0*epsilon(1d0)*max(1d0,abs(times(size(times))))) then
            error = 'BDF did not return the full integration interval'
            return
        end if
        allocate(tt(size(result,1)),us(n,size(result,1)),vs(n,size(result,1)))
        tt = result(:,1)
        do i = 1, size(tt)
            call constraints%expand(result(i,2:nf+1),expanded,error)
            if (len(error) /= 0) return
            us(:,i) = expanded
            call constraints%expand(result(i,nf+2:),expanded,error, &
                homogeneous=.true.)
            if (len(error) /= 0) return
            vs(:,i) = expanded
        end do
        call move_alloc(tt,output_times)
        call move_alloc(us,displacements)
        call move_alloc(vs,velocities)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine bdf_rhs(time, state, rhs, status, args)
        !! Form the reduced first-order structural right-hand side.
        real(real64), intent(in) :: time
            !! Evaluation time.
        real(real64), intent(in), dimension(:) :: state
            !! Reduced trial state.
        real(real64), intent(out), dimension(:) :: rhs
            !! Right-hand side [velocity, -reduced force].
        type(ode_callback_error), intent(out) :: status
            !! DIFFEQ callback status.
        class(*), optional, intent(in) :: args
            !! Per-solve context.
        real(real64), allocatable :: full(:), force(:), reduced(:)
        character(:), allocatable :: error
        integer :: nf, evaluation

        status = ode_callback_error()
        if (.not. present(args)) then
            status%error_flag = callback_fatal
            return
        end if
        select type (args)
        type is (bdf_argument)
            block
                type(bdf_context), pointer :: ctx
                ctx => args%context
                nf = ctx%constraints%free_size()
                call ctx%constraints%expand(state(:nf),full,error)
                if (len(error) /= 0) then
                    call failure(ctx,error,status,.false.)
                    return
                end if
                allocate(force(size(full)))
                call ctx%problem%residual(time,full,force,evaluation,error)
                if (.not. allocated(error)) then
                    call failure(ctx,'Force callback did not return an error', &
                        status,.false.)
                    return
                end if
                if (evaluation /= nonlinear_ok .or. len(error) /= 0) then
                    call failure(ctx,error,status,evaluation == nonlinear_retry)
                    return
                end if
                call ctx%constraints%reduce_vector(force,reduced,error)
                if (len(error) /= 0) then
                    call failure(ctx,error,status,.false.)
                    return
                end if
                rhs(:nf) = state(nf+1:)
                rhs(nf+1:) = -reduced
                if (ctx%has_damping) rhs(nf+1:) = rhs(nf+1:)- &
                    matmul(ctx%damping,state(nf+1:))
            end block
        class default
            status%error_flag = callback_fatal
        end select
    end subroutine
! ------------------------------------------------------------------------------
    subroutine bdf_jacobian(time, state, jac, status, args)
        !! Form [0 I; -T^T*K*T -T^T*C*T].
        real(real64), intent(in) :: time
            !! Evaluation time.
        real(real64), intent(in), dimension(:) :: state
            !! Reduced trial state.
        type(csr_matrix), intent(out) :: jac
            !! Sparse first-order RHS Jacobian.
        type(ode_callback_error), intent(out) :: status
            !! DIFFEQ callback status.
        class(*), optional, intent(in) :: args
            !! Per-solve context.
        type(csr_matrix) :: full_k, reduced_k, empty
        real(real64), allocatable :: full(:)
        character(:), allocatable :: error
        integer :: nf
        status = ode_callback_error()
        if (.not. present(args)) then
            status%error_flag = callback_fatal
            return
        end if
        select type (args)
        type is (bdf_argument)
            block
                type(bdf_context), pointer :: ctx
                ctx => args%context
                nf = ctx%constraints%free_size()
                call ctx%constraints%expand(state(:nf),full,error)
                if (len(error) /= 0) then
                    call failure(ctx,error,status,.false.)
                    return
                end if
                call ctx%problem%tangent(time,full,full_k,error)
                if (.not. allocated(error)) then
                    call failure(ctx, &
                        'Tangent callback did not return an error',status, &
                        .false.)
                    return
                end if
                if (len(error) == 0) &
                    call ctx%constraints%reduce_matrix(full_k,reduced_k,error)
                if (len(error) /= 0) then
                    call failure(ctx,error,status,.false.)
                    return
                end if
                reduced_k%values = -reduced_k%values
                if (ctx%has_damping) then
                    empty = ctx%damping
                    empty%values = -empty%values
                else
                    empty = create_empty_csr_matrix(nf,nf,0)
                    empty%row_indices = 1
                end if
                call block_matrix(reduced_k,empty,.false.,jac,error)
                if (len(error) /= 0) call failure(ctx,error,status,.false.)
            end block
        class default
            status%error_flag = callback_fatal
        end select
    end subroutine
! ------------------------------------------------------------------------------
    subroutine bdf_mass(time, state, mass, status, args)
        !! Return the constant block mass matrix diag(I,T^T*M*T).
        real(real64), intent(in) :: time
            !! Evaluation time, unused for constant mass.
        real(real64), intent(in), dimension(:) :: state
            !! Reduced trial state, unused for constant mass.
        type(csr_matrix), intent(out) :: mass
            !! Sparse first-order mass matrix.
        type(ode_callback_error), intent(out) :: status
            !! DIFFEQ callback status.
        class(*), optional, intent(in) :: args
            !! Per-solve context.
        type(csr_matrix) :: empty
        character(:), allocatable :: error
        integer :: nf
        status = ode_callback_error()
        if (.not. present(args)) then
            status%error_flag = callback_fatal
            return
        end if
        select type (args)
        type is (bdf_argument)
            block
                type(bdf_context), pointer :: ctx
                ctx => args%context
                nf = ctx%constraints%free_size()
                empty = create_empty_csr_matrix(nf,nf,0)
                empty%row_indices = 1
                call block_matrix(empty,ctx%mass,.true.,mass,error)
                if (len(error) /= 0) call failure(ctx,error,status,.false.)
            end block
        class default
            status%error_flag = callback_fatal
        end select
    end subroutine
! ------------------------------------------------------------------------------
    subroutine block_matrix(left, right, diagonal, result, error)
        !! Combine two reduced matrices with an identity in the upper block.
        type(csr_matrix), intent(in) :: left
            !! Lower-left reduced matrix.
        type(csr_matrix), intent(in) :: right
            !! Lower-right reduced matrix.
        logical, intent(in) :: diagonal
            !! True places the identity on the diagonal instead of upper right.
        type(csr_matrix), intent(out) :: result
            !! Combined sparse matrix.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        integer :: n, i, p, k
        integer(int64) :: count
        error = ''
        n = size(left,1)
        count = int(n,int64)+int(size(left%values),int64)+ &
            int(size(right%values),int64)
        if (n > (huge(n)-1)/2 .or. count >= int(huge(n),int64)) then
            error = 'BDF block matrix exceeds integer capacity'
            return
        end if
        result = create_empty_csr_matrix(2*n,2*n,int(count))
        k = 0
        result%row_indices(1) = 1
        do i = 1, n
            k = k+1
            result%column_indices(k) = i
            if (.not. diagonal) result%column_indices(k) = n+i
            result%values(k) = 1d0
            result%row_indices(i+1) = k+1
        end do
        do i = 1, n
            do p = left%row_indices(i),left%row_indices(i+1)-1
                k = k+1
                result%column_indices(k) = left%column_indices(p)
                result%values(k) = left%values(p)
            end do
            do p = right%row_indices(i),right%row_indices(i+1)-1
                k = k+1
                result%column_indices(k) = n+right%column_indices(p)
                result%values(k) = right%values(p)
            end do
            result%row_indices(n+i+1) = k+1
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine failure(context, message, status, retry)
        !! Propagate a callback failure and retain its diagnostic.
        type(bdf_context), intent(inout) :: context
            !! Per-solve context.
        character(*), intent(in) :: message
            !! Callback diagnostic.
        type(ode_callback_error), intent(out) :: status
            !! DIFFEQ status.
        logical, intent(in) :: retry
            !! Whether the callback failure is recoverable.
        context%message = message
        status = ode_callback_error()
        status%error_flag = callback_fatal
        status%recoverable_error = retry
        if (retry) status%error_flag = callback_retry
    end subroutine
! ------------------------------------------------------------------------------
    logical function compatible(x, expected)
        !! Check a full state against its constraint reconstruction.
        real(real64), intent(in), dimension(:) :: x
            !! Vector to check.
        real(real64), intent(in), dimension(:) :: expected
            !! Expected or reconstructed vector.
        compatible = all(abs(x-expected) <= &
            64d0*epsilon(1d0)*max(1d0,abs(x),abs(expected)))
    end function
end module
