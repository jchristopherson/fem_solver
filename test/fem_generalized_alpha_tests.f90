! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module generalized_alpha_test_model
    !! A one-degree-of-freedom harmonic oscillator.
    use iso_fortran_env, only : real64
    use linalg_sparse, only : csr_matrix, dense_to_csr
    use fem_kernel, only : dynamic_problem, nonlinear_ok, nonlinear_retry, &
        nonlinear_error
    implicit none
    type, extends(dynamic_problem) :: oscillator
        !! Linear spring with optional viscous damping in the integrator.
        real(real64) :: force_rate = 0d0
            !! Coefficient of a time-linear applied force.
        real(real64) :: maximum_displacement = huge(1d0)
            !! Upper bound used to exercise recoverable trials.
        logical :: fatal_domain = .false.
            !! Report a fatal error instead of a recoverable trial.
        logical :: fail_tangent = .false.
            !! Report a tangent callback failure.
    contains
        procedure :: residual => spring_residual
        procedure :: tangent => spring_tangent
    end type
contains
    subroutine spring_residual(this,time,x,residual,status,error)
        !! Evaluate unit spring force.
        class(oscillator), intent(inout) :: this
            !! Oscillator.
        real(real64), intent(in) :: time
            !! Evaluation time.
        real(real64), intent(in), dimension(:) :: x
            !! Trial displacement vector.
        real(real64), intent(out), dimension(:) :: residual
            !! Force residual.
        integer, intent(out) :: status
            !! Successful callback status.
        character(:), allocatable, intent(out) :: error
            !! Empty success status.
        residual = x-this%force_rate*time
        status = nonlinear_ok
        error = ''
        if (any(x > this%maximum_displacement)) then
            status = nonlinear_retry
            error = 'Oscillator trial outside domain'
            if (this%fatal_domain) status = nonlinear_error
        end if
    end subroutine
    subroutine spring_tangent(this,time,x,tangent,error)
        !! Evaluate unit spring tangent.
        class(oscillator), intent(inout) :: this
            !! Oscillator.
        real(real64), intent(in) :: time
            !! Evaluation time.
        real(real64), intent(in), dimension(:) :: x
            !! Trial displacement vector.
        type(csr_matrix), intent(out) :: tangent
            !! Unit spring tangent.
        character(:), allocatable, intent(out) :: error
            !! Empty success status.
        real(real64), allocatable :: dense(:,:)
        integer :: i
        if (this%fail_tangent) then
            error = 'Oscillator tangent failed'
            return
        end if
        allocate(dense(size(x),size(x)),source=0d0)
        do i = 1, size(x)
            dense(i,i) = 1d0
        end do
        tangent = dense_to_csr(dense)
        error = ''
    end subroutine
end module

program fem_generalized_alpha_tests
    !! Verify conservative second-order structural dynamics.
    use iso_fortran_env, only : real64
    use linalg_sparse, only : csr_matrix, dense_to_csr
    use diffeq, only : bdf
    use fem_kernel, only : constraint_manager, csr_gmres_solver, &
        newton_solver, nonlinear_solver_info, generalized_alpha_step, &
        adaptive_generalized_alpha_step, generalized_alpha_options, &
        generalized_alpha_info, integrate_generalized_alpha, &
        integrate_bdf_dynamics
    use generalized_alpha_test_model, only : oscillator
    implicit none
    type(oscillator) :: model
    type(constraint_manager) :: constraints
    type(csr_gmres_solver) :: linear
    type(newton_solver) :: newton
    type(nonlinear_solver_info) :: info
    type(generalized_alpha_info) :: integration_info
    type(generalized_alpha_options) :: options
    type(csr_matrix) :: mass
    real(real64), allocatable :: u(:), v(:), a(:), un(:), vn(:), an(:)
    real(real64), allocatable :: times(:), us(:,:), vs(:,:), as(:,:)
    real(real64) :: t, energy, accepted, suggested, estimate, loose, tight
    integer :: i, attempts
    character(:), allocatable :: error

    mass = dense_to_csr(reshape([1d0],[1,1]))
    call constraints%initialize_relations(1,[integer ::], &
        [real(real64) ::],[1],[integer ::],[real(real64) ::],error)
    call require(error == '', 'oscillator constraints')
    linear%relative_tolerance = 1d-12
    newton%absolute_tolerance = 1d-12
    u = [1d0]
    v = [0d0]
    a = [-1d0]
    t = 0d0
    do i = 1, 200
        call generalized_alpha_step(model,mass,constraints,linear,newton, &
            t,0.01d0,1d0,u,v,a,un,vn,an,info,error)
        call require(error == '', 'oscillator step: '//error)
        call move_alloc(un,u)
        call move_alloc(vn,v)
        call move_alloc(an,a)
        t = t+0.01d0
    end do
    energy = (u(1)**2+v(1)**2)/2d0
    call require(abs(u(1)-cos(t)) < 2d-5 .and. &
        abs(v(1)+sin(t)) < 2d-5, 'oscillator trajectory')
    call require(abs(energy-0.5d0) < 1d-10, &
        'undamped fixed-step energy')
    call generalized_alpha_step(model,mass,constraints,linear,newton, &
        t,-0.01d0,1d0,u,v,a,un,vn,an,info,error)
    call require(len(error) > 0 .and. .not. allocated(un) .and. &
        .not. allocated(vn) .and. .not. allocated(an), 'reject invalid step')
    u = [1d0]
    v = [0d0]
    a = [-1d0]
    call adaptive_generalized_alpha_step(model,mass,constraints,linear, &
        newton,0d0,1d0,1d-5,1d0,1d0,1d-6,1d-8,1d-8,20,u,v,a,un,vn,an, &
        accepted,suggested,estimate,attempts,info,error)
    call require(error == '', 'adaptive oscillator step: '//error)
    call require(attempts > 1 .and. accepted < 1d0 .and. estimate <= 1d0, &
        'adaptive error control rejects a large step')
    call require(abs(un(1)-cos(accepted)) < 1d-6 .and. &
        abs(vn(1)+sin(accepted)) < 1d-6 .and. suggested > 0d0, &
        'accepted adaptive state follows exact oscillator')
    call require(u(1) == 1d0 .and. v(1) == 0d0 .and. a(1) == -1d0, &
        'adaptive trials do not modify input state')
    call adaptive_generalized_alpha_step(model,mass,constraints,linear, &
        newton,0d0,1d0,1d0,1d0,1d0,1d-12,1d-12,1d-12,20,u,v,a,un,vn,an, &
        accepted,suggested,estimate,attempts,info,error)
    call require(len(error) > 0 .and. .not. allocated(un) .and. &
        accepted == 0d0, 'minimum adaptive step failure')
    model%maximum_displacement = 1.1d0
    v = [1d0]
    call adaptive_generalized_alpha_step(model,mass,constraints,linear, &
        newton,0d0,1d0,1d-5,1d0,1d0,1d-4,1d-5,1d-5,30,u,v,a,un,vn,an, &
        accepted,suggested,estimate,attempts,info,error)
    call require(error == '' .and. attempts > 1 .and. accepted < 1d0, &
        'adaptive step retries recoverable predictor failures: '//error)
    call adaptive_generalized_alpha_step(model,mass,constraints,linear, &
        newton,0d0,1d0,1d0,1d0,1d0,1d-4,1d-5,1d-5,30,u,v,a,un,vn,an, &
        accepted,suggested,estimate,attempts,info,error)
    call require(index(error,'Oscillator trial outside domain') > 0 .and. &
        .not. allocated(un), 'minimum step preserves trial diagnostic')
    model%fatal_domain = .true.
    call adaptive_generalized_alpha_step(model,mass,constraints,linear, &
        newton,0d0,1d0,1d-5,1d0,1d0,1d-4,1d-5,1d-5,30,u,v,a,un,vn,an, &
        accepted,suggested,estimate,attempts,info,error)
    call require(index(error,'Oscillator trial outside domain') > 0 .and. &
        attempts == 1, 'fatal force failure is not retried')
    model%fatal_domain = .false.
    model%maximum_displacement = huge(1d0)
    loose = adaptive_error(1d-3,0.3d0)
    tight = adaptive_error(1d-6,0.3d0)
    call require(tight < loose .and. tight < 2d-4, &
        'variable-step damped generalized-alpha converges with tolerance')
    options%adaptive = .false.
    options%step = 0.01d0
    call integrate_generalized_alpha(model,mass,constraints,linear,newton, &
        options,[0d0,0.5d0,1d0],[1d0],[0d0],[-1d0],times,us,vs,as, &
        integration_info,error)
    call require(error == '', 'fixed trajectory integration: '//error)
    call require(size(times) == 3 .and. all(times == [0d0,0.5d0,1d0]), &
        'fixed requested output times')
    call require(abs(us(1,3)-cos(1d0)) < 1d-5 .and. &
        integration_info%accepted_steps == 100, 'fixed trajectory accuracy')
    call integrate_generalized_alpha(model,mass,constraints,linear,newton, &
        options,[0d0,0.025d0],[1d0],[0d0],[-1d0],times,us,vs,as, &
        integration_info,error)
    call require(len(error) > 0 .and. .not. allocated(times), &
        'reject fixed grids not aligned with step')
    options%adaptive = .true.
    options%step = 0.4d0
    options%relative_tolerance = 1d-6
    call integrate_generalized_alpha(model,mass,constraints,linear,newton, &
        options,[0d0,0.5d0,1d0],[1d0],[0d0],[-1d0],times,us,vs,as, &
        integration_info,error)
    call require(error == '', 'adaptive trajectory integration: '//error)
    call require(size(times) == 3 .and. all(times == [0d0,0.5d0,1d0]), &
        'adaptive requested output times')
    call require(abs(us(1,3)-cos(1d0)) < 2d-5 .and. &
        integration_info%rejected_steps > 0, 'adaptive trajectory accuracy')
    call integrate_generalized_alpha(model,mass,constraints,linear,newton, &
        options,[0d0,0.1d0],[1d0],[0d0],[-1d0],times,us,vs,as, &
        integration_info,error)
    call require(error == '' .and. size(times) > 2 .and. &
        times(size(times)) == 0.1d0, 'adaptive accepted-step output')
    options%adaptive = .false.
    options%step = 0.01d0
    model%force_rate = 1d0
    call integrate_generalized_alpha(model,mass,constraints,linear,newton, &
        options,[0d0,0.5d0,1d0],[0d0],[0d0],[0d0],times,us,vs,as, &
        integration_info,error)
    call require(error == '' .and. abs(us(1,3)-(1d0-sin(1d0))) < 1d-5, &
        'time-dependent force uses the weighted evaluation time')
    call test_affine_damping()
    call test_bdf()
contains
    subroutine test_bdf()
        !! Check reduced BDF dynamics against an affine damped oscillator.
        type(oscillator) :: spring
        type(constraint_manager) :: coupled
        type(csr_matrix) :: m, c
        type(bdf) :: integrator
        real(real64), allocatable :: tt(:), xx(:,:), vv(:,:)
        real(real64) :: omega, exact
        character(:), allocatable :: message
        m = dense_to_csr(reshape([1d0,0d0,0d0,1d0],[2,2]))
        c = dense_to_csr(reshape([0.4d0,0d0,0d0,0.4d0],[2,2]))
        call coupled%initialize_relations(2,[1],[1d0],[1,2],[2],[2d0], &
            message)
        call require(message == '', 'BDF affine constraints')
        call integrator%set_absolute_tolerance(1d-9)
        call integrator%set_relative_tolerance(1d-8)
        call integrate_bdf_dynamics(spring,m,coupled,integrator, &
            [0d0,0.5d0,1d0],[1d0,0d0],[0d0,0d0],tt,xx,vv,message,c)
        call require(message == '', 'BDF affine trajectory: '//message)
        omega = sqrt(0.96d0)
        exact = 0.4d0*(exp(-0.2d0)*(cos(omega)+ &
            0.2d0*sin(omega)/omega)-1d0)
        call require(size(tt) == 3 .and. abs(xx(2,3)-exact) < 1d-6, &
            'BDF damped trajectory and requested output')
        call require(maxval(abs(xx(1,:)-1d0-2d0*xx(2,:))) < 1d-12 .and. &
            maxval(abs(vv(1,:)-2d0*vv(2,:))) < 1d-12, &
            'BDF preserves affine and homogeneous constraints')
        call integrate_bdf_dynamics(spring,m,coupled,integrator, &
            [0d0,1d0],[1d0,0d0],[0d0,0d0],tt,xx,vv,message)
        call require(message == '', 'BDF accepted points: '//message)
        call require(size(tt) > 2 .and. &
            abs(xx(2,size(tt))-0.4d0*(cos(1d0)-1d0)) < 1d-6, &
            'BDF undamped trajectory and accepted-step output')
        call integrate_bdf_dynamics(spring,m,coupled,integrator, &
            [0d0,1d0],[1d0,0d0],[1d0,0d0],tt,xx,vv,message)
        call require(len(message) > 0 .and. .not. allocated(tt), &
            'BDF rejects incompatible initial velocity')
        spring%maximum_displacement = 0d0
        spring%fatal_domain = .true.
        call integrate_bdf_dynamics(spring,m,coupled,integrator, &
            [0d0,1d0],[1d0,0d0],[0d0,0d0],tt,xx,vv,message)
        call require(index(message,'Oscillator trial outside domain') > 0, &
            'BDF propagates force callback diagnostics')
        spring%fatal_domain = .false.
        spring%maximum_displacement = huge(1d0)
        spring%fail_tangent = .true.
        call integrate_bdf_dynamics(spring,m,coupled,integrator, &
            [0d0,1d0],[1d0,0d0],[0d0,0d0],tt,xx,vv,message)
        call require(index(message,'Oscillator tangent failed') > 0 .and. &
            .not. allocated(tt), 'BDF propagates tangent callback diagnostics')
    end subroutine

    subroutine test_affine_damping()
        !! Check damping and affine constraints against a reduced oscillator.
        type(oscillator) :: spring
        type(constraint_manager) :: coupled
        type(csr_matrix) :: m, c
        type(generalized_alpha_options) :: controls
        type(generalized_alpha_info) :: stats
        real(real64), allocatable :: tt(:), xx(:,:), vv(:,:), aa(:,:), tmp(:)
        real(real64) :: omega, exact
        character(:), allocatable :: message

        m = dense_to_csr(reshape([1d0,0d0,0d0,1d0],[2,2]))
        c = dense_to_csr(reshape([0.4d0,0d0,0d0,0.4d0],[2,2]))
        call coupled%initialize_relations(2,[1],[1d0],[1,2],[2],[2d0], &
            message)
        call require(message == '', 'affine dynamic constraint')
        controls%adaptive = .false.
        controls%step = 0.01d0
        call integrate_generalized_alpha(spring,m,coupled,linear,newton, &
            controls,[0d0,1d0],[1d0,0d0],[0d0,0d0],[-0.8d0,-0.4d0], &
            tt,xx,vv,aa,stats,message,c)
        call require(message == '', 'damped affine trajectory: '//message)
        omega = sqrt(0.96d0)
        exact = 0.4d0*(exp(-0.2d0)*(cos(omega)+ &
            0.2d0*sin(omega)/omega)-1d0)
        call require(abs(xx(2,size(tt))-exact) < 1d-5, &
            'damped affine oscillator agrees with analytical solution')
        call require(maxval(abs(xx(1,:)-1d0-2d0*xx(2,:))) < 1d-12 .and. &
            maxval(abs(vv(1,:)-2d0*vv(2,:))) < 1d-12 .and. &
            maxval(abs(aa(1,:)-2d0*aa(2,:))) < 1d-10, &
            'affine displacement and homogeneous derivative constraints')
        call integrate_generalized_alpha(spring,m,coupled,linear,newton, &
            controls,[0d0,1d0],[1d0,0d0],[0d0,0d0],[0d0,-0.4d0], &
            tt,xx,vv,aa,stats,message,c)
        call require(len(message) > 0 .and. .not. allocated(tt), &
            'reject incompatible initial acceleration')

        call coupled%initialize_relations(2,[1],[1d16],[1,2],[2],[2d0], &
            message)
        call require(message == '', 'large affine offset')
        call coupled%expand([1d0],tmp,message,homogeneous=.true.)
        call require(message == '', 'homogeneous expansion: '//message)
        call require(all(tmp == [2d0,1d0]), &
            'homogeneous expansion avoids cancellation by affine offset')
        call coupled%initialize_relations(2,[1,2],[1d0,2d0], &
            [1,1,1],[integer ::],[real(real64) ::],message)
        call require(message == '', 'fully constrained dynamic system')
        call integrate_generalized_alpha(spring,m,coupled,linear,newton, &
            controls,[0d0,0.02d0],[1d0,2d0],[0d0,0d0],[0d0,0d0], &
            tt,xx,vv,aa,stats,message,c)
        call require(message == '', 'fully constrained trajectory: '//message)
        call require(maxval(abs(xx(1,:)-1d0)) < 1d-12 .and. &
            maxval(abs(xx(2,:)-2d0)) < 1d-12, &
            'fully constrained system remains fixed')
    end subroutine

    real(real64) function adaptive_error(tolerance, rho) result(error_norm)
        !! Integrate the oscillator with adaptive steps to a fixed end time.
        real(real64), intent(in) :: tolerance
            !! Relative and absolute solver tolerance.
        real(real64), intent(in) :: rho
            !! High-frequency spectral radius.
        real(real64), allocatable :: x(:), xd(:), xdd(:), xn(:), vn(:), an(:)
        real(real64) :: time, h, taken, next_h, err
        integer :: count, trials
        character(:), allocatable :: message
        x = [1d0]
        xd = [0d0]
        xdd = [-1d0]
        time = 0d0
        h = 0.5d0
        count = 0
        do while (time < 2d0)
            h = min(h,2d0-time)
            call adaptive_generalized_alpha_step(model,mass,constraints, &
                linear,newton,time,h,1d-8,1d0,rho,tolerance,tolerance, &
                tolerance,30,x,xd,xdd,xn,vn,an,taken,next_h,err,trials, &
                info,message)
            call require(message == '', 'adaptive trajectory: '//message)
            time = time+taken
            h = next_h
            call move_alloc(xn,x)
            call move_alloc(vn,xd)
            call move_alloc(an,xdd)
            count = count+1
            call require(count < 10000, 'adaptive trajectory step budget')
        end do
        error_norm = max(abs(x(1)-cos(2d0)),abs(xd(1)+sin(2d0)))
    end function

    subroutine require(condition, message)
        !! Stop on a failed assertion.
        logical, intent(in) :: condition
            !! Expected true condition.
        character(*), intent(in) :: message
            !! Failure description.
        if (.not. condition) then
            write(*,'(a)') 'FAIL: '//message
            error stop 1
        end if
    end subroutine
end program
