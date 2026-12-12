! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module ggl_test_models
    !! A free particle constrained to a unit circle.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use linalg_sparse, only : csr_matrix, dense_to_csr
    use fem_kernel, only : dynamic_problem, holonomic_constraints, &
        nonlinear_ok, nonlinear_retry, nonlinear_error
    implicit none
    type, extends(dynamic_problem) :: free_particle
        !! Force-free motion with optional callback failure.
        logical :: fail = .false.
            !! Force every evaluation to fail.
        real(real64) :: failure_time = huge(1d0)
            !! Force evaluations at or after this time to fail.
        real(real64) :: force_rate = 0d0
            !! Time-linear force on the last coordinate.
    contains
        procedure :: residual => particle_force
        procedure :: tangent => particle_tangent
    end type
    type, extends(holonomic_constraints) :: circle
        !! Constraint g(u)=u(1)**2+u(2)**2-1.
        logical :: singular = .false.
            !! Return a rank-deficient Jacobian.
        logical :: fail = .false.
            !! Fail position evaluations.
        logical :: fail_curvature = .false.
            !! Fail curvature evaluations.
        logical :: nonfinite = .false.
            !! Return a nonfinite position residual.
    contains
        procedure :: residual => circle_residual
        procedure :: jacobian => circle_jacobian
        procedure :: curvature => circle_curvature
    end type
    type, extends(holonomic_constraints) :: two_fixed
        !! Two independent affine constraints in three dimensions.
    contains
        procedure :: residual => two_residual
        procedure :: jacobian => two_jacobian
        procedure :: curvature => two_curvature
    end type
contains
    subroutine particle_force(this, time, x, residual, status, error)
        !! Evaluate a time-linear applied force.
        class(free_particle), intent(inout) :: this
            !! Particle force and failure controls.
        real(real64), intent(in) :: time
            !! Evaluation time.
        real(real64), intent(in), dimension(:) :: x
            !! Trial displacement vector.
        real(real64), intent(out), dimension(:) :: residual
            !! Internal minus applied force.
        integer, intent(out) :: status
            !! Nonlinear callback status.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        residual = 0d0
        residual(size(residual)) = -this%force_rate*time
        status = nonlinear_ok
        error = ''
        if (this%fail .or. time >= this%failure_time) then
            status = nonlinear_retry
            error = 'Particle trial rejected'
        end if
    end subroutine
    subroutine particle_tangent(this, time, x, tangent, error)
        !! Supply the zero displacement tangent.
        class(free_particle), intent(inout) :: this
            !! Particle model.
        real(real64), intent(in) :: time
            !! Evaluation time.
        real(real64), intent(in), dimension(:) :: x
            !! Trial displacement vector.
        type(csr_matrix), intent(out) :: tangent
            !! Zero displacement tangent.
        character(:), allocatable, intent(out) :: error
            !! Empty on success.
        tangent = dense_to_csr(reshape([0d0,0d0,0d0,0d0],[2,2]))
        error = ''
    end subroutine
    subroutine circle_residual(this, u, value, status, error)
        !! Evaluate the unit-circle constraint.
        class(circle), intent(inout) :: this
            !! Circle constraint and failure controls.
        real(real64), intent(in), dimension(:) :: u
            !! Trial displacement.
        real(real64), intent(out), dimension(:) :: value
            !! Circle constraint residual.
        integer, intent(out) :: status
            !! Nonlinear callback status.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        value(1) = dot_product(u,u)-1d0
        if (this%nonfinite) value = ieee_value(0d0,ieee_quiet_nan)
        status = nonlinear_ok
        error = ''
        if (this%fail) then
            status = nonlinear_error
            error = 'Constraint evaluation failed'
        end if
    end subroutine
    subroutine circle_jacobian(this, u, jacobian, status, error)
        !! Evaluate the circle gradient.
        class(circle), intent(inout) :: this
            !! Circle constraint and singularity control.
        real(real64), intent(in), dimension(:) :: u
            !! Trial displacement.
        real(real64), intent(out), dimension(:,:) :: jacobian
            !! Constraint gradient.
        integer, intent(out) :: status
            !! Nonlinear callback status.
        character(:), allocatable, intent(out) :: error
            !! Empty on success.
        jacobian(1,:) = 2d0*u
        if (this%singular) jacobian = 0d0
        status = nonlinear_ok
        error = ''
    end subroutine
    subroutine circle_curvature(this, u, direction, velocity, value, &
        status, error)
        !! Evaluate the circle's directional curvature.
        class(circle), intent(inout) :: this
            !! Circle constraint and failure control.
        real(real64), intent(in), dimension(:) :: u
            !! Full displacement.
        real(real64), intent(in), dimension(:) :: direction
            !! Constraint Jacobian directional derivative argument.
        real(real64), intent(in), dimension(:) :: velocity
            !! Velocity vector.
        real(real64), intent(out), dimension(:) :: value
            !! Directional constraint curvature.
        integer, intent(out) :: status
            !! Nonlinear callback status.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        value(1) = 2d0*dot_product(direction,velocity)
        status = nonlinear_ok
        error = ''
        if (this%fail_curvature) then
            status = nonlinear_error
            error = 'Curvature evaluation failed'
        end if
    end subroutine
    subroutine two_residual(this, u, value, status, error)
        !! Evaluate both affine constraints.
        class(two_fixed), intent(inout) :: this
            !! Affine constraint model.
        real(real64), intent(in), dimension(:) :: u
            !! Trial displacement.
        real(real64), intent(out), dimension(:) :: value
            !! Two constraint residuals.
        integer, intent(out) :: status
            !! Nonlinear callback status.
        character(:), allocatable, intent(out) :: error
            !! Empty on success.
        value = u(:2)-[1d0,2d0]
        status = nonlinear_ok
        error = ''
    end subroutine
    subroutine two_jacobian(this, u, jacobian, status, error)
        !! Evaluate the constant constraint Jacobian.
        class(two_fixed), intent(inout) :: this
            !! Affine constraint model.
        real(real64), intent(in), dimension(:) :: u
            !! Trial displacement.
        real(real64), intent(out), dimension(:,:) :: jacobian
            !! Constant constraint Jacobian.
        integer, intent(out) :: status
            !! Nonlinear callback status.
        character(:), allocatable, intent(out) :: error
            !! Empty on success.
        jacobian = 0d0
        jacobian(1,1) = 1d0
        jacobian(2,2) = 1d0
        status = nonlinear_ok
        error = ''
    end subroutine
    subroutine two_curvature(this, u, direction, velocity, value, &
        status, error)
        !! Return zero curvature for affine constraints.
        class(two_fixed), intent(inout) :: this
            !! Affine constraint model.
        real(real64), intent(in), dimension(:) :: u
            !! Full displacement.
        real(real64), intent(in), dimension(:) :: direction
            !! Constraint Jacobian directional derivative argument.
        real(real64), intent(in), dimension(:) :: velocity
            !! Velocity vector.
        real(real64), intent(out), dimension(:) :: value
            !! Zero constraint curvature.
        integer, intent(out) :: status
            !! Nonlinear callback status.
        character(:), allocatable, intent(out) :: error
            !! Empty on success.
        value = 0d0
        status = nonlinear_ok
        error = ''
    end subroutine
end module

program fem_ggl_dynamics_tests
    !! Check GGL trajectories, multipliers and propagated failures.
    use iso_fortran_env, only : real64
    use linalg_sparse, only : csr_matrix, dense_to_csr
    use diffeq, only : bdf
    use fem_kernel, only : integrate_bdf_ggl
    use ggl_test_models, only : free_particle, circle, two_fixed
    implicit none
    type(free_particle) :: problem
    type(circle) :: constraints
    type(csr_matrix) :: mass, damping, singular_mass
    type(bdf) :: solver
    real(real64), allocatable :: times(:), u(:,:), v(:,:), lambda(:,:), mu(:,:)
    real(real64) :: angle
    character(:), allocatable :: error

    mass = dense_to_csr(reshape([1d0,0d0,0d0,1d0],[2,2]))
    damping = dense_to_csr(reshape([0.2d0,0d0,0d0,0.2d0],[2,2]))
    singular_mass = dense_to_csr(reshape([0d0,0d0,0d0,1d0],[2,2]))
    call solver%set_absolute_tolerance(1d-9)
    call solver%set_relative_tolerance(1d-8)
    call integrate_bdf_ggl(problem,constraints,1,mass,solver, &
        [0d0,0.5d0,1d0],[1d0,0d0],[0d0,1d0],1d-12, &
        times,u,v,lambda,mu,error)
    call require(error == '', 'circle trajectory: '//error)
    call require(size(times) == 3 .and. all(times == [0d0,0.5d0,1d0]), &
        'requested output grid')
    call require(maxval(abs(u(:,3)-[cos(1d0),sin(1d0)])) < 2d-5 .and. &
        maxval(abs(v(:,3)-[-sin(1d0),cos(1d0)])) < 2d-5, &
        'circle follows exact motion')
    call require(maxval(abs(lambda-0.5d0)) < 2d-5 .and. &
        maxval(abs(mu)) < 2d-5, 'GGL multiplier signs and values')
    call require(maxval(abs(sum(u*u,dim=1)-1d0)) < 2d-5 .and. &
        maxval(abs(sum(u*v,dim=1))) < 2d-5, 'constraint drift is small')

    call integrate_bdf_ggl(problem,constraints,1,mass,solver, &
        [0d0,1d0],[1d0,0d0],[0d0,1d0],1d-12, &
        times,u,v,lambda,mu,error,damping=damping,alpha=2d0,beta=3d0)
    call require(error == '', 'damped circle trajectory: '//error)
    angle = (1d0-exp(-0.2d0))/0.2d0
    call require(size(times) > 2 .and. &
        maxval(abs(u(:,size(times))-[cos(angle),sin(angle)])) < 2d-5, &
        'damped accepted-step trajectory')
    call require(maxval(abs(v(:,size(times))-exp(-0.2d0)* &
        [-sin(angle),cos(angle)])) < 2d-5, 'damped circle velocity')
    call require(abs(lambda(1,size(times))-0.5d0*exp(-0.4d0)) < 2d-5, &
        'damped force multiplier')

    block
        type(two_fixed) :: fixed
        type(csr_matrix) :: mass3
        mass3 = dense_to_csr(reshape([1d0,0d0,0d0,0d0,1d0,0d0, &
            0d0,0d0,1d0],[3,3]))
        problem%force_rate = 1d0
        call integrate_bdf_ggl(problem,fixed,2,mass3,solver, &
            [0d0,0.5d0,1d0],[1d0,2d0,0d0],[0d0,0d0,1d0],1d-12, &
            times,u,v,lambda,mu,error)
        call require(error == '', 'two-constraint trajectory: '//error)
        call require(size(lambda,1) == 2 .and. size(mu,1) == 2 .and. &
            maxval(abs(u(:,3)-[1d0,2d0,7d0/6d0])) < 2d-5 .and. &
            abs(v(3,3)-1.5d0) < 2d-5 .and. &
            maxval(abs(lambda)) < 2d-5 .and. maxval(abs(mu)) < 2d-5, &
            'multiple constraints and multiplier output ordering')
        problem%force_rate = 0d0
    end block

    call integrate_bdf_ggl(problem,constraints,1,mass,solver, &
        [0d0,1d0],[1.1d0,0d0],[0d0,1d0],1d-12, &
        times,u,v,lambda,mu,error)
    call require(len(error) > 0 .and. .not. allocated(times) .and. &
        .not. allocated(u) .and. .not. allocated(lambda), &
        'reject inconsistent initial conditions')
    call integrate_bdf_ggl(problem,constraints,1,mass,solver, &
        [0d0,1d0],[1d0,0d0],[1d0,1d0],1d-12, &
        times,u,v,lambda,mu,error)
    call require(len(error) > 0 .and. .not. allocated(times), &
        'reject inconsistent initial velocity')
    call integrate_bdf_ggl(problem,constraints,1,singular_mass,solver, &
        [0d0,1d0],[1d0,0d0],[0d0,1d0],1d-12, &
        times,u,v,lambda,mu,error)
    call require(index(error,'10012') > 0 .and. .not. allocated(times), &
        'singular physical mass reports DIFFEQ status')
    constraints%singular = .true.
    call integrate_bdf_ggl(problem,constraints,1,mass,solver, &
        [0d0,1d0],[1d0,0d0],[0d0,1d0],1d-12, &
        times,u,v,lambda,mu,error)
    call require(index(error,'10012') > 0 .and. .not. allocated(times), &
        'singular constraint reports DIFFEQ status')
    constraints%singular = .false.
    constraints%fail = .true.
    call integrate_bdf_ggl(problem,constraints,1,mass,solver, &
        [0d0,1d0],[1d0,0d0],[0d0,1d0],1d-12, &
        times,u,v,lambda,mu,error)
    call require(index(error,'Constraint evaluation failed') > 0, &
        'constraint callback diagnostic propagates')
    constraints%fail = .false.
    constraints%nonfinite = .true.
    call integrate_bdf_ggl(problem,constraints,1,mass,solver, &
        [0d0,1d0],[1d0,0d0],[0d0,1d0],1d-12, &
        times,u,v,lambda,mu,error)
    call require(index(error,'Nonfinite GGL constraint') > 0, &
        'nonfinite constraint output is rejected')
    constraints%nonfinite = .false.
    constraints%fail_curvature = .true.
    call integrate_bdf_ggl(problem,constraints,1,mass,solver, &
        [0d0,1d0],[1d0,0d0],[0d0,1d0],1d-12, &
        times,u,v,lambda,mu,error)
    call require(index(error,'Curvature evaluation failed') > 0, &
        'curvature callback diagnostic propagates')
    constraints%fail_curvature = .false.
    problem%fail = .true.
    call integrate_bdf_ggl(problem,constraints,1,mass,solver, &
        [0d0,1d0],[1d0,0d0],[0d0,1d0],1d-12, &
        times,u,v,lambda,mu,error)
    call require(index(error,'Particle trial rejected') > 0, &
        'force callback diagnostic propagates')
    problem%fail = .false.
    problem%failure_time = 0.1d0
    call integrate_bdf_ggl(problem,constraints,1,mass,solver, &
        [0d0,1d0],[1d0,0d0],[0d0,1d0],1d-12, &
        times,u,v,lambda,mu,error)
    call require(index(error,'Particle trial rejected') > 0 .and. &
        .not. allocated(times), 'in-flight force failure propagates')
contains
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
