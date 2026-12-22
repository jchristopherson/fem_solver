! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module finite_test_temperature
    !! Callback used to exercise finite-strain temperature failures.
    use iso_fortran_env, only : real64, int64
    use fem_physics, only : elasticity_temperature_data
    implicit none
    type, extends(elasticity_temperature_data) :: failing_temperature
        !! Always report an error.
    contains
        procedure :: evaluate => evaluate_failure
    end type
contains
    subroutine evaluate_failure(this, position, time, cell_index, cell_id, &
        value, error)
        !! Produce a deterministic callback failure.
        class(failing_temperature), intent(in) :: this
            !! Callback context.
        real(real64), intent(in) :: position(3)
            !! Physical evaluation position.
        real(real64), intent(in) :: time
            !! Evaluation time.
        integer, intent(in) :: cell_index
            !! Mesh cell position.
        integer(int64), intent(in) :: cell_id
            !! External cell identifier.
        real(real64), intent(out) :: value
            !! Unused temperature on failure.
        character(:), allocatable, intent(out) :: error
            !! Failure diagnostic.
        value = 0d0
        error = 'Requested temperature failure'
    end subroutine
end module

module finite_test_traction
    !! Time-dependent traction used to check load reuse.
    use iso_fortran_env, only : real64
    use fem_kernel, only : boundary_value
    implicit none
    type, extends(boundary_value) :: ramped_traction
        !! Traction proportional to time.
        real(real64) :: rate = 1d0
            !! Traction per unit time.
    contains
        procedure :: evaluate => evaluate_ramp
    end type
contains
    function evaluate_ramp(this, position, time) result(value)
        !! Evaluate the traction at one time.
        class(ramped_traction), intent(in) :: this
            !! Traction data.
        real(real64), intent(in) :: position(3)
            !! Physical position.
        real(real64), intent(in) :: time
            !! Evaluation time.
        real(real64) :: value
            !! Traction component.
        value = this%rate*time*(1d0+0d0*position(1))
    end function
end module

module finite_dynamic_constraint
    !! A fixed displacement component for GGL elasticity comparisons.
    use iso_fortran_env, only : real64
    use fem_kernel, only : holonomic_constraints, nonlinear_ok
    implicit none
    type, extends(holonomic_constraints) :: fixed_component
        !! Prescribe zero displacement at the second DOF.
    contains
        procedure :: residual => fixed_residual
        procedure :: jacobian => fixed_jacobian
        procedure :: curvature => fixed_curvature
    end type
contains
    subroutine fixed_residual(this, u, value, status, error)
        !! Evaluate the prescribed-component constraint.
        class(fixed_component), intent(inout) :: this
            !! Fixed-component constraint model.
        real(real64), intent(in), dimension(:) :: u
            !! Trial displacement.
        real(real64), intent(out), dimension(:) :: value
            !! Prescribed-component residual.
        integer, intent(out) :: status
            !! Nonlinear callback status.
        character(:), allocatable, intent(out) :: error
            !! Empty on success.
        value(1) = u(2)
        status = nonlinear_ok
        error = ''
    end subroutine
    subroutine fixed_jacobian(this, u, jacobian, status, error)
        !! Return the component selector.
        class(fixed_component), intent(inout) :: this
            !! Fixed-component constraint model.
        real(real64), intent(in), dimension(:) :: u
            !! Trial displacement.
        real(real64), intent(out), dimension(:,:) :: jacobian
            !! Constraint gradient.
        integer, intent(out) :: status
            !! Nonlinear callback status.
        character(:), allocatable, intent(out) :: error
            !! Empty on success.
        jacobian = 0d0
        jacobian(1,2) = 1d0
        status = nonlinear_ok
        error = ''
    end subroutine
    subroutine fixed_curvature(this, u, direction, velocity, value, &
        status, error)
        !! Return zero curvature for a fixed component.
        class(fixed_component), intent(inout) :: this
            !! Fixed-component constraint model.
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

program fem_finite_strain_tests
    !! Verify objective response, consistent tangents and thermal expansion.
    use iso_fortran_env, only : real64, int64
    use linalg_sparse, only : csr_matrix, csr_to_dense
    use diffeq, only : bdf
    use fem_kernel, only : mesh, reference_element, create_element, &
        cell_quadrilateral, cell_hexahedron, cell_line, cell_quadrilateral8, &
        cell_hexahedron20, cell_triangle6, cell_tetrahedron10, &
        constraint_manager, csr_gmres_solver, &
        newton_solver, nonlinear_solver_info, nonlinear_retry, &
        nonlinear_error, constant_boundary_value, nonlinear_ok, &
        generalized_alpha_step, adaptive_generalized_alpha_step, &
        generalized_alpha_options, generalized_alpha_info, &
        integrate_generalized_alpha, integrate_bdf_dynamics, &
        integrate_bdf_ggl, use_structural_bdf_solver
    use fem_physics, only : isotropic_elastic_material, &
        anisotropic_elastic_material, plane_stress, plane_strain, &
        assemble_finite_strain_2d, assemble_finite_strain_3d, &
        assemble_elasticity_2d, assemble_elasticity_3d, finite_strain_problem, &
        assemble_elasticity_mass, constant_diffusion_data, &
        elasticity_dynamic_problem
    use fem_finite_strain_material, only : finite_plane_stress_response
    use finite_test_temperature, only : failing_temperature
    use finite_test_traction, only : ramped_traction
    use finite_dynamic_constraint, only : fixed_component
    implicit none

    call test_planar(plane_stress)
    call test_planar(plane_strain)
    call test_solid()
    call test_newton(2,plane_stress)
    call test_newton(2,plane_strain)
    call test_newton(3,plane_strain)
    call test_quadratic(cell_quadrilateral8)
    call test_quadratic(cell_hexahedron20)
    call test_quadratic(cell_triangle6)
    call test_quadratic(cell_tetrahedron10)
    call test_local_singular()
    call test_dynamics(2)
    call test_dynamics(3)
    call test_small_strain_reuse()
contains
! ------------------------------------------------------------------------------
    subroutine test_planar(formulation)
        !! Check 2D rigid motion and finite-difference tangents.
        integer, intent(in) :: formulation
            !! Plane stress or plane strain.
        type(mesh) :: model
        type(csr_matrix) :: matrix, other
        type(anisotropic_elastic_material) :: material(1)
        real(real64), allocatable :: points(:,:), x(:), trial(:), residual(:)
        real(real64), allocatable :: plus(:), minus(:), rhs(:), dense(:,:)
        real(real64) :: angle, step, gradient(2,2)
        integer :: i, nn
        logical :: retry
        character(:), allocatable :: error

        call make_mesh(cell_quadrilateral,model,points)
        call material_data(material(1))
        nn = size(points,2)
        allocate(x(2*nn))
        x = 0d0
        call assemble_finite_strain_2d(model,material,formulation,1d0,x, &
            [0d0,0d0],'u',0d0,matrix,residual,error)
        call require(error == '', 'zero-state planar assembly: '//error)
        call assemble_elasticity_2d(model,material,formulation,1d0, &
            [0d0,0d0],'u',0d0,other,rhs,error)
        call require(error == '' .and. maxval(abs(csr_to_dense(matrix)- &
            csr_to_dense(other))) < 1d-9, 'planar small-strain limit')
        angle = 0.6d0
        do i = 1, nn
            x(2*i-1) = (cos(angle)-1d0)*points(1,i)-sin(angle)*points(2,i)
            x(2*i) = sin(angle)*points(1,i)+(cos(angle)-1d0)*points(2,i)
        end do
        call assemble_finite_strain_2d(model,material,formulation,1d0,x, &
            [0d0,0d0],'u',0d0,matrix,residual,error)
        call require(error == '' .and. maxval(abs(residual)) < 1d-9, &
            'planar rigid rotation produces no force')
        gradient = reshape([0.12d0,0.03d0,0.08d0,-0.05d0],[2,2])
        do i = 1, nn
            x(2*i-1:2*i) = matmul(gradient,points(:,i))
        end do
        call assemble_finite_strain_2d(model,material,formulation,1d0,x, &
            [0d0,0d0],'u',0d0,matrix,residual,error, &
            temperature_nodes=[303d0,303d0,303d0,303d0])
        call require(error == '', 'planar thermal tangent: '//error)
        dense = csr_to_dense(matrix)
        call assemble_finite_strain_2d(model,material,formulation,1d0,x, &
            [0d0,0d0],'u',0d0,other,rhs,error, &
            temperature_nodes=[303d0,303d0,303d0,303d0],residual_only=.true.)
        call require(error == '' .and. .not. allocated(other%values) .and. &
            maxval(abs(rhs-residual)) < 1d-10, &
            'planar residual-only matches full assembly')
        step = 1d-6
        do i = 1, size(x)
            trial = x
            trial(i) = x(i)+step
            call assemble_finite_strain_2d(model,material,formulation,1d0, &
                trial,[0d0,0d0],'u',0d0,other,plus,error, &
                temperature_nodes=[303d0,303d0,303d0,303d0])
            call require(error == '', 'positive planar perturbation: '//error)
            trial(i) = x(i)-step
            call assemble_finite_strain_2d(model,material,formulation,1d0, &
                trial,[0d0,0d0],'u',0d0,other,minus,error, &
                temperature_nodes=[303d0,303d0,303d0,303d0])
            call require(error == '', 'negative planar perturbation: '//error)
            call require(maxval(abs((plus-minus)/(2d0*step)-dense(:,i))) &
                < 1d-6, 'consistent planar tangent')
        end do
        x(1::2) = -2d0*points(1,:)
        x(2::2) = 0d0
        call assemble_finite_strain_2d(model,material,formulation,1d0,x, &
            [0d0,0d0],'u',0d0,matrix,residual,error,retry=retry)
        call require(len(error) > 0 .and. retry .and. &
            .not. allocated(residual), 'reject inverted planar trial')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_dynamics(dimension)
        !! Check 2D/3D elastic dynamics in both kinematic formulations.
        integer, intent(in) :: dimension
            !! Spatial displacement dimension.
        type(elasticity_dynamic_problem) :: problem
        type(constraint_manager) :: constraints
        type(csr_gmres_solver) :: linear
        type(newton_solver) :: solver
        type(nonlinear_solver_info) :: info
        type(generalized_alpha_options) :: options
        type(generalized_alpha_info) :: integration_info
        type(bdf) :: bdf_solver, condensed_solver
        type(fixed_component) :: ggl_constraints
        type(csr_matrix) :: mass
        real(real64), allocatable :: points(:,:), u(:), v(:), a(:), force(:)
        real(real64), allocatable :: un(:), vn(:), an(:), dense(:,:)
        real(real64), allocatable :: times(:), us(:,:), vs(:,:), as(:,:)
        real(real64), allocatable :: expected(:,:), lambda(:,:), mu(:,:)
        real(real64) :: omega, accepted, suggested, estimate, linear_result
        integer, allocatable :: fixed(:)
        integer :: i, n, status, mode, attempts
        character(:), allocatable :: error

        if (dimension == 2) then
            call make_mesh(cell_quadrilateral,problem%data%model,points)
        else
            call make_mesh(cell_hexahedron,problem%data%model,points)
        end if
        problem%data%dimension = dimension
        problem%data%field_name = 'u'
        allocate(problem%data%isotropic(1))
        problem%data%isotropic(1)%young = 10d0
        problem%data%isotropic(1)%poisson = 0.25d0
        call assemble_elasticity_mass(problem%data%model, &
            constant_diffusion_data(1d0),dimension,0d0,mass,error)
        call require(error == '', 'dynamic mass: '//error)
        dense = csr_to_dense(mass)
        n = dimension*size(points,2)
        allocate(u(n),v(n),a(n),force(n),fixed(n-1))
        fixed = [(i,i=2,n)]
        call constraints%initialize_relations(n,fixed,spread(0d0,1,n-1), &
            spread(1,1,n),[integer ::],[real(real64) ::],error)
        call require(error == '', 'dynamic constraints: '//error)
        linear%relative_tolerance = 1d-12
        solver%absolute_tolerance = 1d-12
        call bdf_solver%set_absolute_tolerance(1d-10)
        call bdf_solver%set_relative_tolerance(1d-9)
        call condensed_solver%set_absolute_tolerance(1d-10)
        call condensed_solver%set_relative_tolerance(1d-9)
        call use_structural_bdf_solver(condensed_solver)
        do mode = 1, 2
            problem%finite_strain = mode == 2
            u = 0d0
            v = 0d0
            a = 0d0
            u(1) = 1d-4
            call problem%residual(0d0,u,force,status,error)
            call require(status == nonlinear_ok, 'dynamic force: '//error)
            omega = sqrt(force(1)/(u(1)*dense(1,1)))
            a(1) = -force(1)/dense(1,1)
            call generalized_alpha_step(problem,mass,constraints,linear, &
                solver,0d0,0.01d0,1d0,u,v,a,un,vn,an,info,error)
            call require(error == '', 'elastic dynamic step: '//error)
            if (mode == 1) then
                linear_result = un(1)
                call require(abs(un(1)-u(1)*cos(omega*0.01d0)) < 1d-9, &
                    'small-strain analytical vibration')
            else
                call require(abs(un(1)-linear_result) < 1d-8, &
                    'finite-strain vibration has linear small-state limit')
            end if
            call adaptive_generalized_alpha_step(problem,mass,constraints, &
                linear,solver,0d0,0.01d0,1d-5,0.01d0,1d0,1d-5,1d-8,1d-8, &
                20,u,v,a,un,vn,an,accepted,suggested,estimate,attempts, &
                info,error)
            call require(error == '' .and. accepted > 0d0 .and. &
                estimate <= 1d0, 'adaptive elastic step: '//error)
            options%adaptive = .true.
            options%step = 0.01d0
            call integrate_generalized_alpha(problem,mass,constraints,linear, &
                solver,options,[0d0,0.01d0,0.02d0],u,v,a,times,us,vs,as, &
                integration_info,error)
            call require(error == '' .and. size(times) == 3, &
                'elastic dynamic trajectory: '//error)
            call require(abs(us(1,3)-u(1)*cos(omega*0.02d0)) < 1d-8, &
                'elastic dynamic trajectory small-state limit')
            call integrate_bdf_dynamics(problem,mass,constraints,bdf_solver, &
                [0d0,0.01d0,0.02d0],u,v,times,us,vs,error)
            call require(error == '', 'BDF elastic trajectory: '//error)
            call require(abs(us(1,3)-u(1)*cos(omega*0.02d0)) < 1d-8, &
                'BDF elastic trajectory small-state limit')
        end do
        ! Exercise a genuinely finite deformation rather than only its
        ! infinitesimal-strain limit.
        u = 0d0
        v = 0d0
        a = 0d0
        u(1) = 0.15d0
        problem%finite_strain = .false.
        call problem%residual(0d0,u,force,status,error)
        call require(status == nonlinear_ok, 'linear force: '//error)
        linear_result = force(1)
        problem%finite_strain = .true.
        call problem%residual(0d0,u,force,status,error)
        call require(status == nonlinear_ok .and. &
            abs(force(1)-linear_result) > 1d-3, &
            'finite deformation has nonlinear restoring force: '//error)
        a(1) = -force(1)/dense(1,1)
        call adaptive_generalized_alpha_step(problem,mass,constraints, &
            linear,solver,0d0,0.01d0,1d-5,0.01d0,1d0,1d-5,1d-8,1d-8, &
            20,u,v,a,un,vn,an,accepted,suggested,estimate,attempts, &
            info,error)
        call require(error == '' .and. accepted > 0d0 .and. &
            estimate <= 1d0, 'finite-deformation dynamic step: '//error)
        call integrate_bdf_dynamics(problem,mass,constraints,bdf_solver, &
            [0d0,0.01d0,0.02d0],u,v,times,us,vs,error)
        call require(error == '', 'BDF finite-deformation dynamics: '//error)
        call require(us(1,3) < u(1), &
            'BDF finite-deformation body responds to restoring force')
        call constraints%initialize_relations(n,[2],[0d0],[1,1], &
            [integer ::],[real(real64) ::],error)
        call require(error == '', 'BDF comparison constraint')
        u = 0d0
        v = 0d0
        u(1) = 0.02d0
        do mode = 1, 2
            problem%finite_strain = mode == 2
            call integrate_bdf_dynamics(problem,mass,constraints,bdf_solver, &
                [0d0,0.001d0,0.002d0],u,v,times,us,vs,error)
            call require(error == '', 'reduced BDF comparison: '//error)
            expected = us
            call integrate_bdf_dynamics(problem,mass,constraints, &
                condensed_solver,[0d0,0.001d0,0.002d0],u,v,times,us,vs,error)
            call require(error == '', 'condensed BDF trajectory: '//error)
            call require(maxval(abs(us-expected)) < 1d-9, &
                'condensed BDF solver agrees with the default solver')
            call integrate_bdf_ggl(problem,ggl_constraints,1,mass,bdf_solver, &
                [0d0,0.001d0,0.002d0],u,v,1d-12, &
                times,us,vs,lambda,mu,error)
            call require(error == '', 'GGL elastic trajectory: '//error)
            call require(maxval(abs(us-expected)) < 1d-6, &
                'GGL elasticity agrees with reduced BDF')
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_small_strain_reuse()
        !! Change each problem input after an evaluation and check that no
        !! stale stiffness or load is reused.
        type(elasticity_dynamic_problem) :: problem
        type(csr_matrix) :: tangent
        real(real64), allocatable :: points(:,:), u(:), force(:)
        integer :: status
        character(:), allocatable :: error

        call make_mesh(cell_quadrilateral,problem%data%model,points)
        ! Add the edge between the first two nodes to carry a traction.
        problem%data%model%cell_ids = [10_int64,20_int64]
        problem%data%model%cell_types = [cell_quadrilateral,cell_line]
        problem%data%model%offsets = [1,5,7]
        problem%data%model%connectivity = [1,2,3,4,1,2]
        problem%data%dimension = 2
        problem%data%field_name = 'u'
        allocate(problem%data%isotropic(1))
        problem%data%isotropic(1)%young = 10d0
        problem%data%isotropic(1)%poisson = 0.25d0
        problem%data%isotropic(1)%expansion = 0.01d0
        call check_reuse(problem,0d0,'initial')
        call check_reuse(problem,1d0,'later time')

        problem%data%isotropic(1)%young = 20d0
        call check_reuse(problem,1d0,'material')
        problem%data%thickness = 2d0
        call check_reuse(problem,1d0,'thickness')
        problem%data%formulation = plane_stress
        call check_reuse(problem,1d0,'formulation')
        problem%data%model%coordinates(1,2) = 1.5d0
        call check_reuse(problem,1d0,'coordinates')
        problem%data%volume_degree = 6
        call check_reuse(problem,1d0,'volume degree')
        deallocate(problem%data%volume_degree)
        call check_reuse(problem,1d0,'default volume degree')

        problem%data%body_force(2) = -3d0
        call check_reuse(problem,1d0,'body force')
        problem%data%temperature_nodes = [1d0,2d0,3d0,4d0]
        call check_reuse(problem,1d0,'temperature')
        problem%data%temperature_nodes(3) = 7d0
        call check_reuse(problem,1d0,'changed temperature')
        allocate(problem%data%traction(1))
        problem%data%traction(1)%field_name = 'u'
        problem%data%traction(1)%component = 2
        problem%data%traction(1)%target_ids = [20_int64]
        problem%data%traction(1)%flux = constant_boundary_value(4d0)
        call check_reuse(problem,1d0,'traction')
        problem%data%traction(1)%flux = constant_boundary_value(5d0)
        call check_reuse(problem,1d0,'traction value')
        problem%data%traction(1)%component = 1
        call check_reuse(problem,1d0,'traction component')
        problem%data%traction(1)%flux = ramped_traction(3d0)
        call check_reuse(problem,1d0,'time-dependent traction')
        call check_reuse(problem,2d0,'time-dependent traction later')
        problem%data%traction(1)%flux = ramped_traction(6d0)
        call check_reuse(problem,2d0,'changed traction callback')
        problem%data%traction(1)%flux = constant_boundary_value(5d0)
        call check_reuse(problem,2d0,'constant traction again')

        ! A failed update must neither be accepted nor break later calls.
        allocate(u(8),force(8))
        u = 0.1d0
        problem%data%isotropic(1)%young = -1d0
        call problem%residual(0d0,u,force,status,error)
        call require(status == nonlinear_error .and. len(error) > 0, &
            'reject invalid material after reuse')
        call problem%tangent(0d0,u,tangent,error)
        call require(len(error) > 0, 'reject invalid tangent after reuse')
        problem%data%isotropic(1)%young = 20d0
        problem%data%temperature_nodes = [1d0,2d0]
        call problem%residual(0d0,u,force,status,error)
        call require(status == nonlinear_error .and. len(error) > 0, &
            'reject invalid temperature after reuse')
        deallocate(problem%data%temperature_nodes)
        call check_reuse(problem,0d0,'recovery')

        deallocate(problem%data%isotropic)
        allocate(problem%data%anisotropic(1))
        call material_data(problem%data%anisotropic(1))
        call check_reuse(problem,0d0,'anisotropic')
        problem%data%anisotropic(1)%stiffness(1,1) = 12d0
        call check_reuse(problem,0d0,'anisotropic material')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine check_reuse(problem, time, label)
        !! Compare a used problem with a new one that has the same data.
        type(elasticity_dynamic_problem), intent(inout) :: problem
            !! Problem that may hold results of earlier evaluations.
        real(real64), intent(in) :: time
            !! Evaluation time.
        character(*), intent(in) :: label
            !! Description of the most recent change.
        type(elasticity_dynamic_problem) :: fresh
        type(csr_matrix) :: tangent, expected_tangent
        real(real64), allocatable :: u(:), force(:), expected(:)
        integer :: status, i, repeat
        character(:), allocatable :: error

        fresh%data = problem%data
        u = [(0.01d0*real(i*i,real64), &
            i=1,2*size(problem%data%model%node_ids))]
        allocate(force(size(u)),expected(size(u)))
        call fresh%residual(time,u,expected,status,error)
        call require(status == nonlinear_ok, label//' reference: '//error)
        call fresh%tangent(time,u,expected_tangent,error)
        call require(error == '', label//' reference tangent: '//error)
        do repeat = 1, 2
            call problem%residual(time,u,force,status,error)
            call require(status == nonlinear_ok, label//' force: '//error)
            call require(maxval(abs(force-expected)) < 1d-12, &
                label//' reuses a stale force')
            call problem%tangent(time,u,tangent,error)
            call require(error == '', label//' tangent: '//error)
            call require(maxval(abs(csr_to_dense(tangent)- &
                csr_to_dense(expected_tangent))) < 1d-12, &
                label//' reuses a stale tangent')
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_local_singular()
        !! Detect a singular plane-stress condensation without hiding errors.
        real(real64) :: deformation(3,3), thermal(3,3), stiffness(6,6)
        real(real64) :: stress(3,3), tangent(3,3,3,3), energy
        integer :: i
        logical :: retry
        character(:), allocatable :: error
        deformation = 0d0
        thermal = 0d0
        stiffness = 0d0
        do i = 1, 3
            deformation(i,i) = 1d0
            thermal(i,i) = 1d0
        end do
        do i = 1, 6
            stiffness(i,i) = 1d0
        end do
        deformation(3,3) = sqrt(1d0/3d0)
        call finite_plane_stress_response(deformation,thermal,stiffness, &
            stress,tangent,energy,error,retry=retry)
        call require(index(error,'singular') > 0 .and. retry, &
            'singular plane-stress trial is retryable')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_newton(dimension, formulation)
        !! Solve a homogeneous finite extension with free lateral contraction.
        integer, intent(in) :: dimension
            !! Spatial dimension.
        integer, intent(in) :: formulation
            !! Planar elasticity reduction.
        type(finite_strain_problem) :: problem
        type(constraint_manager) :: constraints
        type(csr_gmres_solver) :: linear
        type(newton_solver) :: solver
        type(nonlinear_solver_info) :: info
        type(csr_matrix) :: matrix
        real(real64), allocatable :: points(:,:), x(:), values(:), residual(:)
        real(real64), allocatable :: full(:)
        integer, allocatable :: dofs(:)
        real(real64) :: lateral, traction
        integer :: i, j, m, n, status
        logical :: retry
        character(:), allocatable :: error

        if (dimension == 2) then
            call make_mesh(cell_quadrilateral,problem%model,points)
            problem%model%cell_types = [cell_quadrilateral,cell_line]
            problem%model%offsets = [1,5,7]
            problem%model%connectivity = [1,2,3,4,2,3]
        else
            call make_mesh(cell_hexahedron,problem%model,points)
            problem%model%cell_types = [cell_hexahedron,cell_quadrilateral]
            problem%model%offsets = [1,9,13]
            problem%model%connectivity = [1,2,3,4,5,6,7,8,2,3,7,6]
        end if
        problem%model%cell_ids = [10_int64,20_int64]
        problem%dimension = dimension
        problem%formulation = formulation
        problem%field_name = 'u'
        allocate(problem%isotropic(1))
        problem%isotropic(1)%young = 100d0
        problem%isotropic(1)%poisson = 0.25d0
        traction = 1.5d0*100d0*(1.5d0**2-1d0)/2d0
        if (dimension == 2 .and. formulation == plane_strain) &
            traction = traction/(1d0-0.25d0**2)
        allocate(problem%traction(1))
        problem%traction(1)%field_name = 'u'
        problem%traction(1)%component = 1
        problem%traction(1)%target_ids = [20_int64]
        problem%traction(1)%flux = constant_boundary_value(traction)
        n = dimension*size(points,2)
        allocate(x(n),dofs(n),values(n))
        x = 0d0
        allocate(residual(n))
        call problem%residual(x,residual,status,error)
        call require(status == nonlinear_ok, 'loaded adapter residual: '//error)
        if (dimension == 2) then
            call assemble_finite_strain_2d(problem%model,problem%isotropic, &
                formulation,1d0,x,[0d0,0d0],'u',0d0,matrix,full,error, &
                traction=problem%traction)
        else
            call assemble_finite_strain_3d(problem%model,problem%isotropic, &
                x,[0d0,0d0,0d0],'u',0d0,matrix,full,error, &
                traction=problem%traction)
        end if
        call require(error == '' .and. maxval(abs(residual-full)) < 1d-10, &
            'loaded adapter residual matches full assembly')
        m = 0
        do i = 1, size(points,2)
            do j = 1, dimension
                if (points(j,i) == 0d0) then
                    m = m+1
                    dofs(m) = dimension*(i-1)+j
                    values(m) = 0d0
                end if
            end do
        end do
        call constraints%initialize_relations(n,dofs(:m),values(:m), &
            spread(1,1,m+1),[integer ::],[real(real64) ::],error)
        call require(error == '', 'finite Newton constraints: '//error)
        linear%relative_tolerance = 1d-12
        solver%relative_tolerance = 1d-11
        call solver%solve(problem,linear,constraints,x,info,error,residual)
        call require(error == '' .and. info%converged, &
            'finite Newton solve: '//error)
        call require(info%rejected_trials > 0, 'finite Newton line search')
        lateral = sqrt(1d0-0.25d0*(1.5d0**2-1d0))-1d0
        if (dimension == 2 .and. formulation == plane_strain) &
            lateral = sqrt(1d0-(1.5d0**2-1d0)/3d0)-1d0
        do i = 1, size(points,2)
            call require(abs(x(dimension*(i-1)+1)-0.5d0*points(1,i)) &
                < 1d-9, 'finite Newton axial displacement')
            do j = 2, dimension
                call require(abs(x(dimension*(i-1)+j)-lateral*points(j,i)) &
                    < 1d-9, 'finite Newton lateral contraction')
            end do
        end do
        call require(abs(sum(residual(1::dimension))+traction) < 1d-9, &
            'finite Newton reaction balance')
        x(1::dimension) = -2d0*points(1,:)
        call problem%residual(x,residual,status,error)
        call require(status == nonlinear_retry .and. len(error) > 0, &
            'Newton adapter rejects inverted trial')
        problem%isotropic(1)%young = -1d0
        call problem%residual(x,residual,status,error)
        call require(status == nonlinear_error .and. len(error) > 0, &
            'Newton adapter reports invalid material as fatal')
        problem%isotropic(1)%young = 100d0
        x = 0d0
        allocate(failing_temperature :: problem%temperature_function)
        call problem%residual(x,residual,status,error)
        call require(status == nonlinear_error .and. &
            index(error,'Requested temperature failure') > 0, &
            'Newton adapter propagates temperature callback failure')
        problem%temperature_nodes = spread(300d0,1,size(points,2))
        if (dimension == 2) then
            call assemble_finite_strain_2d(problem%model,problem%isotropic, &
                formulation,1d0,x,[0d0,0d0],'u',0d0,matrix,full,error, &
                temperature_nodes=problem%temperature_nodes, &
                temperature_function=problem%temperature_function,retry=retry)
        else
            call assemble_finite_strain_3d(problem%model,problem%isotropic, &
                x,[0d0,0d0,0d0],'u',0d0,matrix,full,error, &
                temperature_nodes=problem%temperature_nodes, &
                temperature_function=problem%temperature_function,retry=retry)
        end if
        call require(len(error) > 0 .and. .not. retry .and. &
            .not. allocated(full) .and. .not. allocated(matrix%values), &
            'conflicting temperatures fail without partial outputs')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_quadratic(kind)
        !! Verify affine thermal shear and residual-only assembly at order two.
        integer, intent(in) :: kind
            !! Quadratic planar or solid cell.
        type(mesh) :: model
        type(csr_matrix) :: matrix, other
        type(anisotropic_elastic_material) :: material(1)
        real(real64), allocatable :: points(:,:), x(:), residual(:), trial(:)
        real(real64) :: f(2,2), stretch
        integer :: i, dim
        character(:), allocatable :: error

        call make_mesh(kind,model,points)
        call material_data(material(1))
        material(1)%expansion = [0d0,0d0,0d0,0.02d0,0d0,0d0]
        dim = size(points,1)
        allocate(x(dim*size(points,2)))
        f = reshape([cosh(0.1d0)-1d0,sinh(0.1d0), &
            sinh(0.1d0),cosh(0.1d0)-1d0],[2,2])
        x = 0d0
        do i = 1, size(points,2)
            x(dim*(i-1)+1:dim*(i-1)+2) = matmul(f,points(:2,i))
        end do
        if (dim == 2) then
            call assemble_finite_strain_2d(model,material,plane_stress, &
                1d0,x,[0d0,0d0],'u',0d0,matrix,residual,error, &
                temperature_nodes=spread(310d0,1,size(points,2)))
        else
            call assemble_finite_strain_3d(model,material,x,[0d0,0d0,0d0], &
                'u',0d0,matrix,residual,error, &
                temperature_nodes=spread(310d0,1,size(points,2)))
        end if
        call require(error == '' .and. maxval(abs(residual)) < 1d-9, &
            'quadratic analytical thermal shear: '//error)
        if (dim == 2) then
            ! Rotate exp(alpha*delta) so its third row has no in-plane terms.
            material(1)%expansion = [0d0,0d0,0d0,0d0,0d0,0.02d0]
            stretch = sqrt(cosh(0.1d0)**2+sinh(0.1d0)**2)
            x = 0d0
            x(1::2) = (stretch-1d0)*points(1,:)
            call assemble_finite_strain_2d(model,material,plane_stress, &
                1d0,x,[0d0,0d0],'u',0d0,matrix,residual,error, &
                temperature_nodes=spread(310d0,1,size(points,2)))
            call require(error == '' .and. maxval(abs(residual)) < 1d-9, &
                'plane-stress out-of-plane thermal shear: '//error)
        end if
        if (dim == 2) then
            call assemble_finite_strain_2d(model,material,plane_stress, &
                1d0,x,[2d0,-3d0],'u',0d0,matrix,residual,error)
            call require(error == '', 'quadratic planar load: '//error)
            call assemble_finite_strain_2d(model,material,plane_stress, &
                1d0,x,[2d0,-3d0],'u',0d0,other,trial,error, &
                residual_only=.true.)
        else
            call assemble_finite_strain_3d(model,material,x,[2d0,-3d0,1d0], &
                'u',0d0,matrix,residual,error)
            call require(error == '', 'quadratic solid load: '//error)
            call assemble_finite_strain_3d(model,material,x,[2d0,-3d0,1d0], &
                'u',0d0,other,trial,error,residual_only=.true.)
        end if
        call require(error == '' .and. maxval(abs(residual-trial)) < 1d-9, &
            'quadratic loaded residual-only agreement')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_solid()
        !! Check 3D objectivity, thermal expansion and consistent tangent.
        type(mesh) :: model
        type(csr_matrix) :: matrix, other
        type(anisotropic_elastic_material) :: material(1)
        type(isotropic_elastic_material) :: isotropic(1)
        real(real64), allocatable :: points(:,:), x(:), trial(:), residual(:)
        real(real64), allocatable :: plus(:), minus(:), rhs(:), dense(:,:)
        real(real64) :: angle, step, gradient(3,3), expansion
        integer :: i, nn
        logical :: retry
        character(:), allocatable :: error

        call make_mesh(cell_hexahedron,model,points)
        call material_data(material(1))
        nn = size(points,2)
        allocate(x(3*nn))
        x = 0d0
        call assemble_finite_strain_3d(model,material,x,[0d0,0d0,0d0], &
            'u',0d0,matrix,residual,error)
        call require(error == '', 'zero-state solid assembly: '//error)
        call assemble_elasticity_3d(model,material,[0d0,0d0,0d0], &
            'u',0d0,other,rhs,error)
        call require(error == '' .and. maxval(abs(csr_to_dense(matrix)- &
            csr_to_dense(other))) < 1d-9, 'solid small-strain limit')
        angle = 0.6d0
        do i = 1, nn
            x(3*i-2) = (cos(angle)-1d0)*points(1,i)-sin(angle)*points(2,i)
            x(3*i-1) = sin(angle)*points(1,i)+(cos(angle)-1d0)*points(2,i)
            x(3*i) = 0d0
        end do
        call assemble_finite_strain_3d(model,material,x,[0d0,0d0,0d0], &
            'u',0d0,matrix,residual,error)
        call require(error == '' .and. maxval(abs(residual)) < 1d-9, &
            'solid rigid rotation produces no force')
        gradient = reshape([0.12d0,0.03d0,0.04d0, &
            0.08d0,-0.05d0,0.02d0, 0.01d0,0.03d0,0.07d0],[3,3])
        do i = 1, nn
            x(3*i-2:3*i) = matmul(gradient,points(:,i))
        end do
        call assemble_finite_strain_3d(model,material,x,[0d0,0d0,0d0], &
            'u',0d0,matrix,residual,error, &
            temperature_nodes=spread(303d0,1,nn))
        call require(error == '', 'solid thermal tangent: '//error)
        dense = csr_to_dense(matrix)
        call assemble_finite_strain_3d(model,material,x,[0d0,0d0,0d0], &
            'u',0d0,other,rhs,error,temperature_nodes=spread(303d0,1,nn), &
            residual_only=.true.)
        call require(error == '' .and. .not. allocated(other%values) .and. &
            maxval(abs(rhs-residual)) < 1d-10, &
            'solid residual-only matches full assembly')
        step = 1d-6
        do i = 1, size(x)
            trial = x
            trial(i) = x(i)+step
            call assemble_finite_strain_3d(model,material,trial, &
                [0d0,0d0,0d0],'u',0d0,other,plus,error, &
                temperature_nodes=spread(303d0,1,nn))
            call require(error == '', 'positive solid perturbation: '//error)
            trial(i) = x(i)-step
            call assemble_finite_strain_3d(model,material,trial, &
                [0d0,0d0,0d0],'u',0d0,other,minus,error, &
                temperature_nodes=spread(303d0,1,nn))
            call require(error == '', 'negative solid perturbation: '//error)
            call require(maxval(abs((plus-minus)/(2d0*step)-dense(:,i))) &
                < 1d-6, 'consistent solid tangent')
        end do
        isotropic(1)%young = 10d0
        isotropic(1)%poisson = 0.25d0
        isotropic(1)%expansion = 0.01d0
        isotropic(1)%reference_temperature = 300d0
        expansion = exp(0.1d0)-1d0
        do i = 1, nn
            x(3*i-2:3*i) = expansion*points(:,i)
        end do
        call assemble_finite_strain_3d(model,isotropic,x,[0d0,0d0,0d0], &
            'u',0d0,matrix,residual,error, &
            temperature_nodes=spread(310d0,1,nn))
        call require(error == '' .and. maxval(abs(residual)) < 1d-9, &
            'exponential solid free thermal expansion')
        x(1::3) = -2d0*points(1,:)
        x(2::3) = 0d0
        x(3::3) = 0d0
        call assemble_finite_strain_3d(model,isotropic,x,[0d0,0d0,0d0], &
            'u',0d0,matrix,residual,error,retry=retry)
        call require(len(error) > 0 .and. retry .and. &
            .not. allocated(residual), 'reject inverted solid trial')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine make_mesh(kind, model, points)
        !! Create one positively oriented planar or solid element.
        integer, intent(in) :: kind
            !! Supported reference cell type.
        type(mesh), intent(out) :: model
            !! One-cell model.
        real(real64), allocatable, intent(out), dimension(:,:) :: points
            !! Physical coordinates in connectivity order.
        class(reference_element), allocatable :: element
        character(:), allocatable :: error
        integer :: i, nn
        call create_element(kind,element,error)
        call require(error == '', 'create test element')
        call element%reference_nodes(points)
        points = (points+1d0)/2d0
        nn = size(points,2)
        allocate(model%coordinates(3,nn))
        model%coordinates = 0d0
        model%coordinates(:size(points,1),:) = points
        model%node_ids = [(int(i,int64),i=1,nn)]
        model%cell_ids = [10_int64]
        model%cell_types = [kind]
        model%offsets = [1,nn+1]
        model%connectivity = [(i,i=1,nn)]
    end subroutine
! ------------------------------------------------------------------------------
    subroutine material_data(material)
        !! Construct an anisotropic thermoelastic test material.
        type(anisotropic_elastic_material), intent(out) :: material
            !! Positive-definite stiffness and reference expansion.
        integer :: i
        do i = 1, 6
            material%stiffness(i,i) = real(8+2*i,real64)
        end do
        material%stiffness(1,3) = 2d0
        material%stiffness(3,1) = 2d0
        material%stiffness(1,5) = 0.5d0
        material%stiffness(5,1) = 0.5d0
        material%expansion = [0.01d0,-0.005d0,0.02d0, &
            0.004d0,0.003d0,0.006d0]
        material%reference_temperature = 300d0
    end subroutine
! ------------------------------------------------------------------------------
    subroutine require(condition, message)
        !! Stop the test with a diagnostic on failure.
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
