! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module shell_test_loads
    !! Time-dependent load callback for shell dynamics.
    use iso_fortran_env, only : real64
    use fem_physics, only : structural_dynamic_load
    implicit none
    type, extends(structural_dynamic_load) :: shell_ramp_load
        !! A linearly increasing nodal force.
    contains
        procedure :: evaluate => evaluate_shell_ramp
    end type
contains
    subroutine evaluate_shell_ramp(this, time, load, error)
        !! Evaluate the applied nodal force.
        class(shell_ramp_load), intent(in) :: this
            !! Load object.
        real(real64), intent(in) :: time
            !! Current evaluation time.
        real(real64), allocatable, intent(out) :: load(:)
            !! Full nodal load vector.
        character(:), allocatable, intent(out) :: error
            !! Empty on success.
        allocate(load(48),source=0d0)
        load(7) = 2d0*time
        error = ''
    end subroutine
end module

program fem_shell_tests
    !! Verify curved shell rigid modes, patch energies and thermal loads.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use linalg_sparse, only : csr_matrix, csr_to_dense
    use diffeq, only : bdf
    use fem_kernel, only : mesh, reference_element, create_element, &
        cell_quadrilateral8, constraint_manager, csr_gmres_solver, newton_solver, &
        generalized_alpha_options, generalized_alpha_info, nonlinear_ok, &
        integrate_generalized_alpha, integrate_bdf_dynamics
    use fem_physics, only : assemble_shell_3d, assemble_shell_mass_3d, &
        isotropic_elastic_material, structural_dynamic_problem, &
        structural_field_report, recover_shell_fields
    use shell_test_loads, only : shell_ramp_load
    implicit none
    type(mesh) :: model
    type(isotropic_elastic_material) :: material
    type(csr_matrix) :: matrix
    type(structural_field_report) :: recovered
    class(reference_element), allocatable :: element
    real(real64), allocatable :: nodes(:,:), rhs(:), dense(:,:)
    real(real64) :: directors(3,8), state(48), expected, h, angle, radius
    character(:), allocatable :: error
    integer :: i

    interface
        subroutine dposv(uplo, n, nrhs, a, lda, b, ldb, info)
            !! Solve a positive definite system for an analytical benchmark.
            import :: real64
            character, intent(in) :: uplo
                !! Triangle of A supplied to LAPACK.
            integer, intent(in) :: n
                !! Matrix order.
            integer, intent(in) :: nrhs
                !! Number of right-hand sides.
            integer, intent(in) :: lda
                !! Leading dimension of A.
            integer, intent(in) :: ldb
                !! Leading dimension of B.
            real(real64), intent(inout) :: a(lda,*)
                !! Coefficient matrix, overwritten by its factor.
            real(real64), intent(inout) :: b(ldb,*)
                !! Right-hand sides, overwritten by solutions.
            integer, intent(out) :: info
                !! LAPACK status.
        end subroutine
    end interface

    call create_element(cell_quadrilateral8,element,error)
    call require(error == '', 'create shell reference element')
    call element%reference_nodes(nodes)
    allocate(model%coordinates(3,8))
    do i = 1, 8
        model%coordinates(:,i) = [nodes(1,i),nodes(2,i),0d0]
        directors(:,i) = [0d0,0d0,1d0]
    end do
    model%node_ids = [(int(i,int64),i=1,8)]
    model%cell_ids = [1_int64]
    model%cell_types = [cell_quadrilateral8]
    model%offsets = [1,9]
    model%connectivity = [(i,i=1,8)]
    material%young = 100d0
    material%poisson = 0.25d0
    material%expansion = 0.001d0
    material%reference_temperature = 20d0
    h = 0.2d0
    call assemble_shell_3d(model,directors,[h],[material],matrix,rhs,error)
    call require(error == '', 'assemble flat shell: '//error)
    dense = csr_to_dense(matrix)
    call require(maxval(abs(dense-transpose(dense))) < 1d-11, &
        'shell stiffness is symmetric')
    call test_rigid(model,dense)
    call test_modes(dense)

    state = 0d0
    do i = 1, 8
        state(6*(i-1)+1) = model%coordinates(1,i)
    end do
    expected = 4d0*h*material%young/(1d0-material%poisson**2)
    call require(abs(dot_product(state,matmul(dense,state))-expected) < 1d-9, &
        'constant membrane strain energy')
    state = 0d0
    do i = 1, 8
        state(6*(i-1)+3) = 0.5d0*model%coordinates(1,i)**2
        state(6*(i-1)+5) = -model%coordinates(1,i)
    end do
    expected = 4d0*h**3*material%young/(12d0*(1d0-material%poisson**2))
    call require(abs(dot_product(state,matmul(dense,state))-expected) < 1d-9, &
        'constant bending strain energy')
    call recover_shell_fields( &
        model, &
        directors, &
        [h], &
        [material], &
        state, &
        1, &
        recovered, &
        error &
    )
    call require(error == '', 'recover top shell fields: '//error)
    call require(maxval(abs(recovered%strain(1,:)+h/2d0)) < 1d-10, &
        'top shell bending strain')
    call require(maxval(abs(recovered%stress(1,:)+ &
        h*material%young/(2d0*(1d0-material%poisson**2)))) < 1d-9, &
        'top shell bending stress')
    call require(maxval(abs(recovered%stress(3,:))) < 1d-10, &
        'shell director-normal stress vanishes')
    call recover_shell_fields( &
        model, &
        directors, &
        [h], &
        [material], &
        state, &
        -1, &
        recovered, &
        error &
    )
    call require(error == '', 'recover bottom shell fields: '//error)
    call require(maxval(abs(recovered%strain(1,:)-h/2d0)) < 1d-10, &
        'bottom shell bending strain has opposite sign')
    state = 0d0
    do i = 1, 8
        state(6*i-5:6*i-4) = 0.01d0*model%coordinates(:2,i)
    end do
    call recover_shell_fields( &
        model, &
        directors, &
        [h], &
        [material], &
        state, &
        0, &
        recovered, &
        error, &
        temperature_nodes=spread(30d0,1,8) &
    )
    call require(error == '', 'recover shell thermal expansion: '//error)
    call require(maxval(abs(recovered%stress)) < 1d-9, &
        'free thermal expansion has zero shell stress')
    call require(maxval(abs(recovered%strain(3,:)-0.01d0)) < 1d-10, &
        'shell thermal normal strain is included')
    call test_thermal(model,directors,h,material)
    call test_distorted_shear(model,directors,h,material,nodes)
    call test_invalid(model,directors,h,material)
    call test_dynamics(model,directors,h,material)
    call test_curved_convergence(h,material)
    call test_curved_bending(nodes)

    radius = 3d0
    do i = 1, 8
        angle = 0.3d0*nodes(1,i)
        model%coordinates(:,i) = &
            [radius*sin(angle),nodes(2,i),radius*(1d0-cos(angle))]
        directors(:,i) = [-sin(angle),0d0,cos(angle)]
    end do
    call assemble_shell_3d(model,directors,[h],[material],matrix,rhs,error)
    call require(error == '', 'assemble curved shell: '//error)
    dense = csr_to_dense(matrix)
    call test_rigid(model,dense)
    call test_modes(dense)
contains
! ------------------------------------------------------------------------------
    subroutine test_distorted_shear(original, dirs, thickness, props, reference_nodes)
        !! Check a distorted flat element against constant boundary shear tractions.
        type(mesh), intent(in) :: original
            !! Single-element shell mesh.
        real(real64), intent(in) :: dirs(3,8)
            !! Flat shell nodal directors.
        real(real64), intent(in) :: thickness
            !! Shell thickness.
        type(isotropic_elastic_material), intent(in) :: props
            !! Isotropic elastic constants.
        real(real64), intent(in) :: reference_nodes(:,:)
            !! Q8 reference nodal coordinates.
        type(mesh) :: shell
        type(csr_matrix) :: stiffness
        real(real64), allocatable :: rhs(:), dense(:,:)
        real(real64) :: displacement(48), force(48), edge_force(2), delta(2), shear
        integer :: i, edge, first, last, mid
        character(:), allocatable :: message

        shell = original
        do i = 1, 8
            shell%coordinates(1,i) = reference_nodes(1,i)* &
                (1d0+0.2d0*reference_nodes(2,i))
            shell%coordinates(2,i) = reference_nodes(2,i)+0.1d0*reference_nodes(1,i)
        end do
        call assemble_shell_3d(shell,dirs,[thickness],[props],stiffness,rhs,message)
        call require(message == '', 'distorted shell assembly: '//message)
        dense = csr_to_dense(stiffness)
        displacement = 0d0
        do i = 1, 8
            displacement(6*(i-1)+1) = 0.5d0*shell%coordinates(2,i)
            displacement(6*(i-1)+2) = 0.5d0*shell%coordinates(1,i)
        end do
        shear = props%young/(2d0*(1d0+props%poisson))
        force = 0d0
        do edge = 1, 4
            first = edge
            last = mod(edge,4)+1
            mid = edge+4
            delta = shell%coordinates(1:2,last)-shell%coordinates(1:2,first)
            edge_force = thickness*shear*[-delta(1),delta(2)]
            force(6*(first-1)+1:6*(first-1)+2) = &
                force(6*(first-1)+1:6*(first-1)+2)+edge_force/6d0
            force(6*(last-1)+1:6*(last-1)+2) = &
                force(6*(last-1)+1:6*(last-1)+2)+edge_force/6d0
            force(6*(mid-1)+1:6*(mid-1)+2) = &
                force(6*(mid-1)+1:6*(mid-1)+2)+2d0*edge_force/3d0
        end do
        call require(maxval(abs(matmul(dense,displacement)-force)) < 1d-9, &
            'distorted constant shear traction patch')
        call test_rigid(shell,dense)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_curved_bending(reference_nodes)
        !! Check a thin curved cantilever under an end bending moment.
        real(real64), intent(in) :: reference_nodes(:,:)
            !! Q8 reference nodal coordinates.
        type(mesh) :: shell
        type(isotropic_elastic_material) :: props
        type(csr_matrix) :: matrix
        real(real64) :: dirs(3,8), load(48), theta, angle, radius, h, exact
        real(real64) :: reduced(15,15), solution(15,1), ratio
        real(real64), allocatable :: rhs(:), stiffness(:,:)
        integer :: free(15), i, j, count, level, info, index
        character(:), allocatable :: message

        radius = 20d0
        angle = acos(-1d0)/6d0
        allocate(shell%coordinates(3,8))
        do i = 1, 8
            theta = 0.5d0*angle*(reference_nodes(1,i)+1d0)
            shell%coordinates(:,i) = &
                [radius*sin(theta),reference_nodes(2,i),radius*(1d0-cos(theta))]
            dirs(:,i) = [-sin(theta),0d0,cos(theta)]
        end do
        shell%node_ids = [(int(i,int64),i=1,8)]
        shell%cell_ids = [1_int64]
        shell%cell_types = [cell_quadrilateral8]
        shell%offsets = [1,9]
        shell%connectivity = [(i,i=1,8)]
        props%young = 2.1d6
        props%poisson = 0.3d0
        count = 0
        do i = 1, 8
            if (reference_nodes(1,i) == -1d0) cycle
            do j = 1, 3
                count = count+1
                free(count) = 6*(i-1)+2*j-1
            end do
        end do
        call require(count == 15, 'curved cantilever free DOF count')
        load = 0d0
        load(6*(2-1)+5) = 1d0/6d0
        load(6*(3-1)+5) = 1d0/6d0
        load(6*(6-1)+5) = 2d0/3d0
        do level = 1, 3
            h = 0.2d0/10d0**(level-1)
            call assemble_shell_3d(shell,dirs,[h],[props],matrix,rhs,message)
            call require(message == '', 'curved bending shell assembly: '//message)
            stiffness = csr_to_dense(matrix)
            reduced = stiffness(free,free)
            solution(:,1) = load(free)
            call dposv('U',15,1,reduced,15,solution,15,info)
            call require(info == 0, 'curved bending stiffness is positive definite')
            index = findloc(free,6*(6-1)+5,dim=1)
            exact = radius*angle/(props%young/(1d0-props%poisson**2)* &
                (2d0*h**3/12d0))
            ratio = solution(index,1)/exact
            if (abs(ratio-1d0) >= 0.05d0) write(*,*) 'curved bending ratio', h, ratio
            call require(abs(ratio-1d0) < 0.05d0, &
                'thin curved cantilever bending and locking')
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_curved_convergence(thickness, props)
        !! Compare curved cylindrical membrane energy to its continuum integral.
        real(real64), intent(in) :: thickness
            !! Cylinder thickness.
        type(isotropic_elastic_material), intent(in) :: props
            !! Isotropic elastic constants.
        type(mesh) :: shell
        type(csr_matrix) :: k
        real(real64), allocatable :: dirs(:,:), u(:), f(:), kd(:,:)
        real(real64) :: theta, radius, exact, value, errors(3)
        character(:), allocatable :: message
        integer :: level, n, cols, node, i, j, e, left, right, center

        radius = 3d0
        exact = props%young/(1d0-props%poisson**2)*2d0*0.6d0* &
            log((radius+thickness/2d0)/(radius-thickness/2d0))
        do level = 1, 3
            n = 2**(level-1)
            cols = 2*n+1
            allocate(shell%coordinates(3,2*cols+n+1), &
                shell%node_ids(2*cols+n+1), shell%cell_ids(n), &
                shell%cell_types(n), shell%offsets(n+1), &
                shell%connectivity(8*n),dirs(3,2*cols+n+1), &
                u(6*(2*cols+n+1)))
            do j = 1, 2
                do i = 1, cols
                    node = (j-1)*cols+i
                    theta = -0.3d0+0.6d0*real(i-1,real64)/real(2*n,real64)
                    shell%coordinates(:,node) = &
                        [radius*sin(theta),real(2*j-3,real64),radius*(1d0-cos(theta))]
                    dirs(:,node) = [-sin(theta),0d0,cos(theta)]
                end do
            end do
            do i = 0, n
                node = 2*cols+i+1
                theta = -0.3d0+0.6d0*real(i,real64)/real(n,real64)
                shell%coordinates(:,node) = &
                    [radius*sin(theta),0d0,radius*(1d0-cos(theta))]
                dirs(:,node) = [-sin(theta),0d0,cos(theta)]
            end do
            shell%node_ids = [(int(i,int64),i=1,size(shell%node_ids))]
            shell%cell_ids = [(int(i,int64),i=1,n)]
            shell%cell_types = cell_quadrilateral8
            shell%offsets = [(8*(i-1)+1,i=1,n+1)]
            do e = 1, n
                left = 2*e-1
                right = left+2
                center = left+1
                shell%connectivity(8*(e-1)+1:8*e) = &
                    [left,right,cols+right,cols+left,center, &
                    2*cols+e+1,cols+center,2*cols+e]
            end do
            call assemble_shell_3d(shell,dirs,[thickness],[props],k,f,message)
            call require(message == '', 'cylindrical shell assembly: '//message)
            kd = csr_to_dense(k)
            u = 0d0
            do i = 1, size(shell%node_ids)
                u(6*(i-1)+1:6*(i-1)+3) = dirs(:,i)
            end do
            value = dot_product(u,matmul(kd,u))
            errors(level) = abs(value/exact-1d0)
            if (level == 3) call test_curved_dynamics(shell,dirs,thickness, &
                k,u,exact,radius,n+1)
            deallocate(shell%coordinates,shell%node_ids,shell%cell_ids, &
                shell%cell_types,shell%offsets,shell%connectivity,dirs,u)
        end do
        call require(errors(3) < 1d-4 .and. errors(3) < errors(2) .and. &
            errors(2) < errors(1), 'curved cylindrical energy convergence')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_curved_dynamics(shell, dirs, thickness, stiffness, &
        mode, exact_stiffness, radius, reference_node)
        !! Check axisymmetric cylindrical vibration against continuum inertia.
        type(mesh), intent(in) :: shell
            !! Curved cylindrical sector mesh.
        real(real64), intent(in) :: dirs(:,:)
            !! Nodal unit directors.
        real(real64), intent(in) :: thickness
            !! Cylinder thickness.
        type(csr_matrix), intent(in) :: stiffness
            !! Unconstrained shell stiffness.
        real(real64), intent(in) :: mode(:)
            !! Uniform radial displacement mode.
        real(real64), intent(in) :: exact_stiffness
            !! Continuum radial stiffness.
        real(real64), intent(in) :: radius
            !! Cylinder radius.
        integer, intent(in) :: reference_node
            !! Node whose z displacement is the radial generalized coordinate.
        type(csr_matrix) :: mass
        type(structural_dynamic_problem) :: problem
        type(constraint_manager) :: constraints
        type(csr_gmres_solver) :: linear
        type(newton_solver) :: newton
        type(generalized_alpha_options) :: options
        type(generalized_alpha_info) :: info
        real(real64), allocatable :: dense_m(:,:), dense_k(:,:), times(:)
        real(real64), allocatable :: us(:,:), vs(:,:), acc(:,:), velocity(:)
        real(real64), allocatable :: acceleration(:), coeff(:)
        integer, allocatable :: dependent(:), offsets(:), columns(:)
        real(real64) :: density, discrete_k, discrete_m, omega, exact_omega
        integer :: i, j, count, n, independent
        character(:), allocatable :: message

        n = size(mode)
        independent = 6*(reference_node-1)+3
        call require(abs(mode(independent)-1d0) < 1d-14, &
            'curved oscillator independent coordinate')
        density = 3d0
        call assemble_shell_mass_3d(shell,dirs,[thickness],[density],mass,message)
        call require(message == '', 'curved oscillator mass: '//message)
        dense_m = csr_to_dense(mass)
        dense_k = csr_to_dense(stiffness)
        discrete_m = dot_product(mode,matmul(dense_m,mode))
        discrete_k = dot_product(mode,matmul(dense_k,mode))
        exact_omega = sqrt(exact_stiffness/(density*2d0*0.6d0*radius*thickness))
        omega = sqrt(discrete_k/discrete_m)
        call require(abs(omega/exact_omega-1d0) < 1d-4, &
            'curved radial natural frequency converges to continuum value')
        allocate(dependent(n-1),offsets(n),columns(n-1),coeff(n-1), &
            velocity(n),acceleration(n))
        j = 0
        count = 0
        offsets(1) = 1
        do i = 1, n
            if (i == independent) cycle
            j = j+1
            dependent(j) = i
            if (mode(i) /= 0d0) then
                count = count+1
                columns(count) = independent
                coeff(count) = mode(i)
            end if
            offsets(j+1) = count+1
        end do
        call constraints%initialize_relations(n,dependent,spread(0d0,1,n-1), &
            offsets,columns(:count),coeff(:count),message)
        call require(message == '', 'curved oscillator constraints: '//message)
        problem%stiffness = stiffness
        allocate(problem%load(n),source=0d0)
        velocity = 0d0
        acceleration = -omega**2*mode
        linear%relative_tolerance = 1d-12
        newton%absolute_tolerance = 1d-10
        options%adaptive = .false.
        options%step = 1d0/2048d0
        call integrate_generalized_alpha(problem,mass,constraints,linear,newton, &
            options,[0d0,0.0625d0],mode,velocity,acceleration,times,us,vs,acc,info,message)
        call require(message == '', 'curved shell transient: '//message)
        call require(abs(us(independent,size(times))-cos(exact_omega*0.0625d0)) < 1d-5, &
            'curved radial vibration follows continuum oscillator')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_invalid(shell, dirs, thickness, props)
        !! Reject invalid materials, temperatures and director orientation.
        type(mesh), intent(in) :: shell
            !! Valid flat shell mesh.
        real(real64), intent(in) :: dirs(3,8)
            !! Valid reference directors.
        real(real64), intent(in) :: thickness
            !! Positive shell thickness.
        type(isotropic_elastic_material), intent(in) :: props
            !! Valid isotropic material.
        type(isotropic_elastic_material) :: bad
        type(csr_matrix) :: k
        real(real64), allocatable :: f(:)
        real(real64) :: temperatures(8)
        character(:), allocatable :: message

        bad = props
        bad%poisson = 0.5d0
        call assemble_shell_3d(shell,dirs,[thickness],[bad],k,f,message)
        call require(index(message,'material') > 0 .and. .not. allocated(f), &
            'reject invalid shell material without a load vector')
        call assemble_shell_3d(shell,dirs,[thickness],[props],k,f,message, &
            temperature_gradient_nodes=spread(1d0,1,8))
        call require(index(message,'requires') > 0 .and. .not. allocated(f), &
            'reject temperature gradient without nodal temperature')
        temperatures = 20d0
        temperatures(1) = ieee_value(0d0,ieee_quiet_nan)
        call assemble_shell_3d(shell,dirs,[thickness],[props],k,f,message, &
            temperature_nodes=temperatures)
        call require(index(message,'finite') > 0, 'reject nonfinite temperature')
        call assemble_shell_3d(shell,-dirs,[thickness],[props],k,f,message)
        call require(index(message,'inverted') > 0 .and. .not. allocated(f), &
            'reject inverted shell director orientation')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_dynamics(shell, dirs, thickness, props)
        !! Integrate an analytically constrained shell membrane oscillator.
        type(mesh), intent(in) :: shell
            !! Flat shell mesh.
        real(real64), intent(in) :: dirs(3,8)
            !! Constant reference directors.
        real(real64), intent(in) :: thickness
            !! Shell thickness.
        type(isotropic_elastic_material), intent(in) :: props
            !! Isotropic material.
        type(structural_dynamic_problem) :: problem
        type(csr_matrix) :: mass
        type(constraint_manager) :: constraints
        type(csr_gmres_solver) :: linear
        type(newton_solver) :: newton
        type(generalized_alpha_options) :: options
        type(generalized_alpha_info) :: info
        type(bdf) :: solver
        real(real64) :: u(48), v(48), acceleration(48), force(48), omega, density
        real(real64), allocatable :: times(:), us(:,:), vs(:,:), acc(:,:)
        integer :: dependent(47), offsets(48), columns(8), i, j, count, status
        real(real64) :: coefficients(8)
        character(:), allocatable :: message

        density = 3d0
        call assemble_shell_3d(shell,dirs,[thickness],[props],problem%stiffness, &
            problem%load,message)
        call require(message == '', 'dynamic shell stiffness: '//message)
        allocate(shell_ramp_load :: problem%varying_load)
        call problem%residual(0.25d0,spread(0d0,1,48),force,status,message)
        call require(message == '' .and. status == nonlinear_ok .and. &
            abs(force(7)+0.5d0) < 1d-12, 'time-dependent shell load')
        deallocate(problem%varying_load)
        call assemble_shell_mass_3d(shell,dirs,[thickness],[density],mass,message)
        call require(message == '', 'dynamic shell mass: '//message)
        j = 0
        count = 0
        offsets(1) = 1
        do i = 1, 48
            if (i == 7) cycle
            j = j+1
            dependent(j) = i
            if (mod(i-1,6) == 0) then
                if (shell%coordinates(1,(i-1)/6+1) /= 0d0) then
                    count = count+1
                    columns(count) = 7
                    coefficients(count) = shell%coordinates(1,(i-1)/6+1)
                end if
            end if
            offsets(j+1) = count+1
        end do
        call constraints%initialize_relations(48,dependent,spread(0d0,1,47), &
            offsets,columns(:count),coefficients(:count),message)
        call require(message == '', 'shell oscillator constraints: '//message)
        u = 0d0
        do i = 1, 8
            u(6*(i-1)+1) = shell%coordinates(1,i)
        end do
        v = 0d0
        omega = sqrt(3d0*props%young/((1d0-props%poisson**2)*density))
        acceleration = -omega**2*u
        linear%relative_tolerance = 1d-12
        newton%absolute_tolerance = 1d-10
        options%adaptive = .false.
        options%step = 1d0/2048d0
        call integrate_generalized_alpha(problem,mass,constraints,linear,newton, &
            options,[0d0,0.125d0],u,v,acceleration,times,us,vs,acc,info,message)
        call require(message == '', 'shell generalized-alpha: '//message)
        call require(abs(us(7,size(times))-cos(omega*0.125d0)) < 1d-5, &
            'shell membrane oscillator generalized-alpha trajectory')
        call solver%set_absolute_tolerance(1d-10)
        call solver%set_relative_tolerance(1d-9)
        call integrate_bdf_dynamics(problem,mass,constraints,solver, &
            [0d0,0.125d0],u,v,times,us,vs,message)
        call require(message == '', 'shell BDF: '//message)
        call require(abs(us(7,size(times))-cos(omega*0.125d0)) < 1d-6, &
            'shell membrane oscillator BDF trajectory')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_rigid(shell, stiffness)
        !! Check all infinitesimal rigid translations and rotations.
        type(mesh), intent(in) :: shell
            !! Shell geometry.
        real(real64), intent(in) :: stiffness(:,:)
            !! Shell stiffness.
        real(real64) :: motion(48), axis(3), point(3), scale
        integer :: i, j, p
        scale = maxval(abs(stiffness))
        do j = 1, 3
            motion = 0d0
            do i = 1, 8
                motion(6*(i-1)+j) = 1d0
            end do
            call require(maxval(abs(matmul(stiffness,motion))) < 1d-10*scale, &
                'shell rigid translation')
            motion = 0d0
            axis = 0d0
            axis(j) = 1d0
            do i = 1, 8
                p = 6*(i-1)
                point = shell%coordinates(:,i)
                motion(p+1:p+3) = [axis(2)*point(3)-axis(3)*point(2), &
                    axis(3)*point(1)-axis(1)*point(3), &
                    axis(1)*point(2)-axis(2)*point(1)]
                motion(p+4:p+6) = axis
            end do
            call require(maxval(abs(matmul(stiffness,motion))) < 1d-10*scale, &
                'shell rigid rotation')
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_modes(stiffness)
        !! Check that only six rigid-body modes have zero stiffness.
        real(real64), intent(in) :: stiffness(:,:)
            !! Symmetric element stiffness.
        real(real64) :: work(48,48), pivot, tol
        integer :: i, j, k, rank
        work = stiffness/maxval(abs(stiffness))
        tol = 1d-10
        rank = 0
        do k = 1, 48
            pivot = maxval([(work(i,i),i=k,48)])
            if (pivot < tol) exit
            do i = k, 48
                if (work(i,i) == pivot) exit
            end do
            if (i /= k) then
                block
                    real(real64) :: temp(48)
                    temp = work(k,:)
                    work(k,:) = work(i,:)
                    work(i,:) = temp
                    temp = work(:,k)
                    work(:,k) = work(:,i)
                    work(:,i) = temp
                end block
            end if
            do i = k+1, 48
                do j = k+1, 48
                    work(i,j) = work(i,j)-work(i,k)*work(k,j)/pivot
                end do
            end do
            rank = rank+1
        end do
        call require(rank == 42, 'shell has exactly six zero-stiffness modes')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_thermal(shell, dirs, thickness, props)
        !! Check free uniform expansion and linear through-thickness heating.
        type(mesh), intent(in) :: shell
            !! Flat shell mesh.
        real(real64), intent(in) :: dirs(3,8)
            !! Constant reference directors.
        real(real64), intent(in) :: thickness
            !! Shell thickness.
        type(isotropic_elastic_material), intent(in) :: props
            !! Isotropic thermal material.
        type(csr_matrix) :: k
        real(real64), allocatable :: f(:), kd(:,:)
        real(real64) :: u(48), factor, xx, yy
        character(:), allocatable :: message
        integer :: i, p

        call assemble_shell_3d(shell,dirs,[thickness],[props],k,f,message, &
            temperature_nodes=spread(30d0,1,8))
        call require(message == '', 'shell uniform thermal load: '//message)
        kd = csr_to_dense(k)
        factor = props%expansion*10d0
        u = 0d0
        do i = 1, 8
            p = 6*(i-1)
            u(p+1:p+2) = factor*shell%coordinates(1:2,i)
        end do
        call require(maxval(abs(matmul(kd,u)-f)) < 1d-10, &
            'uniform thermal expansion is stress-free')
        call assemble_shell_3d(shell,dirs,[thickness],[props],k,f,message, &
            temperature_nodes=spread(20d0,1,8), &
            temperature_gradient_nodes=spread(5d0,1,8))
        call require(message == '', 'shell thermal gradient: '//message)
        factor = props%expansion*5d0
        u = 0d0
        do i = 1, 8
            p = 6*(i-1)
            xx = shell%coordinates(1,i)
            yy = shell%coordinates(2,i)
            u(p+3) = -0.5d0*factor*(xx*xx+yy*yy)
            u(p+4) = -factor*yy
            u(p+5) = factor*xx
        end do
        call require(maxval(abs(matmul(kd,u)-f)) < 1d-10, &
            'linear temperature gradient produces free thermal bending')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine require(condition, message)
        !! Fail the test with a diagnostic when a condition is false.
        logical, intent(in) :: condition
            !! Test assertion.
        character(*), intent(in) :: message
            !! Failure description.
        if (.not. condition) then
            write(*,'(a)') 'FAIL: '//message
            error stop 1
        end if
    end subroutine
end program
