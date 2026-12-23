! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program fem_modal_tests
    !! Verify sparse constrained structural modes and failure reporting.
    use iso_fortran_env, only : real64, int64
    use linalg_sparse, only : csr_matrix, dense_to_csr, csr_to_dense
    use lapack, only : dgesv
    use fem_kernel, only : constraint_manager, modal_options, modal_info, &
        solve_modes, mesh, cell_line, cell_quadrilateral, cell_quadrilateral8, &
        reference_element, create_element, csr_gmres_solver, newton_solver, &
        nonlinear_solver_info
    use fem_physics, only : beam_section, beam_timoshenko, &
        beam_euler_bernoulli, assemble_beam_3d, assemble_beam_mass_3d, &
        assemble_shell_3d, assemble_shell_mass_3d, isotropic_elastic_material, &
        finite_strain_problem, assemble_elasticity_mass, constant_diffusion_data
    implicit none

    interface
        subroutine dsygv(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, info)
            !! Solve a dense symmetric definite generalized eigenproblem.
            import :: real64
            integer, intent(in) :: itype
                !! Generalized problem type.
            character, intent(in) :: jobz
                !! Eigenvector selection.
            character, intent(in) :: uplo
                !! Triangle supplied.
            integer, intent(in) :: n
                !! Matrix order.
            integer, intent(in) :: lda
                !! Leading dimension of A.
            integer, intent(in) :: ldb
                !! Leading dimension of B.
            integer, intent(in) :: lwork
                !! Workspace length.
            real(real64), intent(inout) :: a(lda,*)
                !! Symmetric stiffness, overwritten.
            real(real64), intent(inout) :: b(ldb,*)
                !! Positive definite mass, overwritten.
            real(real64), intent(out) :: w(*)
                !! Ascending eigenvalues.
            real(real64), intent(out) :: work(*)
                !! Workspace.
            integer, intent(out) :: info
                !! LAPACK status.
        end subroutine
    end interface

    call test_massless_constraints()
    call test_nonconvergence()
    call test_beam(beam_timoshenko)
    call test_beam(beam_euler_bernoulli)
    call test_beam_convergence()
    call test_shell(.false.)
    call test_shell(.true.)
    call test_prestressed_solid()
contains
! ------------------------------------------------------------------------------
    subroutine test_massless_constraints()
        !! Check homogeneous affine constraints, massless coupling and errors.
        type(csr_matrix) :: stiffness, mass
        type(constraint_manager) :: constraints
        type(modal_options) :: options
        type(modal_info) :: info
        real(real64) :: k(5,5), m(5,5), residual(5)
        real(real64), allocatable :: values(:), modes(:,:)
        character(:), allocatable :: error
        integer :: i

        k = 0d0
        m = 0d0
        k(1,1) = 2d0
        k(2,2) = 4d0
        k(3,3) = 9d0
        k(4,4) = 10d0
        k(5,5) = 1d0
        k(1,4) = 2d0
        k(4,1) = 2d0
        do i = 1, 3
            m(i,i) = 1d0
        end do
        stiffness = dense_to_csr(k)
        mass = dense_to_csr(m)
        call constraints%initialize_relations(5,[5],[3d0],[1,1], &
            [integer ::],[real(real64) ::],error)
        call require(error == '', 'initialize modal constraints: '//error)
        options%count = 2
        options%shift = -1d0
        options%basis_size = 3
        call solve_modes(stiffness,mass,constraints,options,values,modes,info,error)
        call require(error == '', 'solve massless modes: '//error)
        call require(maxval(abs(values-[1.6d0,4d0])) < 1d-8, 'massless eigenvalues')
        call require(maxval(abs(modes(5,:))) < 1d-12, 'affine offset excluded')
        do i = 1, 2
            residual = matmul(k,modes(:,i))-values(i)*matmul(m,modes(:,i))
            call require(norm2(residual(:4)) < 1d-8, 'massless eigenpair residual')
            call require(abs(dot_product(modes(:,i),matmul(m,modes(:,i)))-1d0) &
                < 1d-10, 'mass normalization')
        end do
        call require(abs(dot_product(modes(:,1),matmul(m,modes(:,2)))) < 1d-9, &
            'mass orthogonality')
        options%linear_max_matvecs = 1
        options%drop_tolerance = 1d0
        call solve_modes(stiffness,mass,constraints,options,values,modes,info,error)
        call require(len(error) > 0 .and. info%linear_status /= 0 .and. &
            .not. allocated(values) .and. .not. allocated(modes), &
            'inner solver failure returns diagnostics')
        options%linear_max_matvecs = 1000
        options%drop_tolerance = 1d-8
        call constraints%initialize_relations(5,[5],[3d0],[1,2], &
            [1],[0.5d0],error)
        call require(error == '', 'initialize multipoint modal constraint: '//error)
        call solve_modes(stiffness,mass,constraints,options,values,modes,info,error)
        call require(error == '', 'solve multipoint modes: '//error)
        call require(maxval(abs(values-[1.85d0,4d0])) < 1d-8, &
            'multipoint eigenvalues')
        call require(maxval(abs(modes(5,:)-0.5d0*modes(1,:))) < 1d-10, &
            'homogeneous multipoint expansion')
        call constraints%initialize_relations(5,[5],[3d0],[1,1], &
            [integer ::],[real(real64) ::],error)
        call require(error == '', 'restore modal constraint: '//error)
        options%count = 4
        call solve_modes(stiffness,mass,constraints,options,values,modes,info,error)
        call require(len(error) > 0 .and. .not. allocated(values) .and. &
            .not. allocated(modes), 'invalid count returns no modes')
        options%count = 2
        options%shift = 1.6d0
        call solve_modes(stiffness,mass,constraints,options,values,modes,info,error)
        call require(len(error) > 0 .and. .not. allocated(values) .and. &
            .not. allocated(modes), 'singular shift returns no modes')
        k(1,1) = -2d0
        k(1,4) = 0d0
        k(4,1) = 0d0
        stiffness = dense_to_csr(k)
        options%shift = -3d0
        call solve_modes(stiffness,mass,constraints,options,values,modes,info,error)
        call require(error == '', 'solve unstable modes: '//error)
        call require(abs(values(1)+2d0) < 1d-8, 'negative eigenvalue preserved')

        options%use_sparse_direct = .true.
        call solve_modes(stiffness,mass,constraints,options,values,modes,info,error)
        call require(error == '', 'direct solve with massless DOF: '//error)
        call require(maxval(abs(values-[-2d0,4d0])) < 1d-8, &
            'direct shift recovers the constrained eigenvalues')
        options%shift = -2d0
        call solve_modes(stiffness,mass,constraints,options,values,modes,info,error)
        call require(len(error) > 0 .and. info%linear_status /= 0 .and. &
            .not. allocated(values) .and. .not. allocated(modes), &
            'singular direct shift returns diagnostics and no modes')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_nonconvergence()
        !! Report ARPACK nonconvergence without returning partial results.
        type(csr_matrix) :: stiffness, mass
        type(constraint_manager) :: constraints
        type(modal_options) :: options
        type(modal_info) :: info
        real(real64) :: k(30,30), m(30,30)
        real(real64), allocatable :: values(:), modes(:,:)
        integer :: i
        character(:), allocatable :: error

        k = 0d0
        m = 0d0
        do i = 1, 30
            k(i,i) = real(i*i,real64)
            m(i,i) = 1d0
        end do
        stiffness = dense_to_csr(k)
        mass = dense_to_csr(m)
        call constraints%initialize_relations(30,[integer ::],[real(real64) ::], &
            [1],[integer ::],[real(real64) ::],error)
        call require(error == '', 'initialize unconstrained modes: '//error)
        options%count = 2
        options%shift = -1d0
        options%basis_size = 3
        options%max_iterations = 1
        options%tolerance = 1d-14
        call solve_modes(stiffness,mass,constraints,options,values,modes,info,error)
        call require(len(error) > 0 .and. info%arpack_status /= 0 .and. &
            .not. allocated(values) .and. .not. allocated(modes), &
            'ARPACK nonconvergence returns diagnostics')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_beam_convergence()
        !! Check mesh convergence to the slender cantilever bending frequency.
        real(real64) :: exact, coarse, fine, timoshenko

        exact = 1.875104068711961d0**4*100d0*1d-6
        coarse = cantilever_eigenvalue(2,beam_euler_bernoulli)
        fine = cantilever_eigenvalue(8,beam_euler_bernoulli)
        timoshenko = cantilever_eigenvalue(8,beam_timoshenko)
        call require(abs(fine-exact) < abs(coarse-exact), &
            'Euler beam bending frequency converges')
        call require(abs(fine/exact-1d0) < 0.005d0, &
            'Euler beam bending matches cantilever solution')
        call require(abs(timoshenko/exact-1d0) < 0.005d0, &
            'Timoshenko slender-beam bending matches cantilever solution')
    end subroutine
! ------------------------------------------------------------------------------
    function cantilever_eigenvalue(ne, formulation) result(value)
        !! Compute the lowest in-plane cantilever bending eigenvalue.
        integer, intent(in) :: ne
            !! Number of equal beam elements.
        integer, intent(in) :: formulation
            !! Beam formulation.
        real(real64) :: value
            !! Lowest bending eigenvalue.
        type(mesh) :: model
        type(beam_section) :: section
        type(csr_matrix) :: stiffness, mass
        type(constraint_manager) :: constraints
        type(modal_options) :: options
        type(modal_info) :: info
        integer, allocatable :: slaves(:)
        real(real64), allocatable :: load(:), values(:), modes(:,:)
        integer :: i, j, count, n
        character(:), allocatable :: error

        n = ne+1
        allocate(model%coordinates(3,n),model%node_ids(n),model%cell_ids(ne), &
            model%cell_types(ne),model%offsets(ne+1), &
            model%connectivity(2*ne),slaves(6*n-2*ne))
        model%coordinates = 0d0
        do i = 1, n
            model%coordinates(1,i) = real(i-1,real64)/ne
            model%node_ids(i) = int(i,int64)
        end do
        do i = 1, ne
            model%cell_ids(i) = int(i,int64)
            model%cell_types(i) = cell_line
            model%offsets(i) = 2*i-1
            model%connectivity(2*i-1:2*i) = [i,i+1]
        end do
        model%offsets(ne+1) = 2*ne+1
        section%young = 100d0
        section%shear = 40d0
        section%area = 1d0
        section%iy = 1d-6
        section%iz = 1d-6
        section%torsion_constant = 2d-6
        section%shear_area_y = 0.8d0
        section%shear_area_z = 0.8d0
        section%orientation = [0d0,1d0,0d0]
        call assemble_beam_3d(model,[section],formulation,stiffness,load,error)
        call require(error == '', 'assemble cantilever stiffness: '//error)
        call assemble_beam_mass_3d(model,[section],formulation,[1d0],mass,error)
        call require(error == '', 'assemble cantilever mass: '//error)
        count = 0
        do i = 1, n
            do j = 1, 6
                if (i > 1 .and. (j == 2 .or. j == 6)) cycle
                count = count+1
                slaves(count) = 6*(i-1)+j
            end do
        end do
        call constraints%initialize_relations(6*n,slaves,spread(0d0,1,count), &
            spread(1,1,count+1),[integer ::],[real(real64) ::],error)
        call require(error == '', 'initialize cantilever constraints: '//error)
        options%shift = -0.01d0
        call solve_modes(stiffness,mass,constraints,options,values,modes,info,error)
        call require(error == '', 'solve cantilever mode: '//error)
        value = values(1)
    end function
! ------------------------------------------------------------------------------
    subroutine test_prestressed_solid()
        !! Compare a thermally loaded finite-strain tangent with dense eigenvalues.
        type(finite_strain_problem) :: problem
        type(csr_matrix) :: stiffness, mass
        type(constraint_manager) :: constraints
        type(modal_options) :: options
        type(modal_info) :: info
        type(newton_solver) :: nonlinear
        type(csr_gmres_solver) :: linear
        type(nonlinear_solver_info) :: equilibrium_info
        real(real64) :: state(8), reference_state(8)
        real(real64) :: reference_eigenvalues(3), work(9), baseline
        real(real64), allocatable :: values(:), modes(:,:), k(:,:), m(:,:), &
            kr(:,:), mr(:,:)
        integer :: free(3), lapack_status
        character(:), allocatable :: error

        problem%model%coordinates = reshape([0d0,0d0,0d0, 1d0,0d0,0d0, &
            1d0,1d0,0d0, 0d0,1d0,0d0],[3,4])
        problem%model%node_ids = [1_int64,2_int64,3_int64,4_int64]
        problem%model%cell_ids = [1_int64]
        problem%model%cell_types = [cell_quadrilateral]
        problem%model%offsets = [1,5]
        problem%model%connectivity = [1,2,3,4]
        problem%dimension = 2
        problem%field_name = 'u'
        allocate(problem%isotropic(1))
        problem%isotropic(1)%young = 100d0
        problem%isotropic(1)%poisson = 0.25d0
        problem%isotropic(1)%expansion = 0.001d0
        problem%isotropic(1)%reference_temperature = 293d0
        problem%temperature_nodes = [303d0,303d0,303d0,303d0]
        call assemble_elasticity_mass(problem%model,constant_diffusion_data(2d0), &
            2,0d0,mass,error)
        call require(error == '', 'assemble solid mass: '//error)
        call constraints%initialize_relations(8,[1,2,3,5,7], &
            [0d0,0d0,0d0,0d0,0d0],[1,1,1,1,1,1], &
            [integer ::],[real(real64) ::],error)
        call require(error == '', 'initialize solid constraints: '//error)
        options%count = 2
        options%shift = -1d0
        reference_state = 0d0
        linear%relative_tolerance = 1d-12
        call nonlinear%solve(problem,linear,constraints,reference_state, &
            equilibrium_info,error)
        call require(error == '', 'solve thermal equilibrium: '//error)
        call problem%tangent(reference_state,stiffness,error)
        call require(error == '', 'assemble reference tangent: '//error)
        call solve_modes(stiffness,mass,constraints,options,values,modes,info,error)
        call require(error == '', 'solve reference solid modes: '//error)
        baseline = values(1)
        call constraints%initialize_relations(8,[1,2,3,5,7], &
            [0d0,0d0,0.1d0,0.1d0,0d0],[1,1,1,1,1,1], &
            [integer ::],[real(real64) ::],error)
        call require(error == '', 'initialize prestressed constraints: '//error)
        state = reference_state
        call nonlinear%solve(problem,linear,constraints,state,equilibrium_info,error)
        call require(error == '', 'solve prestressed equilibrium: '//error)
        call problem%tangent(state,stiffness,error)
        call require(error == '', 'assemble prestressed tangent: '//error)
        call solve_modes(stiffness,mass,constraints,options,values,modes,info,error)
        call require(error == '', 'solve prestressed solid modes: '//error)
        call require(abs(values(1)-baseline) > 1d-3, &
            'finite deformation changes solid frequencies')
        free = [4,6,8]
        k = csr_to_dense(stiffness)
        m = csr_to_dense(mass)
        kr = k(free,free)
        mr = m(free,free)
        call dsygv(1,'N','U',3,kr,3,mr,3,reference_eigenvalues,work,9,lapack_status)
        call require(lapack_status == 0, 'dense solid reference eigensolve')
        call require(maxval(abs(values-reference_eigenvalues(:2))) < 1d-7, &
            'prestressed solid modes agree with dense reference')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_shell(curved)
        !! Compare physical shell modes with independently condensed dense modes.
        logical, intent(in) :: curved
            !! Use curved cylindrical geometry and varying directors.
        type(mesh) :: model
        class(reference_element), allocatable :: element
        type(isotropic_elastic_material) :: material
        type(csr_matrix) :: stiffness, mass
        type(constraint_manager) :: constraints
        type(modal_options) :: options
        type(modal_info) :: info
        real(real64), allocatable :: nodes(:,:), load(:), values(:), modes(:,:)
        real(real64), allocatable :: k(:,:), m(:,:), ka(:,:), ma(:,:), &
            kd(:,:), coupling(:,:), spectrum(:), work(:)
        real(real64) :: directors(3,8), transform(48,48), angle, c, sn
        integer :: slaves(18), active(25), drill(5), pivots(5)
        integer :: i, j, s, a, d, lapack_status
        character(:), allocatable :: error

        call create_element(cell_quadrilateral8,element,error)
        call require(error == '', 'create modal shell element')
        call element%reference_nodes(nodes)
        allocate(model%coordinates(3,8))
        do i = 1, 8
            angle = 0d0
            if (curved) angle = 0.2d0*nodes(1,i)
            c = cos(angle)
            sn = sin(angle)
            if (curved) then
                model%coordinates(:,i) = [5d0*sn,nodes(2,i),5d0*(1d0-c)]
            else
                model%coordinates(:,i) = [nodes(1,i),nodes(2,i),0d0]
            end if
            directors(:,i) = [-sn,0d0,c]
        end do
        model%node_ids = [(int(i,int64),i=1,8)]
        model%cell_ids = [1_int64]
        model%cell_types = [cell_quadrilateral8]
        model%offsets = [1,9]
        model%connectivity = [(i,i=1,8)]
        material%young = 100d0
        material%poisson = 0.25d0
        call assemble_shell_3d(model,directors,[0.2d0],[material], &
            stiffness,load,error)
        call require(error == '', 'assemble modal shell stiffness: '//error)
        call assemble_shell_mass_3d(model,directors,[0.2d0],[3d0],mass,error)
        call require(error == '', 'assemble modal shell mass: '//error)
        s = 0
        a = 0
        d = 0
        do i = 1, 8
            do j = 1, 6
                if (abs(nodes(1,i)+1d0) < 1d-12) then
                    s = s+1
                    slaves(s) = 6*(i-1)+j
                else if (j == 6) then
                    d = d+1
                    drill(d) = 6*(i-1)+j
                else
                    a = a+1
                    active(a) = 6*(i-1)+j
                end if
            end do
        end do
        call require(s == 18 .and. a == 25 .and. d == 5, 'shell partitions')
        call constraints%initialize_relations(48,slaves,spread(0d0,1,s), &
            spread(1,1,s+1),[integer ::],[real(real64) ::],error)
        call require(error == '', 'initialize shell constraints: '//error)
        options%count = 3
        options%shift = -1d0
        options%basis_size = 15
        call solve_modes(stiffness,mass,constraints,options,values,modes,info,error)
        call require(error == '', 'solve shell modes: '//error)
        k = csr_to_dense(stiffness)
        m = csr_to_dense(mass)
        transform = 0d0
        do i = 1, 8
            do j = 1, 3
                transform(6*(i-1)+j,6*(i-1)+j) = 1d0
            end do
            angle = 0d0
            if (curved) angle = 0.2d0*nodes(1,i)
            c = cos(angle)
            sn = sin(angle)
            transform(6*(i-1)+4:6*i,6*(i-1)+4) = [c,0d0,sn]
            transform(6*(i-1)+4:6*i,6*(i-1)+5) = [0d0,1d0,0d0]
            transform(6*(i-1)+4:6*i,6*(i-1)+6) = directors(:,i)
        end do
        k = matmul(transpose(transform),matmul(k,transform))
        m = matmul(transpose(transform),matmul(m,transform))
        kd = k(drill,drill)
        coupling = k(drill,active)
        call dgesv(d,a,kd,d,pivots,coupling,d,lapack_status)
        call require(lapack_status == 0, 'condense shell drilling stiffness')
        ka = k(active,active)-matmul(k(active,drill),coupling)
        ma = m(active,active)
        allocate(spectrum(a),work(3*a))
        call dsygv(1,'N','U',a,ka,a,ma,a,spectrum,work,size(work),lapack_status)
        call require(lapack_status == 0, 'dense shell reference eigensolve')
        call require(all(spectrum(:3) > 0d0), 'stable shell reference modes')
        call require(maxval(abs(values-spectrum(:3))/spectrum(:3)) < 1d-6, &
            'shell eigenvalues agree with condensed dense reference')
        call require(maxval(abs(modes(slaves,:))) < 1d-12, 'shell fixed edge')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_beam(formulation)
        !! Compare the axial mode of a constrained single beam with its exact FE value.
        integer, intent(in) :: formulation
            !! Beam formulation.
        type(mesh) :: model
        type(beam_section) :: section
        type(csr_matrix) :: stiffness, mass
        type(constraint_manager) :: constraints
        type(modal_options) :: options
        type(modal_info) :: info
        real(real64), allocatable :: load(:), values(:), modes(:,:)
        character(:), allocatable :: error
        integer :: slaves(10), i, j

        model%coordinates = reshape([0d0,0d0,0d0,2d0,0d0,0d0],[3,2])
        model%node_ids = [1_int64,2_int64]
        model%cell_ids = [1_int64]
        model%cell_types = [cell_line]
        model%offsets = [1,3]
        model%connectivity = [1,2]
        section%young = 100d0
        section%shear = 40d0
        section%area = 3d0
        section%iy = 2d0
        section%iz = 4d0
        section%torsion_constant = 1.5d0
        section%shear_area_y = 2d0
        section%shear_area_z = 1d0
        section%orientation = [0d0,1d0,0d0]
        call assemble_beam_3d(model,[section],formulation,stiffness,load,error)
        call require(error == '', 'assemble modal beam stiffness: '//error)
        call assemble_beam_mass_3d(model,[section],formulation,[2d0],mass,error)
        call require(error == '', 'assemble modal beam mass: '//error)
        j = 0
        do i = 1, 12
            if (i == 1 .or. i == 7) cycle
            j = j+1
            slaves(j) = i
        end do
        call constraints%initialize_relations(12,slaves,spread(0d0,1,10), &
            spread(1,1,11),[integer ::],[real(real64) ::],error)
        call require(error == '', 'initialize beam modal constraints: '//error)
        options%shift = -1d0
        call solve_modes(stiffness,mass,constraints,options,values,modes,info,error)
        call require(error == '', 'solve axial beam mode: '//error)
        call require(abs(values(1)) < 1d-8, 'free axial rigid mode')
        options%shift = 100d0
        call solve_modes(stiffness,mass,constraints,options,values,modes,info,error)
        call require(error == '', 'solve shifted beam mode: '//error)
        call require(abs(values(1)-150d0) < 1d-8, 'analytical axial beam mode')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine require(condition, message)
        !! Stop the test with a diagnostic when a check fails.
        logical, intent(in) :: condition
            !! Required condition.
        character(*), intent(in) :: message
            !! Failure description.
        if (.not. condition) then
            print *, 'FAIL: ',message
            error stop 1
        end if
    end subroutine
end program
