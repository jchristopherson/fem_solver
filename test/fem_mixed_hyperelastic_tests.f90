! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program fem_mixed_hyperelastic_tests
    !! Verify mixed material and element derivatives and quasistatic solves.
    use iso_fortran_env, only : real64, int64
    use omp_lib, only : omp_get_max_threads, omp_set_num_threads
    use linalg_sparse, only : csr_matrix, csr_to_dense
    use fem_kernel, only : mesh, reference_element, create_element, &
        cell_triangle6, cell_quadrilateral9, cell_tetrahedron10, &
        constraint_manager, csr_gmres_solver, newton_solver, &
        nonlinear_solver_info
    use fem_physics, only : mooney_rivlin_material, &
        mixed_hyperelastic_response, mixed_hyperelastic_problem, &
        mixed_hyperelastic_dofs, assemble_mixed_hyperelastic, &
        plane_strain, plane_stress
    implicit none

    interface
        subroutine dposv(uplo, n, nrhs, a, lda, b, ldb, info)
            !! Solve a positive-definite system for the stability test.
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
                !! Right-hand sides, overwritten by the solutions.
            integer, intent(out) :: info
                !! LAPACK status.
        end subroutine
        subroutine dsygv(itype, jobz, uplo, n, a, lda, b, ldb, w, work, &
            lwork, info)
            !! Solve a symmetric generalized eigenproblem for the test.
            import :: real64
            integer, intent(in) :: itype
                !! Generalized eigenproblem type.
            character, intent(in) :: jobz
                !! Whether to compute eigenvectors.
            character, intent(in) :: uplo
                !! Triangle of each symmetric matrix supplied to LAPACK.
            integer, intent(in) :: n
                !! Matrix order.
            integer, intent(in) :: lda
                !! Leading dimension of A.
            integer, intent(in) :: ldb
                !! Leading dimension of B.
            integer, intent(in) :: lwork
                !! Number of workspace entries.
            real(real64), intent(inout) :: a(lda,*)
                !! Symmetric numerator, overwritten by LAPACK.
            real(real64), intent(inout) :: b(ldb,*)
                !! Positive-definite metric, overwritten by its factor.
            real(real64), intent(out) :: w(*)
                !! Eigenvalues in ascending order.
            real(real64), intent(out) :: work(*)
                !! LAPACK workspace.
            integer, intent(out) :: info
                !! LAPACK status.
        end subroutine
    end interface

    call test_material(.false.)
    call test_material(.true.)
    call test_neo_hookean()
    call test_element(cell_triangle6,plane_strain,.false.)
    call test_element(cell_triangle6,plane_stress,.true.)
    call test_element(cell_quadrilateral9,plane_strain,.true.)
    call test_element(cell_quadrilateral9,plane_stress,.false.)
    call test_element(cell_tetrahedron10,plane_strain,.false.)
    call test_element(cell_tetrahedron10,plane_strain,.true.)
    call test_solve(2,plane_strain,.false.)
    call test_solve(2,plane_stress,.true.)
    call test_solve(3,plane_strain,.true.)
    call test_invalid()
    call test_threads()
    call test_stability(cell_triangle6)
    call test_stability(cell_quadrilateral9)
    call test_stability(cell_tetrahedron10)
contains
! ------------------------------------------------------------------------------
    subroutine test_threads()
        !! Check that results and reported failures do not depend on the number
        !! of threads, and that the tangent follows a changed mesh.
        type(mixed_hyperelastic_problem) :: problem
        type(csr_matrix) :: serial, parallel, changed
        real(real64), allocatable :: x(:), serial_residual(:)
        real(real64), allocatable :: parallel_residual(:), residual(:)
        integer, allocatable :: pressure_dofs(:)
        integer :: n, i, threads, status
        character(:), allocatable :: error, serial_error
        logical :: retry

        threads = omp_get_max_threads()
        call make_patch(cell_tetrahedron10,4,problem%model)
        problem%dimension = 3
        allocate(problem%materials(1))
        problem%materials(1)%c10 = 2d0
        problem%materials(1)%c01 = 0.5d0
        problem%materials(1)%bulk_modulus = 100d0
        call mixed_hyperelastic_dofs(problem%model,3,pressure_dofs,n,error)
        call require(error == '', 'threaded DOFs: '//error)
        allocate(x(n),residual(n))
        do i = 1, n
            x(i) = 2d-3*sin(real(i,real64))
        end do
        call omp_set_num_threads(1)
        call assemble_mixed_hyperelastic(problem,x,serial,serial_residual, &
            error,retry)
        call require(error == '', 'serial mixed assembly: '//error)
        call omp_set_num_threads(4)
        call assemble_mixed_hyperelastic(problem,x,parallel, &
            parallel_residual,error,retry)
        call require(error == '', 'parallel mixed assembly: '//error)
        call require(all(serial%row_indices == parallel%row_indices) .and. &
            all(serial%column_indices == parallel%column_indices), &
            'thread-independent pattern')
        call require(all(serial%values == parallel%values), &
            'thread-independent tangent')
        call require(all(serial_residual == parallel_residual), &
            'thread-independent residual')

        ! Reuse the cached structure, then change the mesh beneath it.
        do i = 1, 2
            call problem%tangent(x,changed,error)
            call require(error == '', 'cached mixed tangent: '//error)
            call require(all(changed%values == serial%values), &
                'cached tangent matches')
        end do
        n = size(problem%model%cell_ids)
        problem%model%connectivity = &
            [problem%model%connectivity(10*(n-1)+1:), &
            problem%model%connectivity(:10*(n-1))]
        call problem%tangent(x,changed,error)
        call require(error == '', 'reordered mixed tangent: '//error)
        call require(maxval(abs(csr_to_dense(changed)-csr_to_dense(serial))) &
            < 1d-10, 'tangent is independent of cell order')

        ! Many cells fail here; the first one in the mesh must be reported.
        x(:3*size(problem%model%node_ids)) = -2d0*reshape( &
            problem%model%coordinates,[3*size(problem%model%node_ids)])
        call omp_set_num_threads(1)
        call problem%residual(x,residual,status,serial_error)
        call require(len(serial_error) > 0, 'serial inverted cells')
        call omp_set_num_threads(4)
        call problem%residual(x,residual,status,error)
        call require(error == serial_error, 'thread-independent failure')
        call problem%tangent(x,changed,error)
        call require(error == serial_error, 'thread-independent tangent failure')
        call omp_set_num_threads(threads)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine require(condition, message)
        !! Stop the test with a diagnostic when condition is false.
        logical, intent(in) :: condition
            !! Assertion to check.
        character(*), intent(in) :: message
            !! Failure description.
        if (.not. condition) then
            print '(a)', 'FAIL: '//message
            error stop 1
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_neo_hookean()
        !! Check analytical shear and objectivity for neo-Hookean material.
        type(mooney_rivlin_material) :: material
        real(real64) :: f(3,3), rotation(3,3), stress(3,3), rotated(3,3)
        real(real64) :: c(3,3,3,3), b(3,3), g, pt, energy, rotated_energy
        logical :: retry
        character(:), allocatable :: error

        material%c10 = 2d0
        material%c01 = 0d0
        material%incompressible = .true.
        f = reshape([1d0,0d0,0d0, 0.3d0,1d0,0d0, &
            0d0,0d0,1d0],[3,3])
        call mixed_hyperelastic_response( &
            material, &
            f, &
            0d0, &
            .false., &
            stress, &
            c, &
            b, &
            g, &
            pt, &
            energy, &
            error, &
            retry &
        )
        call require(error == '', 'neo-Hookean shear: '//error)
        call require(abs(stress(1,2)-1.2d0) < 1d-12, 'neo-Hookean shear stress')
        call require(abs(energy-0.18d0) < 1d-12, 'neo-Hookean shear energy')
        call require( &
            abs(g) < 1d-12 .and. pt == 0d0, &
            'exact incompressibility' &
        )
        rotation = reshape([0d0,1d0,0d0, -1d0,0d0,0d0, &
            0d0,0d0,1d0],[3,3])
        call mixed_hyperelastic_response( &
            material, &
            matmul(rotation,f), &
            0d0, &
            .false., &
            rotated, &
            c, &
            b, &
            g, &
            pt, &
            rotated_energy, &
            error, &
            retry &
        )
        call require(error == '', 'rotated material response: '//error)
        call require( &
            maxval(abs(rotated-matmul(rotation,stress))) < 1d-12, &
            'objective material stress' &
        )
        call require( &
            abs(rotated_energy-energy) < 1d-12, &
            'objective material energy' &
        )
        material%c01 = 0.75d0
        call mixed_hyperelastic_response( &
            material, &
            f, &
            0d0, &
            .false., &
            stress, &
            c, &
            b, &
            g, &
            pt, &
            energy, &
            error, &
            retry &
        )
        call require(error == '', 'Mooney--Rivlin shear: '//error)
        call require( &
            abs(stress(1,2)-1.65d0) < 1d-12, &
            'Mooney--Rivlin analytical shear stress' &
        )
        call require( &
            abs(energy-0.2475d0) < 1d-12, &
            'Mooney--Rivlin analytical shear energy' &
        )
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_material(planar)
        !! Compare all active material derivatives to centered differences.
        logical, intent(in) :: planar
            !! True to exercise relaxed plane stress.
        type(mooney_rivlin_material) :: material
        real(real64) :: f(3,3), trial(3,3), stress(3,3), c(3,3,3,3), b(3,3)
        real(real64) :: sp(3,3), sm(3,3), cp(3,3,3,3), bp(3,3)
        real(real64) :: constraint, pt, energy, gp, gm, pp, pm, ep, em
        real(real64) :: h, pressure, scale, difference
        integer :: i, j, last
        logical :: retry
        character(:), allocatable :: error

        material%c10 = 2.3d0
        material%c01 = 0.7d0
        material%bulk_modulus = 120d0
        f = reshape([1.13d0,0.03d0,0d0, 0.10d0,0.91d0,0d0, &
            0d0,0d0,1.04d0],[3,3])
        pressure = 0.25d0
        call mixed_hyperelastic_response( &
            material, &
            f, &
            pressure, &
            planar, &
            stress, &
            c, &
            b, &
            constraint, &
            pt, &
            energy, &
            error, &
            retry &
        )
        call require(error == '', 'material baseline: '//error)
        if (planar) call require(abs(stress(3,3)) < 1d-9, 'plane stress')
        h = 1d-6
        last = 3
        if (planar) last = 2
        do i = 1, last
            do j = 1, last
                trial = f
                trial(i,j) = trial(i,j)+h
                call mixed_hyperelastic_response( &
                    material, &
                    trial, &
                    pressure, &
                    planar, &
                    sp, &
                    cp, &
                    bp, &
                    gp, &
                    pp, &
                    ep, &
                    error, &
                    retry &
                )
                call require(error == '', 'material plus: '//error)
                trial(i,j) = trial(i,j)-2d0*h
                call mixed_hyperelastic_response( &
                    material, &
                    trial, &
                    pressure, &
                    planar, &
                    sm, &
                    cp, &
                    bp, &
                    gm, &
                    pm, &
                    em, &
                    error, &
                    retry &
                )
                call require(error == '', 'material minus: '//error)
                scale = max(1d0,maxval(abs(c(:last,:last,i,j))))
                difference = maxval(abs((sp(:last,:last)-sm(:last,:last))/ &
                    (2d0*h)-c(:last,:last,i,j)))
                call require( &
                    difference < 2d-6*scale, &
                    'material deformation tangent' &
                )
                call require( &
                    abs((gp-gm)/(2d0*h)-b(i,j)) < 2d-6, &
                    'material constraint derivative' &
                )
                call require( &
                    abs((ep-em)/(2d0*h)-stress(i,j)) < 2d-6*scale, &
                    'material energy derivative' &
                )
            end do
        end do
        call mixed_hyperelastic_response( &
            material, &
            f, &
            pressure+h, &
            planar, &
            sp, &
            cp, &
            bp, &
            gp, &
            pp, &
            ep, &
            error, &
            retry &
        )
        call require(error == '', 'pressure plus: '//error)
        call mixed_hyperelastic_response( &
            material, &
            f, &
            pressure-h, &
            planar, &
            sm, &
            cp, &
            bp, &
            gm, &
            pm, &
            em, &
            error, &
            retry &
        )
        call require(error == '', 'pressure minus: '//error)
        difference = maxval(abs((sp(:last,:last)-sm(:last,:last))/(2d0*h)- &
            b(:last,:last)))
        call require(difference < 2d-6, 'material pressure coupling')
        call require( &
            abs((gp-gm)/(2d0*h)-pt) < 2d-6, &
            'material pressure tangent' &
        )
        call require( &
            abs((ep-em)/(2d0*h)-constraint) < 2d-6, &
            'material pressure energy derivative' &
        )
    end subroutine
! ------------------------------------------------------------------------------
    subroutine make_mesh(kind, model)
        !! Construct an undistorted single-cell quadratic mesh.
        integer, intent(in) :: kind
            !! Supported quadratic cell type.
        type(mesh), intent(out) :: model
            !! Mesh in reference-element coordinates.
        class(reference_element), allocatable :: element
        real(real64), allocatable :: points(:,:)
        integer :: i, n, d
        character(:), allocatable :: error

        call create_element(kind,element,error)
        call require(error == '', 'create test element: '//error)
        call element%reference_nodes(points)
        n = size(points,2)
        d = size(points,1)
        allocate(model%coordinates(3,n),model%node_ids(n))
        allocate(model%cell_ids(1),model%cell_types(1),model%offsets(2))
        allocate(model%connectivity(n))
        model%coordinates = 0d0
        model%coordinates(:d,:) = points
        do i = 1, n
            model%node_ids(i) = int(i,int64)
            model%connectivity(i) = i
        end do
        model%cell_ids = 1_int64
        model%cell_types = kind
        model%offsets = [1,n+1]
    end subroutine
! ------------------------------------------------------------------------------
    subroutine setup_problem(kind, formulation, exact, problem, x)
        !! Construct a mixed problem with a small nonuniform trial state.
        integer, intent(in) :: kind
            !! Quadratic volume cell type.
        integer, intent(in) :: formulation
            !! Plane strain or plane stress for planar cells.
        logical, intent(in) :: exact
            !! True for exact incompressibility.
        type(mixed_hyperelastic_problem), intent(out) :: problem
            !! Initialized problem data.
        real(real64), allocatable, intent(out), dimension(:) :: x
            !! Full mixed trial state.
        integer, allocatable :: pdofs(:)
        integer :: n, i, d
        character(:), allocatable :: error

        call make_mesh(kind,problem%model)
        d = 2
        if (kind == cell_tetrahedron10) d = 3
        problem%dimension = d
        problem%formulation = formulation
        problem%pressure_scale = 6d0
        allocate(problem%materials(1))
        problem%materials(1)%c10 = 2d0
        problem%materials(1)%c01 = 0.8d0
        problem%materials(1)%bulk_modulus = 120d0
        problem%materials(1)%incompressible = exact
        call mixed_hyperelastic_dofs(problem%model,d,pdofs,n,error)
        call require(error == '', 'mixed DOF map: '//error)
        allocate(x(n))
        x = 0d0
        do i = 1, size(problem%model%node_ids)
            x(d*(i-1)+1) = 0.07d0*problem%model%coordinates(1,i) + &
                0.03d0*problem%model%coordinates(2,i)
            x(d*(i-1)+2) = -0.02d0*problem%model%coordinates(2,i)
            if (d == 3) x(d*(i-1)+3) = &
                0.01d0*problem%model%coordinates(3,i)
            if (pdofs(i) > 0) x(pdofs(i)) = 0.03d0 + &
                0.01d0*problem%model%coordinates(1,i)
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_element(kind, formulation, exact)
        !! Compare the assembled Jacobian with residual differences.
        integer, intent(in) :: kind
            !! Quadratic volume cell type.
        integer, intent(in) :: formulation
            !! Plane strain or plane stress for planar cells.
        logical, intent(in) :: exact
            !! True for exact incompressibility.
        type(mixed_hyperelastic_problem) :: problem
        type(csr_matrix) :: matrix, unused
        real(real64), allocatable :: x(:), xp(:), residual(:), plus(:), minus(:)
        real(real64), allocatable :: dense(:,:)
        real(real64) :: h, scale
        integer :: i
        logical :: retry
        character(:), allocatable :: error

        call setup_problem(kind,formulation,exact,problem,x)
        call assemble_mixed_hyperelastic(problem,x,matrix,residual,error,retry)
        call require(error == '', 'mixed assembly: '//error)
        dense = csr_to_dense(matrix)
        call require( &
            maxval(abs(dense-transpose(dense))) < 1d-9, &
            'mixed tangent symmetry' &
        )
        h = 1d-6
        do i = 1, size(x)
            xp = x
            xp(i) = xp(i)+h
            call assemble_mixed_hyperelastic( &
                problem, &
                xp, &
                unused, &
                plus, &
                error, &
                retry, &
                .true. &
            )
            call require(error == '', 'mixed plus: '//error)
            xp(i) = xp(i)-2d0*h
            call assemble_mixed_hyperelastic( &
                problem, &
                xp, &
                unused, &
                minus, &
                error, &
                retry, &
                .true. &
            )
            call require(error == '', 'mixed minus: '//error)
            scale = max(1d0,maxval(abs(dense(:,i))))
            call require( &
                maxval(abs((plus-minus)/(2d0*h)-dense(:,i))) < 4d-6*scale, &
                'assembled mixed tangent' &
            )
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_solve(dimension, formulation, exact)
        !! Recover an affine shear state from equivalent dead nodal forces.
        integer, intent(in) :: dimension
            !! Spatial dimension.
        integer, intent(in) :: formulation
            !! Planar formulation.
        logical, intent(in) :: exact
            !! True for exact incompressibility.
        type(mixed_hyperelastic_problem) :: problem
        type(csr_matrix) :: matrix
        type(constraint_manager) :: constraints
        type(csr_gmres_solver) :: linear
        type(newton_solver) :: newton
        type(nonlinear_solver_info) :: info
        integer, allocatable :: pdofs(:), fixed(:), row_ptr(:), masters(:)
        real(real64), allocatable :: expected(:), x(:), residual(:), offsets(:)
        real(real64), allocatable :: weights(:)
        real(real64) :: f(3,3), stress(3,3), c(3,3,3,3), b(3,3), g, pt, e, p
        integer :: n, i, iteration, kind
        logical :: retry
        character(:), allocatable :: error

        kind = cell_triangle6
        if (dimension == 3) kind = cell_tetrahedron10
        call setup_problem(kind,formulation,exact,problem,x)
        call mixed_hyperelastic_dofs(problem%model,dimension,pdofs,n,error)
        call require(error == '', 'solve DOF map: '//error)
        expected = 0d0*x
        do i = 1, size(problem%model%node_ids)
            expected(dimension*(i-1)+1) = &
                0.12d0*problem%model%coordinates(2,i)
        end do
        p = 0d0
        if (dimension == 3 .and. exact) p = 0.4d0
        if (dimension == 2 .and. formulation == plane_stress) then
            f = reshape([1d0,0d0,0d0, 0.12d0,1d0,0d0, &
                0d0,0d0,1d0],[3,3])
            do iteration = 1, 30
                call mixed_hyperelastic_response( &
                    problem%materials(1), &
                    f, &
                    p, &
                    .true., &
                    stress, &
                    c, &
                    b, &
                    g, &
                    pt, &
                    e, &
                    error, &
                    retry &
                )
                call require(error == '', 'solve plane stress: '//error)
                if (abs(g) < 1d-12) exit
                p = p-g/pt
            end do
            call require(iteration <= 30, 'plane stress pressure equilibrium')
        end if
        do i = 1, size(pdofs)
            if (pdofs(i) > 0) expected(pdofs(i)) = p/problem%pressure_scale
        end do
        call assemble_mixed_hyperelastic( &
            problem, &
            expected, &
            matrix, &
            residual, &
            error, &
            retry &
        )
        call require(error == '', 'target mixed equilibrium: '//error)
        call require( &
            maxval(abs(residual(dimension*size(pdofs)+1:))) < 1d-10, &
            'target volume constraint' &
        )
        problem%nodal_force = residual(:dimension*size(pdofs))
        if (dimension == 2) then
            fixed = [1,2,4]
        else
            fixed = [1,2,3,5,6,9]
        end if
        offsets = expected(fixed)
        allocate(row_ptr(size(fixed)+1),masters(0),weights(0))
        row_ptr = 1
        call constraints%initialize_relations( &
            n, &
            fixed, &
            offsets, &
            row_ptr, &
            masters, &
            weights, &
            error &
        )
        call require(error == '', 'mixed constraints: '//error)
        x = 0d0
        linear%restart = n-size(fixed)
        linear%max_matvecs = 3000
        linear%relative_tolerance = 1d-11
        newton%relative_tolerance = 1d-10
        newton%absolute_tolerance = 1d-11
        call newton%solve(problem,linear,constraints,x,info,error)
        call require(error == '', 'mixed Newton solve: '//error)
        call require(info%converged, 'mixed Newton convergence')
        call require(maxval(abs(x-expected)) < 2d-7, 'mixed affine solution')
        if (dimension == 3 .and. exact) then
            problem%materials(1)%incompressible = .false.
            problem%materials(1)%bulk_modulus = 1d7
            x = 0d0
            call newton%solve(problem,linear,constraints,x,info,error)
            call require(error == '', 'nearly incompressible solve: '//error)
            call require(info%converged, 'near-incompressible convergence')
            call require( &
                maxval(abs(x-expected)) < 2d-6, &
                'near-incompressible solution approaches the exact limit' &
            )
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_invalid()
        !! Reject invalid deformation, material data, and unsupported cells.
        type(mixed_hyperelastic_problem) :: problem
        type(csr_matrix) :: matrix
        real(real64), allocatable :: x(:), residual(:)
        integer, allocatable :: pdofs(:)
        integer :: i, n
        logical :: retry
        character(:), allocatable :: error

        call setup_problem(cell_triangle6,plane_strain,.false.,problem,x)
        do i = 1, size(problem%model%node_ids)
            x(2*i-1) = -2d0*problem%model%coordinates(1,i)
            x(2*i) = 0d0
        end do
        call assemble_mixed_hyperelastic(problem,x,matrix,residual,error,retry)
        call require( &
            len(error) > 0 .and. retry .and. .not. allocated(residual), &
            'inverted deformation is retryable' &
        )
        x = 0d0
        problem%materials(1)%bulk_modulus = -1d0
        call assemble_mixed_hyperelastic(problem,x,matrix,residual,error,retry)
        call require(len(error) > 0 .and. .not. retry, 'invalid bulk modulus')
        problem%materials(1)%bulk_modulus = 100d0
        problem%pressure_scale = 1d-300
        call assemble_mixed_hyperelastic(problem,x,matrix,residual,error,retry)
        call require(len(error) > 0 .and. .not. retry, 'invalid pressure scale')
        problem%model%cell_types(1) = cell_quadrilateral9
        call mixed_hyperelastic_dofs(problem%model,2,pdofs,n,error)
        call require( &
            len(error) > 0 .and. .not. allocated(pdofs), &
            'invalid mesh is rejected' &
        )
        call make_patch(cell_triangle6,2,problem%model)
        problem%model%connectivity(10) = 8
        call mixed_hyperelastic_dofs(problem%model,2,pdofs,n,error)
        call require( &
            index(error,'edge') > 0 .and. .not. allocated(pdofs), &
            'nonconforming quadratic edge is rejected' &
        )
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_stability(kind)
        !! Check discrete pressure stability on two refined structured meshes.
        integer, intent(in) :: kind
            !! Quadratic cell type defining the mesh family.
        type(mixed_hyperelastic_problem) :: problem
        type(csr_matrix) :: matrix
        integer, allocatable :: pdofs(:), free(:)
        real(real64), allocatable :: x(:), residual(:), dense(:,:), a(:,:)
        real(real64), allocatable :: b(:,:), rhs(:,:), mass(:,:), modes(:,:)
        real(real64), allocatable :: schur(:,:), norm_mass(:,:), weights(:)
        real(real64), allocatable :: eigenvalues(:), work(:)
        real(real64) :: beta(2), tolerance
        integer :: level, subdivisions, n, nu, np, nf, i, j, node, component
        integer :: info, lwork, dimension
        logical :: retry, interior
        character(:), allocatable :: error

        dimension = 2
        if (kind == cell_tetrahedron10) dimension = 3
        do level = 1, 2
            subdivisions = level+1
            call make_patch(kind,subdivisions,problem%model)
            problem%dimension = dimension
            problem%formulation = plane_strain
            if (allocated(problem%materials)) deallocate(problem%materials)
            allocate(problem%materials(1))
            problem%materials(1)%c10 = 0.5d0
            problem%materials(1)%bulk_modulus = 100d0
            problem%materials(1)%incompressible = .true.
            call mixed_hyperelastic_dofs(problem%model,dimension,pdofs,n,error)
            call require(error == '', 'stability DOF map: '//error)
            nu = dimension*size(problem%model%node_ids)
            np = n-nu
            allocate(x(n),free(nu))
            x = 0d0
            nf = 0
            do node = 1, size(problem%model%node_ids)
                interior = all(problem%model%coordinates(:dimension,node) > &
                    1d-12) .and. all( &
                    problem%model%coordinates(:dimension,node) < 1d0-1d-12)
                if (.not. interior) cycle
                do component = 1, dimension
                    nf = nf+1
                    free(nf) = dimension*(node-1)+component
                end do
            end do
            call require(nf >= np-1, 'stability mesh has enough free DOFs')
            call assemble_mixed_hyperelastic( &
                problem, &
                x, &
                matrix, &
                residual, &
                error, &
                retry &
            )
            call require(error == '', 'incompressible patch assembly: '//error)
            dense = csr_to_dense(matrix)
            a = dense(free(:nf),free(:nf))
            b = dense(nu+1:n,free(:nf))
            tolerance = max(1d-12,1d-10*maxval(abs(b)))
            call require( &
                maxval(abs(sum(b,dim=1))) < tolerance, &
                'constant pressure is the only expected gauge mode' &
            )
            problem%materials(1)%incompressible = .false.
            call assemble_mixed_hyperelastic( &
                problem, &
                x, &
                matrix, &
                residual, &
                error, &
                retry &
            )
            call require(error == '', 'compressible patch assembly: '//error)
            dense = csr_to_dense(matrix)
            mass = -100d0*dense(nu+1:n,nu+1:n)
            rhs = transpose(b)
            call dposv('U',nf,np,a,nf,rhs,nf,info)
            call require(info == 0, 'positive displacement block')
            schur = matmul(b,rhs)
            allocate(modes(np,np-1),weights(np))
            weights = sum(mass,dim=2)
            do i = 1, np-1
                modes(:,i) = -weights(i)/sum(weights)
                modes(i,i) = modes(i,i)+1d0
            end do
            norm_mass = matmul(transpose(modes),matmul(mass,modes))
            schur = matmul(transpose(modes),matmul(schur,modes))
            allocate(eigenvalues(np-1))
            lwork = max(1,3*(np-1)-1)
            allocate(work(lwork))
            call dsygv( &
                1, &
                'N', &
                'U', &
                np-1, &
                schur, &
                np-1, &
                norm_mass, &
                np-1, &
                eigenvalues, &
                work, &
                lwork, &
                info &
            )
            call require(info == 0, 'mixed stability eigenproblem')
            beta(level) = sqrt(max(0d0,eigenvalues(1)))
            call require( &
                beta(level) > 0.01d0, &
                'no spurious pressure mode on the structured patch' &
            )
            deallocate(x,free,modes,weights,eigenvalues,work)
        end do
        call require( &
            beta(2) > 0.4d0*beta(1), &
            'pressure stability persists under mesh refinement' &
        )
    end subroutine
! ------------------------------------------------------------------------------
    subroutine make_patch(kind, subdivisions, model)
        !! Build a conforming T6, Q9 or T10 unit-domain mesh.
        integer, intent(in) :: kind
            !! Quadratic cell type.
        integer, intent(in) :: subdivisions
            !! Number of cells per coordinate direction before tetrahedralizing.
        type(mesh), intent(out) :: model
            !! Quadratic mesh on the unit square or cube.
        integer, parameter :: tetra(4,6) = reshape([ &
            1,2,3,7, 1,3,4,7, 1,4,8,7, &
            1,8,5,7, 1,5,6,7, 1,6,2,7],[4,6])
        integer, parameter :: edges(2,6) = reshape([ &
            1,2, 2,3, 3,1, 1,4, 2,4, 3,4],[2,6])
        integer, allocatable :: edge_node(:,:)
        real(real64), allocatable :: coordinates(:,:)
        integer :: width, cells, ncorners, maximum, n, cell, i, j, k, t, e
        integer :: base, corners(8), nodes(10), a, b, gid, per_cell

        if (kind == cell_triangle6 .or. kind == cell_quadrilateral9) then
            width = 2*subdivisions+1
            n = width*width
            cells = subdivisions*subdivisions
            per_cell = 9
            if (kind == cell_triangle6) then
                cells = 2*cells
                per_cell = 6
            end if
            allocate(model%coordinates(3,n),model%node_ids(n))
            allocate(model%cell_ids(cells),model%cell_types(cells))
            allocate(model%offsets(cells+1), &
                model%connectivity(per_cell*cells))
            model%coordinates = 0d0
            do j = 0, width-1
                do i = 0, width-1
                    gid = 1+i+width*j
                    model%coordinates(1,gid) = &
                        real(i,real64)/real(width-1,real64)
                    model%coordinates(2,gid) = &
                        real(j,real64)/real(width-1,real64)
                    model%node_ids(gid) = int(gid,int64)
                end do
            end do
            cell = 0
            do j = 0, subdivisions-1
                do i = 0, subdivisions-1
                    base = 1+2*i+2*width*j
                    cell = cell+1
                    if (kind == cell_quadrilateral9) then
                        model%connectivity(9*(cell-1)+1:9*cell) = [ &
                            base,base+2,base+2+2*width,base+2*width, &
                            base+1,base+2+width,base+1+2*width,base+width, &
                            base+1+width]
                    else
                        model%connectivity(6*(cell-1)+1:6*cell) = [ &
                            base,base+2,base+2+2*width,base+1, &
                            base+2+width,base+1+width]
                        cell = cell+1
                        model%connectivity(6*(cell-1)+1:6*cell) = [ &
                            base,base+2+2*width,base+2*width,base+1+width, &
                            base+1+2*width,base+width]
                    end if
                end do
            end do
            model%cell_types = kind
            do cell = 1, cells+1
                model%offsets(cell) = 1+per_cell*(cell-1)
            end do
        else
            width = subdivisions+1
            ncorners = width**3
            cells = 6*subdivisions**3
            maximum = ncorners+6*cells
            allocate(coordinates(3,maximum),edge_node(ncorners,ncorners))
            allocate(model%cell_ids(cells),model%cell_types(cells))
            allocate(model%offsets(cells+1),model%connectivity(10*cells))
            coordinates = 0d0
            edge_node = 0
            do k = 0, subdivisions
                do j = 0, subdivisions
                    do i = 0, subdivisions
                        gid = 1+i+width*j+width*width*k
                        coordinates(:,gid) = real([i,j,k],real64) / &
                            real(subdivisions,real64)
                    end do
                end do
            end do
            n = ncorners
            cell = 0
            do k = 0, subdivisions-1
                do j = 0, subdivisions-1
                    do i = 0, subdivisions-1
                        base = 1+i+width*j+width*width*k
                        corners = [base,base+1,base+1+width,base+width, &
                            base+width*width,base+1+width*width, &
                            base+1+width+width*width,base+width+width*width]
                        do t = 1, 6
                            cell = cell+1
                            nodes(:4) = corners(tetra(:,t))
                            do e = 1, 6
                                a = min(nodes(edges(1,e)),nodes(edges(2,e)))
                                b = max(nodes(edges(1,e)),nodes(edges(2,e)))
                                if (edge_node(a,b) == 0) then
                                    n = n+1
                                    edge_node(a,b) = n
                                    coordinates(:,n) = &
                                        (coordinates(:,a)+coordinates(:,b))/2d0
                                end if
                                nodes(4+e) = edge_node(a,b)
                            end do
                            model%connectivity(10*(cell-1)+1:10*cell) = nodes
                        end do
                    end do
                end do
            end do
            allocate(model%coordinates(3,n),model%node_ids(n))
            model%coordinates = coordinates(:,:n)
            do i = 1, n
                model%node_ids(i) = int(i,int64)
            end do
            model%cell_types = cell_tetrahedron10
            do cell = 1, cells+1
                model%offsets(cell) = 1+10*(cell-1)
            end do
        end if
        do cell = 1, cells
            model%cell_ids(cell) = int(cell,int64)
        end do
    end subroutine
end program
