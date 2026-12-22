! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! EXAMPLE: LARGE DEFORMATION OF A RUBBER BELLOWS
!
! This file has two parts:
!
!   1. Module bellows_pardiso connects the Intel oneMKL PARDISO direct solver
!      to this library. New users can skip it at first and treat it as a
!      black box that solves A*x = b.
!   2. Program bellows is the analysis itself. Start reading there.
!
! Run it from the repository root with
!
!   bellows examples/hyperelasticity/Bellows.msh
!
! and open the resulting Bellows.vtu in ParaView.
!
module bellows_pardiso
    !! Threaded oneMKL PARDISO backend for symmetric indefinite systems.
    !!
    !! WHY A DIRECT SOLVER? Rubber is nearly incompressible, so the analysis
    !! solves for pressure as well as displacement. The resulting matrix
    !! ("saddle-point" matrix) has both positive and negative eigenvalues.
    !! Conjugate gradients cannot be used on it, and the incomplete
    !! factorizations that normally precondition GMRES are unreliable for it.
    !! A complete LDL^T factorization costs more memory but does not have to
    !! converge, which leaves only the Newton iteration to worry about.
    !!
    !! HOW IT CONNECTS TO THE LIBRARY. The Newton solver accepts any type that
    !! extends linear_system_solver and supplies a SOLVE procedure. Follow the
    !! same pattern to use a different linear solver in your own program.
    !!
    !! The number of threads is set by the environment variable
    !! MKL_NUM_THREADS, and defaults to one thread per physical core.
    use iso_c_binding, only : c_ptr, c_null_ptr, c_int, c_double
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix, matmul, size
    use fem_kernel, only : linear_system_solver, iterative_solver_info
    implicit none
    private
    public :: pardiso_workspace
    public :: pardiso_indefinite_solver

    type :: pardiso_workspace
        !! Data that PARDISO keeps between solves, plus diagnostics.
        !!
        !! A direct solution has two stages. The ANALYSIS looks only at where
        !! the nonzeros are and finds an equation order that limits fill-in.
        !! The FACTORIZATION uses the actual numbers. Newton iterations change
        !! the numbers but not the nonzero locations, so the analysis can be
        !! done once and kept here.
        type(c_ptr) :: handle(64) = c_null_ptr
            !! Internal PARDISO memory addresses, which must not be modified.
        integer(c_int) :: order = 0
            !! Order of the analyzed matrix, or zero before the first analysis.
        integer(c_int), allocatable, dimension(:) :: ia
            !! Row pointers of the analyzed matrix.
        integer(c_int), allocatable, dimension(:) :: ja
            !! Column indices of the analyzed matrix.
        integer :: analyses = 0
            !! Number of analyses performed.
        integer :: solves = 0
            !! Number of successful solutions.
        integer :: negative_pivots = 0
            !! Negative eigenvalue count of the latest factored matrix.
        real(real64) :: seconds = 0d0
            !! Total wall-clock time spent in the solver.
    contains
        procedure :: release => release_pardiso
    end type

    type, extends(linear_system_solver) :: pardiso_indefinite_solver
        !! Direct solver that verifies the true residual of every solution.
        real(real64) :: relative_tolerance = 1d-8
            !! Largest acceptable residual norm relative to the RHS norm.
        type(pardiso_workspace), pointer :: workspace => null()
            !! Required caller-owned workspace. The library passes the solver
            !! as read-only data, so anything that changes from one solve to
            !! the next is reached through this pointer.
    contains
        procedure :: solve => solve_pardiso
    end type

    ! PARDISO is a C library. This interface tells the Fortran compiler exactly
    ! how to call it.
    interface
        subroutine pardiso(pt, maxfct, mnum, mtype, phase, n, a, ia, ja, &
            perm, nrhs, iparm, msglvl, b, x, error) bind(c, name='pardiso')
            !! The oneMKL LP64 PARDISO entry point.
            import :: c_ptr, c_int, c_double
            type(c_ptr), intent(inout) :: pt(64)
                !! Opaque solver handle, null before the first call.
            integer(c_int), intent(in) :: maxfct
                !! Maximum number of stored factorizations.
            integer(c_int), intent(in) :: mnum
                !! Selected factorization.
            integer(c_int), intent(in) :: mtype
                !! Matrix type; -2 is real symmetric indefinite.
            integer(c_int), intent(in) :: phase
                !! Requested solver phase.
            integer(c_int), intent(in) :: n
                !! Matrix order.
            real(c_double), intent(in) :: a(*)
                !! Upper-triangular CSR values.
            integer(c_int), intent(in) :: ia(*)
                !! One-based CSR row pointers.
            integer(c_int), intent(in) :: ja(*)
                !! One-based, increasing CSR column indices.
            integer(c_int), intent(inout) :: perm(*)
                !! Unused permutation workspace.
            integer(c_int), intent(in) :: nrhs
                !! Number of right-hand sides.
            integer(c_int), intent(inout) :: iparm(64)
                !! Solver controls and diagnostics.
            integer(c_int), intent(in) :: msglvl
                !! Zero for silent operation.
            real(c_double), intent(inout) :: b(*)
                !! Right-hand side.
            real(c_double), intent(inout) :: x(*)
                !! Solution.
            integer(c_int), intent(out) :: error
                !! Zero on success.
        end subroutine
    end interface
contains
! ------------------------------------------------------------------------------
    subroutine solve_pardiso(this, matrix, rhs, solution, info, error)
        !! Factor and solve one symmetric system. A backend failure or an
        !! inaccurate solution returns a nonempty error and no solution.
        !! The argument list is dictated by linear_system_solver.
        class(pardiso_indefinite_solver), intent(in) :: this
            !! Solver controls.
        type(csr_matrix), intent(in) :: matrix
            !! Symmetric CSR matrix storing both triangles, sorted by column.
        real(real64), intent(in), dimension(:) :: rhs
            !! Finite right-hand side.
        real(real64), allocatable, intent(out), dimension(:) :: solution
            !! Verified solution, unallocated on failure.
        type(iterative_solver_info), intent(out) :: info
            !! Convergence flag, backend status, and true residual norm.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        integer(c_int) :: iparm(64), status
        integer(c_int), allocatable, dimension(:) :: ia, ja, perm
        real(c_double), allocatable, dimension(:) :: a, b, x
        integer(int64) :: start, finish, rate
        integer :: n, i, p, used
        logical :: reused
        character(32) :: text

        call system_clock(start,rate)
        error = ''
        if (.not. associated(this%workspace)) then
            error = 'The PARDISO workspace is not associated'
            return
        end if
        n = size(matrix,1)
        if (size(matrix,2) /= n .or. size(rhs) /= n) then
            error = 'PARDISO system dimensions do not match'
            return
        end if

        ! The library stores the complete matrix, but for a symmetric matrix
        ! PARDISO wants only the diagonal and the entries above it. The first
        ! pass counts those entries and the second pass copies them. Both use
        ! compressed sparse row (CSR) storage: ia(i) is the position in A and
        ! JA of the first entry of row i, and ja(p) is the column of a(p).
        allocate(ia(n+1),perm(n),x(n))
        used = 0
        do i = 1, n
            ia(i) = used+1
            do p = matrix%row_indices(i), matrix%row_indices(i+1)-1
                if (matrix%column_indices(p) >= i) used = used+1
            end do
        end do
        ia(n+1) = used+1
        allocate(a(used),ja(used))
        used = 0
        do i = 1, n
            do p = matrix%row_indices(i), matrix%row_indices(i+1)-1
                if (matrix%column_indices(p) < i) cycle
                used = used+1
                ja(used) = matrix%column_indices(p)
                a(used) = matrix%values(p)
            end do
        end do

        perm = 0
        x = 0d0
        b = rhs
        iparm = 0
        iparm(1) = 1    ! Use the settings below instead of the defaults.
        iparm(2) = 3    ! Order the equations by threaded nested dissection.
        iparm(8) = 5    ! Allow up to 5 steps of iterative refinement.
        iparm(10) = 8   ! Perturb pivots smaller than 1e-8.
        iparm(11) = 1   ! Scale the matrix so its entries have similar sizes.
        iparm(13) = 1   ! Move large entries near the diagonal (matching).
        iparm(21) = 1   ! Bunch-Kaufman 1x1 and 2x2 pivoting.

        associate (work => this%workspace)
        ! Keep the previous analysis only if the nonzeros have not moved.
        reused = work%order == n
        if (reused) reused = size(work%ja) == used
        if (reused) reused = all(work%ia == ia) .and. all(work%ja == ja)
        do
            status = 0
            if (.not. reused) then
                call work%release()
                ! Phase 11: analysis. Matrix type -2 means real, symmetric
                ! and indefinite.
                call pardiso(work%handle,1,1,-2,11,n,a,ia,ja,perm,1,iparm,0, &
                    b,x,status)
                work%order = n
                work%ia = ia
                work%ja = ja
                work%analyses = work%analyses+1
            end if
            ! Phase 23: numerical factorization, then solution.
            if (status == 0) &
                call pardiso(work%handle,1,1,-2,23,n,a,ia,ja,perm,1,iparm,0, &
                    b,x,status)
            info%status = status
            info%converged = .false.
            if (status == 0) then
                work%negative_pivots = iparm(23)
                if (all(ieee_is_finite(x))) then
                    ! Never trust a solver blindly: measure A*x-b directly.
                    ! Using the full matrix also detects lost symmetry.
                    info%residual_norm = norm2(matmul(matrix,x)-rhs)
                    info%converged = info%residual_norm <= &
                        this%relative_tolerance*norm2(rhs)
                end if
            end if
            ! Scaling and matching are chosen during the analysis from the
            ! values at that time. If they no longer suit the matrix, analyze
            ! it again before giving up.
            if (info%converged .or. .not. reused) exit
            reused = .false.
        end do
        if (.not. info%converged) then
            write(text,'(i0)') status
            error = 'PARDISO failed or was inaccurate; status '//trim(text)
            call work%release()
            return
        end if
        call move_alloc(x,solution)
        call system_clock(finish)
        work%solves = work%solves+1
        work%seconds = work%seconds + &
            real(finish-start,real64)/real(rate,real64)
        end associate
    end subroutine
! ------------------------------------------------------------------------------
    subroutine release_pardiso(this)
        !! Free the PARDISO memory. The factors of a large 3D model can occupy
        !! gigabytes, so release them as soon as they are no longer needed.
        class(pardiso_workspace), intent(inout) :: this
            !! Workspace to empty; its diagnostics are retained.
        integer(c_int) :: iparm(64), unused(1), status
        real(c_double) :: values(1), b(1), x(1)

        if (this%order /= 0) then
            iparm = 0
            unused = 0
            values = 0d0
            b = 0d0
            x = 0d0
            ! Phase -1 releases everything and reads none of the arrays.
            call pardiso(this%handle,1,1,-2,-1,this%order,values,unused, &
                unused,unused,1,iparm,0,b,x,status)
        end if
        this%handle = c_null_ptr
        this%order = 0
        if (allocated(this%ia)) deallocate(this%ia)
        if (allocated(this%ja)) deallocate(this%ja)
    end subroutine
end module

program bellows
    !! Stretch and shear an imported rubber bellows.
    !!
    !! THE PROBLEM
    !!
    !! A rubber bellows was meshed in Gmsh with 10-node (second-order)
    !! tetrahedra. Two named surfaces, called physical groups in Gmsh, carry
    !! the boundary conditions:
    !!
    !! - surface 51 is held fixed in X, Y and Z;
    !! - surface 52 is moved by 5 mm in X, 5 mm in Y and 10 mm in Z.
    !!
    !! UNITS
    !!
    !! The library does not know about units; you must be consistent. The mesh
    !! is in mm. With forces in N, stresses are in N/mm^2 = MPa and energies
    !! are in N-mm (mJ).
    !!
    !! WHY THIS IS NOT A LINEAR ANALYSIS
    !!
    !! - The displacements are large, so equilibrium depends on the deformed
    !!   shape (geometric nonlinearity).
    !! - Rubber has no single Young's modulus. Its stress is derived from a
    !!   strain energy, here the Mooney-Rivlin model (material nonlinearity).
    !! - Rubber hardly changes volume. Ordinary displacement elements become
    !!   far too stiff in that limit, which is called volumetric locking. This
    !!   program uses "mixed" elements, which have pressure as an additional
    !!   unknown at the corner nodes and do not lock.
    !!
    !! SOLUTION STRATEGY
    !!
    !! The equations R(x) = 0 state that the internal forces balance at every
    !! node. Newton's method solves them by repeatedly solving the linear
    !! system K*dx = -R, where K is the tangent stiffness. It converges very
    !! quickly, but only from a good starting point. Therefore:
    !!
    !! 1. The motion is applied in increments, not all at once.
    !! 2. Each increment begins with a predictor that moves the whole body
    !!    along with the moving surface. Moving only the surface nodes would
    !!    turn the attached elements inside out.
    !! 3. Newton iterations with a line search then restore equilibrium.
    !! 4. If an increment fails it is repeated at half the size. If it is easy
    !!    the next one is made larger.
    !!
    !! PERFORMANCE
    !!
    !! Element calculations are shared between OpenMP threads, and the matrix
    !! structure is computed once and then reused. Set OMP_NUM_THREADS for the
    !! elements and MKL_NUM_THREADS for the linear solver. Use a Release
    !! build; a Debug build is many times slower.
    !!
    !! ADAPTING THIS PROGRAM
    !!
    !! Change the parameters below for a different material, different surface
    !! numbers or a different motion. The mesh must use second-order
    !! tetrahedra: call "SetOrder 2" in Gmsh, or choose it in the mesh options.
    use iso_fortran_env, only : real64, int64
    use omp_lib, only : omp_get_max_threads
    use linalg_sparse, only : csr_matrix, matmul
    ! The library is layered: the kernel has meshes, elements and solvers, the
    ! physics layer has governing equations, and the application layer has
    ! postprocessing tools.
    use fem_kernel, only : mesh, gmsh_reader, collect_physical_group, &
        cell_dimension, dirichlet_condition, constant_boundary_value, &
        nodal_dof_map, collect_dirichlet_dofs, constraint_manager, &
        newton_solver, nonlinear_solver_info, iterative_solver_info, &
        nonlinear_ok, reference_element, create_element, quadrature_rule, &
        create_quadrature, map_gradients_3d, nodal_field, &
        nodal_vector_field, vtu_writer, cell_tetrahedron, cell_tetrahedron10
    use fem_physics, only : mixed_hyperelastic_problem, &
        mixed_hyperelastic_dofs, mixed_hyperelastic_response
    use fem_application, only : average_quadrature_samples, &
        compute_structural_measures
    use bellows_pardiso, only : pardiso_indefinite_solver, pardiso_workspace
    implicit none

    ! ---------------------------------------------------------------- MATERIAL
    ! The Mooney-Rivlin strain energy per unit volume is
    !
    !   W = C10*(I1-3) + C01*(I2-3) + volume term
    !
    ! where I1 and I2 measure the distortion with volume change removed.
    !
    ! THESE CONSTANTS ARE ASSUMED, NOT MEASURED. They represent a generic soft
    ! rubber of about 40 Shore A. Gent's empirical relation estimates Young's
    ! modulus from hardness S:
    !
    !   E = 0.0981*(56+7.62336*S)/(0.137505*(254-2.54*S)) = 1.69 MPa
    !
    ! For an incompressible material the shear modulus is E/3 = 0.563 MPa, and
    ! for this model it is also 2*(C10+C01). The split C01 = C10/4 is a common
    ! starting point. Replace these values with a fit to test data before
    ! using the results for design.
    real(real64), parameter :: c10 = 0.2253d0
        !! First Mooney-Rivlin coefficient, MPa.
    real(real64), parameter :: c01 = 0.0563d0
        !! Second Mooney-Rivlin coefficient, MPa.
    real(real64), parameter :: bulk_modulus = 2000d0
        !! Bulk modulus, the resistance to volume change, MPa. It is about
        !! 3500 times the shear modulus (Poisson's ratio 0.49986).

    ! ----------------------------------------------------- BOUNDARY CONDITIONS
    integer(int64), parameter :: fixed_surface = 51_int64
        !! Physical surface with all translations fixed.
    integer(int64), parameter :: moving_surface = 52_int64
        !! Physical surface with prescribed translations.
    real(real64), parameter :: motion(3) = [5d0,5d0,10d0]
        !! Total translation of the moving surface, mm.

    ! ------------------------------------------------------------ LOAD STEPPING
    ! The load factor runs from 0 (undeformed) to 1 (full motion).
    real(real64), parameter :: initial_increment = 0.1d0
        !! First fraction of the total motion.
    real(real64), parameter :: largest_increment = 0.25d0
        !! Largest permitted fraction of the total motion.
    real(real64), parameter :: smallest_increment = 1d-4
        !! Fraction below which the analysis is abandoned.

    ! ---------------------------------------------------------------- VARIABLES
    ! DOF means degree of freedom: one scalar unknown. The unknown vector X
    ! holds ux, uy and uz of node 1, then of node 2, and so on. The pressures
    ! of the corner nodes follow the last displacement.
    type(mixed_hyperelastic_problem) :: problem
        !! Mesh, material and controls; evaluates R(x) and K(x).
    type(pardiso_indefinite_solver) :: linear
        !! Solves each linear system.
    type(pardiso_workspace), target :: workspace
        !! Reusable analysis and diagnostics of the linear solver.
    type(newton_solver) :: newton
        !! Solves the nonlinear equations of each increment.
    type(nonlinear_solver_info) :: info
        !! Iteration count and final residual of the latest increment.
    integer, allocatable, dimension(:) :: dofs
        !! Displacement DOFs that have a prescribed value.
    integer, allocatable, dimension(:) :: pressure_dofs
        !! Pressure DOF of each node, or zero for a mid-edge node.
    real(real64), allocatable, dimension(:) :: motions
        !! Prescribed value of each entry of DOFS at full load, mm.
    real(real64), allocatable, dimension(:) :: x
        !! Latest converged solution.
    real(real64), allocatable, dimension(:) :: trial
        !! Solution of the increment being attempted.
    real(real64), allocatable, dimension(:) :: residual
        !! Out-of-balance force at every DOF.
    real(real64) :: factor, increment, next, support(3), applied(3)
    real(real64) :: force_residual, volume_residual, seconds
    integer(int64) :: start, finish, rate
    integer :: n, nu, step, status, i, component, extension
    character(1024) :: mesh_path, output_path
    character(:), allocatable :: error

    ! ------------------------------------------------ STEP 1: COMMAND LINE
    call system_clock(start,rate)
    if (command_argument_count() < 1 .or. command_argument_count() > 2) &
        error stop 'Usage: bellows <mesh.msh> [output.vtu]'
    call get_command_argument(1,mesh_path,status=status)
    if (status /= 0 .or. len_trim(mesh_path) == 0) &
        error stop 'Invalid mesh path'
    if (command_argument_count() == 2) then
        call get_command_argument(2,output_path,status=status)
        if (status /= 0 .or. len_trim(output_path) == 0) &
            error stop 'Invalid output path'
    else
        ! By default the results are placed alongside the mesh.
        extension = index(mesh_path,'.msh',back=.true.)
        if (extension == 0) error stop 'The mesh file must end in .msh'
        output_path = mesh_path(:extension-1)//'.vtu'
    end if

    ! ------------------------------------------------ STEP 2: DEFINE THE MODEL
    ! Library routines never stop the program. They return a message that is
    ! empty on success, which CHECK tests after every call.
    write(*,'(a,i0)') 'Element assembly threads: ',omp_get_max_threads()
    write(*,'(a)') 'Reading Gmsh mesh...'
    call load_model(trim(mesh_path),problem%model,dofs,motions)
    problem%dimension = 3
    ! One material applies to the whole mesh. Allocate one entry per cell
    ! instead to give different cells different materials.
    allocate(problem%materials(1))
    problem%materials(1)%c10 = c10
    problem%materials(1)%c01 = c01
    problem%materials(1)%bulk_modulus = bulk_modulus
    ! Newton's method judges convergence by a single norm over the force and
    ! the volume equations. Measuring pressure in units of the shear modulus
    ! keeps the two sets of equations at a similar size.
    problem%pressure_scale = 2d0*(c10+c01)
    ! Number the unknowns: N in total, of which the first NU are displacements.
    call mixed_hyperelastic_dofs(problem%model,3,pressure_dofs,n,error)
    call check(error)
    nu = 3*size(problem%model%node_ids)
    write(*,'(3(a,i0))') 'Nodes: ',nu/3,', quadratic tetrahedra: ', &
        size(problem%model%cell_ids),', unknowns: ',n

    ! ------------------------------------------- STEP 3: CONFIGURE THE SOLVERS
    ! The residual is an out-of-balance force in N, so an absolute tolerance
    ! has a clear meaning: 1e-7 N is negligible beside the applied forces. A
    ! tolerance relative to the first residual is disabled (zero) because the
    ! predictor makes the size of that first residual arbitrary.
    newton%relative_tolerance = 0d0
    newton%absolute_tolerance = 1d-7
    newton%max_iterations = 20
    ! If a full Newton step increases the residual or inverts an element, the
    ! line search halves the step, up to this many times.
    newton%max_backtracks = 8
    linear%workspace => workspace

    ! ------------------------------------------------- STEP 4: APPLY THE MOTION
    ! Zero is the undeformed, stress-free state.
    allocate(x(n),source=0d0)
    factor = 0d0
    increment = initial_increment
    step = 0
    write(*,'(a)') 'Increment  Load factor  Newton iterations'// &
        '   Residual (N)   Elapsed (s)'
    do while (factor < 1d0)
        next = min(1d0,factor+increment)
        ! Do not leave a sliver for the final increment.
        if (1d0-next < 1d-6) next = 1d0
        call advance(factor,next,trial,residual,error)
        if (len(error) /= 0) then
            ! X still holds the last good solution, so simply try again with
            ! a smaller increment.
            write(*,'(a,f9.6,a)') 'Load factor ',next, &
                ' failed, reducing the increment: '//error
            increment = (next-factor)/2d0
            if (increment < smallest_increment) &
                error stop 'The load increment became too small'
            cycle
        end if
        ! Accept the increment.
        step = step+1
        x = trial
        factor = next
        call system_clock(finish)
        seconds = real(finish-start,real64)/real(rate,real64)
        write(*,'(i9,f13.6,i19,es15.3,f14.1)') &
            step,factor,info%iterations,info%residual_norm,seconds
        ! Few iterations mean that the increment was easy; try a larger one.
        if (info%iterations <= 5) &
            increment = min(largest_increment,1.5d0*increment)
    end do
    call workspace%release()

    ! -------------------------------------------------- STEP 5: REACTION FORCES
    ! At equilibrium the residual is zero at every free DOF. At a prescribed
    ! DOF it equals the external force needed to hold the node there, so
    ! summing over a surface gives the force on that surface. DOFs repeat in
    ! the order X, Y, Z, hence the modulus. The prescribed value separates the
    ! surfaces, because every component of MOTION is nonzero.
    support = 0d0
    applied = 0d0
    do i = 1, size(dofs)
        component = mod(dofs(i)-1,3)+1
        if (motions(i) == 0d0) then
            support(component) = support(component)+residual(dofs(i))
        else
            applied(component) = applied(component)+residual(dofs(i))
        end if
    end do
    ! With the reactions removed, what remains is the solution error.
    residual(dofs) = 0d0
    force_residual = norm2(residual(:nu))
    volume_residual = norm2(residual(nu+1:))*problem%pressure_scale
    ! No other loads act, so the two surface forces must cancel.
    if (maxval(abs(support+applied)) > 1d-5*maxval(abs(applied))) &
        error stop 'The solution failed the force balance check'

    ! ------------------------------------------------- STEP 6: RESULTS
    write(*,'(a)') 'Recovering stresses and writing VTU...'
    call write_results(trim(output_path))
    write(*,'(a,3es14.5)') 'Force on moving surface XYZ (N): ',applied
    write(*,'(a,3es14.5)') 'Force on fixed surface XYZ (N):  ',support
    write(*,'(a,es14.5)') 'Free-DOF force residual norm (N): ',force_residual
    write(*,'(a,es14.5)') 'Scaled volume residual norm:      ',volume_residual
    ! A useful stability check: in a stable equilibrium the mixed matrix has
    ! exactly one negative eigenvalue per pressure unknown. More than that
    ! suggests that the part has buckled.
    write(*,'(2(a,i0))') 'Negative eigenvalues: ', &
        workspace%negative_pivots,', pressure unknowns: ',n-nu
    write(*,'(2(a,i0),a,f0.1,a)') 'Direct solves: ',workspace%solves, &
        ', analyses: ',workspace%analyses,', time: ',workspace%seconds,' s'
    write(*,'(a,a)') 'Wrote ',trim(output_path)
contains
! ------------------------------------------------------------------------------
    subroutine load_model(filename, solid, dofs, motions)
        !! Read the mesh and collect the prescribed displacements. Boundary
        !! cells are discarded once the surfaces have been resolved, so that
        !! the results contain only the solid. Stops on invalid input.
        !!
        !! A Gmsh file contains the tetrahedra of the solid and also the
        !! triangles of each physical surface. The triangles are needed only
        !! to find out which nodes lie on the surfaces.
        character(*), intent(in) :: filename
            !! Gmsh mesh path.
        type(mesh), intent(out) :: solid
            !! Mesh containing every node and only the volume cells.
        integer, allocatable, intent(out), dimension(:) :: dofs
            !! Prescribed displacement DOFs.
        real(real64), allocatable, intent(out), dimension(:) :: motions
            !! Total prescribed displacement for each DOF, mm.
        type(mesh) :: model
        type(gmsh_reader) :: reader
        type(nodal_dof_map) :: map
        type(dirichlet_condition) :: conditions(6)
        integer(int64), allocatable, dimension(:) :: cells, fixed, moving
        logical, allocatable, dimension(:) :: keep
        integer :: i, cell, count_cells

        call reader%read(filename,model,error)
        call check(error)
        ! Look up the nodes on each surface. The 2 is the dimension of the
        ! group: 1 for a curve, 2 for a surface and 3 for a volume.
        call collect_physical_group( &
            model,2,cells,fixed,error,tag=fixed_surface &
        )
        call check(error)
        call collect_physical_group( &
            model,2,cells,moving,error,tag=moving_surface &
        )
        call check(error)
        ! A Dirichlet condition prescribes one displacement component on a set
        ! of nodes. Two surfaces with three components need six of them.
        do i = 1, 3
            conditions(i)%field_name = 'displacement'
            conditions(i)%component = i
            conditions(i)%target_ids = fixed
            allocate(conditions(i)%value,source=constant_boundary_value(0d0))
            conditions(i+3)%field_name = 'displacement'
            conditions(i+3)%component = i
            conditions(i+3)%target_ids = moving
            allocate(conditions(i+3)%value, &
                source=constant_boundary_value(motion(i)))
        end do
        ! Convert node numbers and components into DOF numbers and values.
        call map%initialize(model,3,error)
        call check(error)
        call collect_dirichlet_dofs( &
            model,map,'displacement',conditions,0d0,dofs,motions,error &
        )
        call check(error)

        ! Copy only the tetrahedra. The mesh lists the nodes of all cells one
        ! after another in CONNECTIVITY, and OFFSETS says where each cell
        ! begins. Every cell has 10 nodes, so the new offsets are 1, 11, 21...
        allocate(keep(size(model%cell_ids)))
        do i = 1, size(keep)
            keep(i) = cell_dimension(model%cell_types(i)) == 3
        end do
        if (.not. all(pack(model%cell_types,keep) == cell_tetrahedron10)) &
            error stop 'The solid must be meshed with quadratic tetrahedra'
        count_cells = count(keep)
        if (count_cells == 0) error stop 'The mesh has no volume cells'
        solid%coordinates = model%coordinates
        solid%node_ids = model%node_ids
        solid%cell_ids = pack(model%cell_ids,keep)
        solid%cell_types = pack(model%cell_types,keep)
        solid%offsets = [(10*i+1,i=0,count_cells)]
        allocate(solid%connectivity(10*count_cells))
        cell = 0
        do i = 1, size(keep)
            if (.not. keep(i)) cycle
            solid%connectivity(10*cell+1:10*cell+10) = &
                model%connectivity(model%offsets(i):model%offsets(i+1)-1)
            cell = cell+1
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine advance(from, to, state, forces, error)
        !! Advance the equilibrium state X from one load factor to another.
        !! X is not modified, so a failed increment can be retried.
        !!
        !! Below, subscript c denotes constrained (prescribed) DOFs and
        !! subscript f denotes free DOFs, which are the actual unknowns.
        real(real64), intent(in) :: from
            !! Load factor of the converged state X.
        real(real64), intent(in) :: to
            !! Requested load factor.
        real(real64), allocatable, intent(out), dimension(:) :: state
            !! Converged state at TO, meaningful only on success.
        real(real64), allocatable, intent(out), dimension(:) :: forces
            !! Full residual including reactions, allocated only on success.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(constraint_manager) :: constraints
        type(csr_matrix) :: tangent, reduced_tangent
        type(iterative_solver_info) :: linear_info
        real(real64), allocatable, dimension(:) :: change, load, reduced
        real(real64), allocatable, dimension(:) :: direction, free_change
        integer, allocatable, dimension(:) :: row_ptr, masters
        real(real64), allocatable, dimension(:) :: weights
        integer :: status

        ! Prescribe the surface positions at the new load factor. The
        ! constraint manager can also tie DOFs to one another; the empty
        ! MASTERS and WEIGHTS arrays state that no such ties exist here.
        allocate(row_ptr(size(dofs)+1),source=1)
        allocate(masters(0),weights(0),load(n))
        call constraints%initialize_relations( &
            n,dofs,to*motions,row_ptr,masters,weights,error &
        )
        if (len(error) /= 0) return

        ! PREDICTOR. Estimate how the body follows the surface by linearizing
        ! the equations about the last solution. The change du_c of the
        ! constrained DOFs is known, so the free DOFs satisfy
        !
        !   K_ff*du_f = -(R_f + K_fc*du_c)
        !
        ! REDUCE deletes the constrained equations, leaving K_ff, and EXPAND
        ! puts the free values back into a full-length vector.
        allocate(change(n),source=0d0)
        change(dofs) = (to-from)*motions
        call problem%residual(x,load,status,error)
        if (status /= nonlinear_ok) return
        call problem%tangent(x,tangent,error)
        if (len(error) /= 0) return
        load = -load-matmul(tangent,change)
        call constraints%reduce_vector(load,reduced,error)
        if (len(error) /= 0) return
        call constraints%reduce_matrix(tangent,reduced_tangent,error)
        if (len(error) /= 0) return
        ! Release this storage before the memory-intensive factorization.
        tangent = csr_matrix()
        call linear%solve(reduced_tangent,reduced,direction,linear_info,error)
        if (len(error) /= 0) return
        reduced_tangent = csr_matrix()
        call constraints%expand(direction,free_change,error,homogeneous=.true.)
        if (len(error) /= 0) return
        state = x+change+free_change

        ! CORRECTOR. Newton's method starts from the prediction and iterates
        ! until the residual is below the tolerance. Internally it calls
        ! problem%residual, problem%tangent and linear%solve.
        call newton%solve( &
            problem,linear,constraints,state,info,error,residual=forces &
        )
    end subroutine
! ------------------------------------------------------------------------------
    subroutine write_results(filename)
        !! Recover finite-strain fields and write them to a ParaView file.
        !!
        !! Fields are averaged from integration points to nodes, which smooths
        !! local peaks. Invariants are evaluated from the averaged tensors.
        !! Stops if recovery or output fails.
        !!
        !! IN PARAVIEW: apply the filter "Warp By Vector" with the
        !! displacement field and a scale factor of 1 to see the true deformed
        !! shape, then color it by von_mises_stress or max_stretch. The filter
        !! "Clip" shows the inside.
        !!
        !! WHAT TO LOOK FOR: stresses are concentrated at sharp corners and
        !! at the edges of the two surfaces, where peak values depend on the
        !! mesh. volume_ratio should be close to 1. Mixed elements enforce
        !! this on average over an element, so isolated points can differ by
        !! a few percent; refine the mesh if larger regions do.
        character(*), intent(in) :: filename
            !! VTU output path; an existing file is replaced.
        integer, parameter :: ncomponents = 14
        character(20), parameter :: names(12) = [character(20) :: &
            'cauchy_stress_xx','cauchy_stress_yy','cauchy_stress_zz', &
            'cauchy_stress_xy','cauchy_stress_yz','cauchy_stress_xz', &
            'von_mises_stress','max_principal_stress','mean_stress', &
            'max_stretch','volume_ratio','strain_energy']
        class(reference_element), allocatable :: element, pressure_element
        type(quadrature_rule) :: rule
        type(vtu_writer) :: writer
        type(nodal_field) :: fields(12)
        type(nodal_vector_field) :: vectors(1)
        integer(int64), allocatable, dimension(:) :: ids
        real(real64), allocatable, dimension(:) :: weights, shape, ps
        real(real64), allocatable, dimension(:) :: cell_valid, node_valid
        real(real64), allocatable, dimension(:,:) :: samples, cells, averages
        real(real64), allocatable, dimension(:,:) :: ref_grad, grad, values
        real(real64) :: f(3,3), piola(3,3), sigma(3,3), green(3,3)
        real(real64) :: moduli(3,3,3,3), coupling(3,3)
        real(real64) :: pressure, constraint, pt, energy, det, jac
        integer :: nodes(10), cell, q, p, i, a
        logical :: retry

        ! Stresses are most accurate at the integration points inside each
        ! element, so evaluate them there first. SHAPE interpolates
        ! displacement, PS interpolates pressure, and GRAD holds the
        ! derivatives of SHAPE with respect to the undeformed coordinates.
        associate (model => problem%model, material => problem%materials(1))
        call create_element(cell_tetrahedron10,element,error)
        call check(error)
        call create_element(cell_tetrahedron,pressure_element,error)
        call check(error)
        call create_quadrature( &
            cell_tetrahedron10,problem%volume_degree,rule,error &
        )
        call check(error)
        p = size(rule%weights)*size(model%cell_ids)
        allocate(ids(p),weights(p),samples(ncomponents,p))
        p = 0
        do cell = 1, size(model%cell_ids)
            nodes = model%connectivity(model%offsets(cell): &
                model%offsets(cell+1)-1)
            do q = 1, size(rule%weights)
                call element%evaluate(rule%points(:,q),shape,error,ref_grad)
                call check(error)
                call pressure_element%evaluate(rule%points(:,q),ps,error)
                call check(error)
                call map_gradients_3d( &
                    model%coordinates(:,nodes),ref_grad,grad,det,error &
                )
                call check(error)
                ! The deformation gradient F = I + du/dX contains the local
                ! stretch and rotation. It is the identity when undeformed.
                f = 0d0
                do i = 1, 3
                    f(i,i) = 1d0
                end do
                do i = 1, 10
                    do a = 1, 3
                        f(a,:) = f(a,:)+x(3*(nodes(i)-1)+a)*grad(i,:)
                    end do
                end do
                pressure = problem%pressure_scale* &
                    dot_product(ps,x(pressure_dofs(nodes(:4))))
                ! The material model returns the first Piola stress, which is
                ! force per UNDEFORMED area.
                call mixed_hyperelastic_response( &
                    material,f,pressure,.false.,piola,moduli,coupling, &
                    constraint,pt,energy,error,retry,.false. &
                )
                call check(error)
                ! JAC = det(F) is the deformed volume over the original
                ! volume. The constraint equation is JAC-1-pressure/K = 0.
                jac = constraint+1d0+pressure/material%bulk_modulus
                ! The Cauchy stress is force per DEFORMED area. It is the "true"
                ! stress and the one usually compared with test data.
                sigma = matmul(piola,transpose(f))/jac
                ! The Green-Lagrange strain E = (F^T*F-I)/2 is unaffected by
                ! rotation, unlike the small-strain formula.
                green = matmul(transpose(f),f)
                do i = 1, 3
                    green(i,i) = green(i,i)-1d0
                end do
                green = green/2d0
                ! Store the samples. WEIGHTS is the volume that each point
                ! represents. Shear strains are doubled by convention.
                p = p+1
                ids(p) = model%cell_ids(cell)
                weights(p) = det*rule%weights(q)
                samples(:6,p) = [sigma(1,1),sigma(2,2),sigma(3,3), &
                    sigma(1,2),sigma(2,3),sigma(1,3)]
                samples(7:12,p) = [green(1,1),green(2,2),green(3,3), &
                    2d0*green(1,2),2d0*green(2,3),2d0*green(1,3)]
                samples(13,p) = jac
                ! Replace the pressure terms of the mixed potential with the
                ! volumetric strain energy that they represent.
                samples(14,p) = energy-pressure*(jac-1d0) + &
                    pressure**2/material%bulk_modulus
            end do
        end do
        write(*,'(a,2f10.6)') 'Volume ratio range:           ', &
            minval(samples(13,:)),maxval(samples(13,:))
        write(*,'(a,es14.5)') 'Stored strain energy (N-mm):  ', &
            dot_product(weights,samples(14,:))
        ! Average the samples to the nodes, then compute the principal values
        ! and the von Mises stress.
        call average_quadrature_samples( &
            model,ids,weights,samples,cells,averages,cell_valid,node_valid, &
            error &
        )
        call check(error)
        call compute_structural_measures(averages(:12,:),values,error)
        call check(error)
        ! VALUES holds, for each node: 1-6 stress, 7-12 strain, 13-15 principal
        ! stress, 16-18 principal strain, and 19 von Mises stress.
        do i = 1, 12
            fields(i)%name = trim(names(i))
        end do
        do i = 1, 6
            fields(i)%values = values(i,:)
        end do
        fields(7)%values = values(19,:)
        fields(8)%values = values(13,:)
        fields(9)%values = sum(values(:3,:),dim=1)/3d0
        ! The largest Green-Lagrange strain E gives the stretch sqrt(1+2E).
        fields(10)%values = sqrt(1d0+2d0*values(16,:))
        fields(11)%values = averages(13,:)
        fields(12)%values = averages(14,:)
        vectors(1)%name = 'displacement'
        vectors(1)%values = reshape(x(:nu),[3,nu/3])
        call writer%write_with_vectors( &
            filename,model,error,fields=fields,vectors=vectors &
        )
        call check(error)
        write(*,'(a,es14.5)') 'Peak displacement (mm):       ', &
            maxval(norm2(vectors(1)%values,dim=1))
        write(*,'(a,es14.5)') 'Peak von Mises stress (MPa):  ', &
            maxval(fields(7)%values)
        write(*,'(a,es14.5)') 'Peak principal stretch:       ', &
            maxval(fields(10)%values)
        end associate
    end subroutine
! ------------------------------------------------------------------------------
    subroutine check(message)
        !! Stop the example when an API call reports an error.
        character(*), intent(in) :: message
            !! Empty on success, otherwise a diagnostic.
        if (len(message) /= 0) error stop message
    end subroutine
end program
