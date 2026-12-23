! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program quadrupole_lens
    !! Three-dimensional electrostatic quadrupole in air, in SI units.
    !! The STEP geometry and Gmsh coordinates are in millimetres. Opposite
    !! electrodes 1 and 3 are at +100 V; 2 and 4 are at -100 V. The outer
    !! air-box boundary has zero normal electric displacement.
    use iso_fortran_env, only : real64, int64
    use fem_kernel, only : gmsh_reader, cell_tetrahedron10, &
        constraint_manager, csr_gmres_solver, iterative_solver_info
    use fem_physics, only : electrostatic_problem, &
        electrostatic_field_report, constant_diffusion_data
    use fem_application, only : solve_electrostatics, write_electrostatic_vtu
    implicit none
    ! Absolute permittivity is vacuum permittivity times air's assumed
    ! relative permittivity. Potentials are indexed by electrode number.
    real(real64), parameter :: air_permittivity = 8.8541878128d-12*1.0006d0
    real(real64), parameter :: voltages(4) = [100d0,-100d0,100d0,-100d0]
    ! The problem owns the mesh and material data. Constraints prescribe
    ! selected nodal potentials; the solver handles the remaining unknowns.
    type(electrostatic_problem) :: problem
    type(gmsh_reader) :: reader
    type(constraint_manager) :: constraints
    type(csr_gmres_solver) :: solver
    type(iterative_solver_info) :: info
    type(electrostatic_field_report) :: report
    ! These arrays are indexed by mesh node position, not Gmsh node ID.
    logical, allocatable :: fixed(:)
    real(real64), allocatable :: prescribed(:), potential(:)
    integer, allocatable :: dofs(:), row_ptr(:)
    integer :: i, j, k, cell, group, matches, n, status
    character(1024) :: mesh_path, output_path
    character(:), allocatable :: error

    ! Accept explicit paths so the executable can run from any directory.
    ! Quote paths containing spaces at the command line.
    if (command_argument_count() < 1 .or. command_argument_count() > 2) &
        error stop 'Usage: quadrupole_lens <mesh> [output.vtu]'
    call get_command_argument(1,mesh_path,status=status)
    if (status /= 0 .or. len_trim(mesh_path) == 0) &
        error stop 'Invalid mesh path'
    output_path = 'quadrupole_lens.vtu'
    if (command_argument_count() == 2) then
        call get_command_argument(2,output_path,status=status)
        if (status /= 0 .or. len_trim(output_path) == 0) &
            error stop 'Invalid output path'
    end if

    write(*,'(a)') 'Reading quadrupole mesh...'
    call reader%read(trim(mesh_path),problem%model,error)
    call check(error)
    ! The supplied air volume consists of ten-node tetrahedra. Lower
    ! dimensional cells also occur in the mesh to identify its boundaries.
    if (count(problem%model%cell_types == cell_tetrahedron10) == 0) &
        error stop 'Mesh contains no quadratic tetrahedra'
    ! Convert the CAD model's millimetres to metres before assembly. This
    ! ensures reported electric field and displacement use SI units.
    problem%model%coordinates = 1d-3*problem%model%coordinates
    n = size(problem%model%node_ids)
    allocate(fixed(n),prescribed(n))
    fixed = .false.
    prescribed = 0d0

    ! Gmsh physical surfaces 25-28 identify electrodes 1-4. Their stored
    ! cell indices refer to mesh positions, and each cell's connectivity
    ! contains node positions. Mark every node, including midside nodes,
    ! so the entire quadratic electrode surface has the specified potential.
    if (.not. allocated(problem%model%physical_groups)) &
        error stop 'Mesh has no physical groups'
    do i = 1, 4
        group = 0
        matches = 0
        do j = 1, size(problem%model%physical_groups)
            if (problem%model%physical_groups(j)%dimension /= 2) cycle
            if (problem%model%physical_groups(j)%tag /= int(24+i,int64)) cycle
            group = j
            matches = matches+1
        end do
        if (matches /= 1) &
            error stop 'Electrode physical group missing or ambiguous'
        if (size(problem%model%physical_groups(group)%cell_indices) == 0) &
            error stop 'Electrode physical group is empty'
        do j = 1, size(problem%model%physical_groups(group)%cell_indices)
            cell = problem%model%physical_groups(group)%cell_indices(j)
            do k = problem%model%offsets(cell),problem%model%offsets(cell+1)-1
                status = problem%model%connectivity(k)
                ! Repeated nodes within one electrode are expected. Nodes
                ! shared by electrodes at different voltages are not valid.
                if (fixed(status) .and. prescribed(status) /= voltages(i)) &
                    error stop 'Electrode groups overlap at different voltages'
                fixed(status) = .true.
                prescribed(status) = voltages(i)
            end do
        end do
    end do

    ! A scalar potential has one DOF per node. Each relation below fixes a
    ! DOF to its voltage and has no master DOFs: all row pointers are 1.
    ! Unconstrained exterior faces receive the natural zero-flux condition.
    dofs = pack([(i,i=1,n)],fixed)
    allocate(row_ptr(size(dofs)+1),source=1)
    call constraints%initialize_relations(n,dofs,pack(prescribed,fixed), &
        row_ptr,[integer ::],[real(real64) ::],error)
    call check(error)

    ! Solve -div(epsilon*grad(potential)) = charge density. Air is modeled
    ! as a homogeneous linear dielectric with no free volume charge.
    problem%field_name = 'potential'
    allocate(problem%permittivity, &
        source=constant_diffusion_data(air_permittivity))
    allocate(problem%charge_density,source=constant_diffusion_data(0d0))
    ! Restarted GMRES with ILUT preconditioning solves the sparse reduced
    ! system; its relative tolerance controls the linear algebra residual.
    solver%use_ilut = .true.
    solver%relative_tolerance = 1d-9
    solver%max_matvecs = 10000
    write(*,'(a,i0,a,i0)') 'Solving ',n,' nodes; fixed nodes: ',size(dofs)
    call solve_electrostatics(problem,constraints,solver,0d0,potential, &
        report,info,error)
    call check(error)
    ! Verify solver convergence and that expansion retained the prescribed
    ! electrode values. This does not establish mesh convergence.
    if (.not. info%converged) error stop 'Electrostatic solve did not converge'
    if (maxval(abs(potential(dofs)-pack(prescribed,fixed))) > 1d-10) &
        error stop 'Electrode potentials do not match prescribed values'
    write(*,'(a,i0,a,es12.4)') 'GMRES products: ',info%matvecs, &
        ', residual: ',info%residual_norm
    ! The writer exports potential plus cell- and node-averaged electric
    ! field and electric displacement, suitable for opening in ParaView.
    write(*,'(a)') 'Writing ParaView output...'
    call write_electrostatic_vtu(trim(output_path),problem%model,potential, &
        report,error)
    call check(error)
    write(*,'(a,a)') 'Wrote ',trim(output_path)
contains
! ------------------------------------------------------------------------------
    subroutine check(message)
        !! Stop with the reported diagnostic if an operation fails.
        character(*), intent(in) :: message
            !! Empty on success, otherwise a diagnostic.

        if (len(message) /= 0) error stop message
    end subroutine
end program
