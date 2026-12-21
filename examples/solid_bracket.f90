! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program solid_bracket
    !! Solve a three-dimensional perforated cantilever in SI units.
    !!
    !! The Gmsh mesh has a 240 x 80 x 20 mm solid and a 24 mm diameter
    !! hole through its thickness. Its "clamp" and "load" physical groups
    !! identify opposite end faces. All displacements vanish at the clamp;
    !! the other end carries a uniform downward traction.
    !!
    !! The model is linear elastic and assumes small strains and rotations.
    !! The program imports the mesh, assembles and solves K*u=f, checks
    !! equilibrium, recovers stress, and writes a ParaView-readable VTU.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix, matmul
    use fem_kernel, only : mesh, gmsh_reader, collect_physical_group, &
        cell_tetrahedron10, dirichlet_condition, neumann_condition, &
        constant_boundary_value, nodal_dof_map, collect_dirichlet_dofs, &
        apply_dirichlet_dofs, csr_gmres_solver, iterative_solver_info
    use fem_physics, only : isotropic_elastic_material, &
        assemble_elasticity_3d, structural_field_report, recover_solid_fields
    use fem_application, only : write_structural_fields_vtu
    implicit none
    type(mesh) :: model
    type(gmsh_reader) :: reader
    type(isotropic_elastic_material) :: material(1)
    type(dirichlet_condition) :: prescribed, fixed(3)
    type(neumann_condition) :: load, traction(1)
    type(nodal_dof_map) :: map
    type(csr_matrix) :: stiffness, constrained
    type(csr_gmres_solver) :: solver
    type(iterative_solver_info) :: info
    type(structural_field_report) :: report
    integer(int64), allocatable, dimension(:) :: cells, nodes, load_nodes
    integer, allocatable, dimension(:) :: dofs
    real(real64), allocatable, dimension(:) :: rhs, b, values, u, residual
    real(real64) :: applied(3), reaction(3), free_residual, tip_deflection
    real(real64), parameter :: total_load = 1600d0
    integer :: i, j, status
    character(1024) :: mesh_path, output_path
    character(:), allocatable :: error

    ! The mesh is an explicit input so the example can be run from any
    ! working directory. An optional second argument selects the VTU path.
    if (command_argument_count() < 1 .or. command_argument_count() > 2) &
        error stop 'Usage: solid_bracket <mesh.msh> [output.vtu]'
    call get_command_argument(1,mesh_path,status=status)
    if (status /= 0 .or. len_trim(mesh_path) == 0) &
        error stop 'Invalid mesh path'
    output_path = 'solid_bracket.vtu'
    if (command_argument_count() == 2) then
        call get_command_argument(2,output_path,status=status)
        if (status /= 0 .or. len_trim(output_path) == 0) &
            error stop 'Invalid output path'
    end if
    write(*,'(a)') 'Reading bracket mesh...'
    call reader%read(trim(mesh_path),model,error)
    call check(error)

    ! Use an isotropic aluminum-like material. With metres and newtons,
    ! Young's modulus and traction are both specified in pascals.
    material(1)%young = 70d9
    material(1)%poisson = 0.33d0

    ! Gmsh physical groups identify regions independently of mesh numbering.
    ! collect_physical_group returns external IDs, not array positions:
    ! surface cell IDs identify traction faces; node IDs identify supports.
    call collect_physical_group(model,2,cells,nodes,error,name='clamp')
    call check(error)
    if (size(nodes) == 0) error stop 'Clamp group has no nodes'
    prescribed%field_name = 'displacement'
    prescribed%target_ids = nodes
    prescribed%value = constant_boundary_value(0d0)
    do i = 1, 3
        ! Fix ux, uy and uz at every node of the x=0 face. This represents
        ! an ideal built-in support and removes all rigid-body motion.
        prescribed%component = i
        fixed(i) = prescribed
    end do
    call collect_physical_group(model,2,cells,load_nodes,error,name='load')
    call check(error)
    if (size(cells) == 0 .or. size(load_nodes) == 0) &
        error stop 'Load group has no faces or nodes'
    ! A Cartesian traction is force per unit area, not a nodal force.
    ! The loaded end has area 0.08*0.02 m^2, so -1 MPa integrates to
    ! -1600 N in Y. Quadratic surface shape functions distribute the force
    ! consistently to the face nodes during assembly.
    load%field_name = 'displacement'
    load%component = 2
    load%target_ids = cells
    load%flux = constant_boundary_value(-1d6)
    traction(1) = load

    ! Assemble the original, unconstrained system. There is no body force;
    ! the only external load is the surface traction. Retaining stiffness
    ! and rhs lets us compute reactions after the constrained solve.
    write(*,'(a)') 'Assembling 3D elasticity...'
    call assemble_elasticity_3d( &
        model, material, [0d0,0d0,0d0], 'displacement', 0d0, stiffness, &
        rhs, error, traction=traction &
    )
    call check(error)
    applied = [sum(rhs(1::3)),sum(rhs(2::3)),sum(rhs(3::3))]
    if (maxval(abs(applied-[0d0,-total_load,0d0])) > 1d-8*total_load) &
        error stop 'Integrated traction does not match the specified load'
    ! Each node has three interleaved displacement DOFs, ordered ux,uy,uz.
    ! Translate physical node IDs to global DOFs, then apply the prescribed
    ! zero values to a separate matrix and RHS.
    call map%initialize(model,3,error)
    call check(error)
    call collect_dirichlet_dofs( &
        model,map,'displacement',fixed,0d0,dofs,values,error &
    )
    call check(error)
    call apply_dirichlet_dofs(stiffness,rhs,dofs,values,constrained,b,error)
    call check(error)
    ! The assembled system is sparse. Restarted GMRES with an ILUT
    ! preconditioner solves the constrained system; its diagnostics report
    ! convergence rather than assuming that a returned vector is valid.
    solver%use_ilut = .true.
    solver%relative_tolerance = 1d-9
    solver%max_matvecs = 10000
    write(*,'(a)') 'Solving constrained system...'
    call solver%solve(constrained,b,u,info,error)
    call check(error)
    if (.not. info%converged) error stop 'Bracket solve did not converge'

    ! The original system retains the support forces: r=K*u-f. At free DOFs,
    ! r should be near zero. Its sum at all DOFs is the support reaction,
    ! which should balance the applied force in each Cartesian direction.
    ! These are equilibrium checks, not estimates of discretization error.
    residual = matmul(stiffness,u)-rhs
    reaction = [sum(residual(1::3)),sum(residual(2::3)),sum(residual(3::3))]
    residual(dofs) = 0d0
    free_residual = norm2(residual)
    if (free_residual > 1d-6*total_load .or. &
        maxval(abs(reaction+applied)) > 1d-6*total_load) &
        error stop 'Bracket solution failed equilibrium checks'
    ! The load work divided by the signed resultant is the area-averaged
    ! Y displacement of the loaded face. Unlike a simple nodal average,
    ! this weights the quadratic face shape functions consistently.
    tip_deflection = dot_product(rhs,u)/(-total_load)
    ! This deliberately broad regression range catches unit or setup errors;
    ! it is not an analytical solution or a substitute for mesh convergence.
    if (tip_deflection > -1d-4 .or. tip_deflection < -1.8d-4) &
        error stop 'Tip deflection is outside the expected range'

    ! Recover stresses and strains at solid integration points, then export
    ! displacement vectors plus averaged nodal/cell tensors and invariants.
    ! The formulation argument is ignored for 3D; it matters in 2D only.
    ! Averaging smooths stress gradients and depends on mesh resolution.
    write(*,'(a)') 'Recovering stresses and writing VTU...'
    call recover_solid_fields(model,material,3,0,u,0d0,report,error)
    call check(error)
    if (.not. all(ieee_is_finite(report%stress)) .or. &
        maxval(abs(report%stress)) <= 0d0) &
        error stop 'Recovered bracket stresses are invalid'
    call write_structural_fields_vtu(trim(output_path),model,u,3,report,error)
    call check(error)
    j = count(model%cell_types == cell_tetrahedron10)
    write(*,'(a,i0,a,i0)') 'Nodes: ',size(model%node_ids), &
        ', quadratic tetrahedra: ',j
    write(*,'(a,i0)') 'Solver matrix products: ',info%matvecs
    write(*,'(a,es14.6)') 'Area-mean loaded-face Y displacement (m): ', &
        tip_deflection
    write(*,'(a,3es14.6)') 'Applied force XYZ (N): ',applied
    write(*,'(a,3es14.6)') 'Support reaction XYZ (N): ',reaction
    write(*,'(a,es14.6)') 'Free-DOF residual norm (N): ',free_residual
    write(*,'(a,a)') 'Wrote ',trim(output_path)
contains
! ------------------------------------------------------------------------------
    subroutine check(message)
        !! Stop the example when an API call reports an error.
        character(*), intent(in) :: message
            !! Empty on success, otherwise a diagnostic.
        if (len(message) /= 0) error stop message
    end subroutine
end program
