! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program butt_stock
    !! Solve the imported 3D aluminum model using N, mm and MPa.
    !!
    !! Gmsh physical surface 582 is fixed in all translations. Surface 581
    !! carries a uniform Cartesian traction with a resultant of 1 kN in
    !! the positive X direction. The model uses small-strain linear elasticity.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix, matmul
    use linalg_amg, only : amg_preconditioner, elasticity_amg_setup
    use linalg_iterative_solvers, only : csr_operator, gmres_solve, &
        iterative_solver_info
    use fem_kernel, only : mesh, gmsh_reader, collect_physical_group, &
        cell_tetrahedron, dirichlet_condition, neumann_condition, &
        constant_boundary_value, nodal_dof_map, collect_dirichlet_dofs, &
        apply_dirichlet_dofs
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
    type(csr_operator) :: operator
    type(amg_preconditioner) :: preconditioner
    type(iterative_solver_info) :: info
    type(structural_field_report) :: report
    integer(int64), allocatable, dimension(:) :: cells, nodes
    integer, allocatable, dimension(:) :: dofs, dof_nodes, dof_components
    real(real64), allocatable, dimension(:) :: rhs, b, values, u, residual
    real(real64) :: area, applied(3), reaction(3), support(3), free_residual
    real(real64), parameter :: total_load = 1000d0
    integer :: i, status, solver_status
    character(32) :: status_text
    character(1024) :: mesh_path, output_path
    character(:), allocatable :: error

    ! Explicit paths allow execution from any directory. The output writer
    ! replaces the output file if it already exists.
    if (command_argument_count() < 1 .or. command_argument_count() > 2) &
        error stop 'Usage: butt_stock <mesh.msh> [output.vtu]'
    call get_command_argument(1,mesh_path,status=status)
    if (status /= 0 .or. len_trim(mesh_path) == 0) &
        error stop 'Invalid mesh path'
    output_path = 'butt_stock.vtu'
    if (command_argument_count() == 2) then
        call get_command_argument(2,output_path,status=status)
        if (status /= 0 .or. len_trim(output_path) == 0) &
            error stop 'Invalid output path'
    end if
    write(*,'(a)') 'Reading Gmsh mesh...'
    call reader%read(trim(mesh_path),model,error)
    call check(error)

    ! Coordinates are in mm. N/mm^2 is MPa, so E=70 GPa is 70000 MPa.
    ! This isotropic material is an assumption, not a measured property.
    material(1)%young = 70000d0
    material(1)%poisson = 0.33d0

    ! Physical surface IDs select boundary elements; collect_physical_group
    ! returns their external cell IDs and the IDs of all incident nodes.
    ! Fixing each displacement component on 582 models a built-in support.
    call collect_physical_group(model,2,cells,nodes,error,tag=582_int64)
    call check(error)
    if (size(cells) == 0 .or. size(nodes) == 0) &
        error stop 'Fixed surface 582 is empty'
    prescribed%field_name = 'displacement'
    prescribed%target_ids = nodes
    prescribed%value = constant_boundary_value(0d0)
    do i = 1, 3
        prescribed%component = i
        fixed(i) = prescribed
    end do

    ! First assemble a unit X traction on 581. With zero body force, the
    ! sum of X nodal loads is the actual triangulated surface area in mm^2.
    ! Scaling the assembled RHS by total_load/area applies a uniform traction
    ! with the requested resultant, without estimating the area from CAD.
    call collect_physical_group(model,2,cells,nodes,error,tag=581_int64)
    call check(error)
    if (size(cells) == 0 .or. size(nodes) == 0) &
        error stop 'Loading surface 581 is empty'
    load%field_name = 'displacement'
    load%component = 1
    load%target_ids = cells
    load%flux = constant_boundary_value(1d0)
    traction(1) = load
    write(*,'(a)') 'Assembling 3D elasticity...'
    call assemble_elasticity_3d( &
        model, material, [0d0,0d0,0d0], 'displacement', 0d0, stiffness, &
        rhs, error, traction=traction &
    )
    call check(error)
    area = sum(rhs(1::3))
    if (.not. ieee_is_finite(area) .or. area <= 0d0) &
        error stop 'Loading surface area is invalid'
    rhs = rhs*(total_load/area)
    applied = [sum(rhs(1::3)),sum(rhs(2::3)),sum(rhs(3::3))]
    if (maxval(abs(applied-[total_load,0d0,0d0])) > 1d-10*total_load) &
        error stop 'Integrated traction does not match the specified load'

    ! The three translational DOFs are interleaved ux, uy, uz at each node.
    ! Keep the unconstrained stiffness and force for the reaction check.
    call map%initialize(model,3,error)
    call check(error)
    call collect_dirichlet_dofs( &
        model,map,'displacement',fixed,0d0,dofs,values,error &
    )
    call check(error)
    call apply_dirichlet_dofs(stiffness,rhs,dofs,values,constrained,b,error)
    call check(error)
    ! The elasticity-aware AMG preconditioner uses nodal translations and
    ! rotations as near-nullspace candidates. Supply the node and component
    ! corresponding to every constrained-system row; fixed rows are isolated.
    allocate(dof_nodes(size(rhs)),dof_components(size(rhs)))
    do i = 1, size(rhs)
        dof_nodes(i) = (i-1)/3+1
        dof_components(i) = mod(i-1,3)+1
    end do
    write(*,'(a)') 'Building elasticity-aware multigrid preconditioner...'
    call elasticity_amg_setup( &
        constrained, preconditioner, solver_status, dof_nodes, &
        coordinates=model%coordinates, components=dof_components &
    )
    if (solver_status /= 0) then
        write(status_text,'(i0)') solver_status
        error stop 'Elasticity AMG setup failed with status '//trim(status_text)
    end if
    operator = csr_operator(constrained)
    write(*,'(a)') 'Solving constrained system...'
    call gmres_solve( &
        operator, b, u, preconditioner=preconditioner, tol=1d-9, &
        im=50, maxits=2000, flag=solver_status, info=info &
    )
    if (solver_status /= 0) then
        write(status_text,'(i0)') solver_status
        write(*,'(a,i0,a,es14.6)') 'GMRES matrix products: ',info%matvecs, &
            ', residual norm: ',info%residual_norm
        error stop 'Elasticity GMRES failed with status '//trim(status_text)
    end if
    if (.not. info%converged) error stop 'Elasticity solve did not converge'

    ! The original residual r=K*u-f gives support reactions at constrained
    ! DOFs and should vanish elsewhere. Check both residual and force balance.
    residual = matmul(stiffness,u)-rhs
    support = 0d0
    do i = 1, size(dofs)
        support(mod(dofs(i)-1,3)+1) = &
            support(mod(dofs(i)-1,3)+1)+residual(dofs(i))
    end do
    residual(dofs) = 0d0
    free_residual = norm2(residual)
    reaction = support+applied
    if (free_residual > 1d-6*total_load .or. &
        maxval(abs(reaction)) > 1d-6*total_load) &
        error stop 'Elasticity solution failed equilibrium checks'

    ! Recover integration-point stresses and export weighted point/cell
    ! averages, von Mises stress, and the displacement vector. Surface-only
    ! cells have recovered_field_valid=0; averaging smooths stress gradients.
    write(*,'(a)') 'Recovering stresses and writing VTU...'
    call recover_solid_fields(model,material,3,0,u,0d0,report,error)
    call check(error)
    if (.not. all(ieee_is_finite(report%stress)) .or. &
        maxval(abs(report%stress)) <= 0d0) &
        error stop 'Recovered stresses are invalid'
    call write_structural_fields_vtu(trim(output_path),model,u,3,report,error)
    call check(error)
    write(*,'(a,i0,a,i0)') 'Nodes: ',size(model%node_ids), &
        ', linear tetrahedra: ',count(model%cell_types == cell_tetrahedron)
    write(*,'(a,es14.6)') 'Loaded area (mm^2): ',area
    write(*,'(a,es14.6)') 'Uniform X traction (MPa): ',total_load/area
    write(*,'(a,i0)') 'Solver matrix products: ',info%matvecs
    write(*,'(a,es14.6)') 'Load-weighted X displacement (mm): ', &
        dot_product(rhs,u)/total_load
    write(*,'(a,3es14.6)') 'Applied force XYZ (N): ',applied
    write(*,'(a,3es14.6)') 'Support reaction XYZ (N): ',support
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
