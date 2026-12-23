! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program coupling
    !! Small-strain aluminum coupling with a rigid input shaft, in N and mm.
    !! Physical surface 350 is fixed; surface 351 follows a rigid shaft whose
    !! center moves +0.08 mm in X. Its other translations and rotations are
    !! free, and a +2000 N mm torque acts about the global Z axis.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix, create_empty_csr_matrix, matmul
    use linalg_amg, only : amg_preconditioner, elasticity_amg_setup
    use linalg_iterative_solvers, only : csr_operator, gmres_solve, &
        iterative_solver_info
    use linalg_errors, only : LA_CONVERGENCE_ERROR
    use fem_kernel, only : mesh, gmsh_reader, collect_physical_group, &
        cell_tetrahedron, constraint_manager
    use fem_physics, only : isotropic_elastic_material, &
        assemble_elasticity_3d, structural_field_report, recover_solid_fields
    use fem_application, only : write_structural_fields_vtu
    implicit none
    real(real64), parameter :: shift = 0.08d0, torque = 2000d0
    type(mesh) :: model
    type(gmsh_reader) :: reader
    type(isotropic_elastic_material) :: material(1)
    type(constraint_manager) :: constraints
    type(csr_matrix) :: stiffness, full_matrix, reduced_matrix
    type(csr_operator) :: operator
    type(amg_preconditioner) :: preconditioner
    type(iterative_solver_info) :: info
    type(structural_field_report) :: report
    integer(int64), allocatable :: cells(:), fixed_ids(:), input_ids(:)
    integer, allocatable :: slaves(:), row_ptr(:), masters(:), nodes(:)
    real(real64), allocatable :: weights(:), offsets(:), rhs(:), full_rhs(:)
    real(real64), allocatable :: zero(:), offset(:), reduced_rhs(:), q(:), u(:)
    real(real64), allocatable :: previous(:)
    real(real64), allocatable :: residual(:), reduced_residual(:), modes(:,:)
    logical, allocatable :: fixed(:), input(:), dependent(:)
    real(real64) :: center(3), x(3), expected(3), rotation(3), length_scale
    real(real64) :: support(3), input_force(3), input_moment(3), shaft_motion(5)
    real(real64) :: residual_norm, load_scale, kinematic_error
    integer :: nn, n, m, i, j, k, row, entry, free_row, flag, status, products
    character(32) :: status_text
    character(1024) :: mesh_path, output_path
    character(:), allocatable :: error

    if (command_argument_count() < 1 .or. command_argument_count() > 2) &
        error stop 'Usage: coupling <mesh.msh> [output.vtu]'
    call get_command_argument(1,mesh_path,status=status)
    if (status /= 0 .or. len_trim(mesh_path) == 0) &
        error stop 'Invalid mesh path'
    output_path = 'coupling.vtu'
    if (command_argument_count() == 2) then
        call get_command_argument(2,output_path,status=status)
        if (status /= 0 .or. len_trim(output_path) == 0) &
            error stop 'Invalid output path'
    end if

    write(*,'(a)') 'Reading coupling mesh...'
    call reader%read(trim(mesh_path),model,error)
    call check(error)
    nn = size(model%node_ids)
    n = 3*nn
    call collect_physical_group(model,2,cells,fixed_ids,error,tag=350_int64)
    call check(error)
    if (size(cells) == 0 .or. size(fixed_ids) == 0) &
        error stop 'Fixed surface 350 is empty'
    call collect_physical_group(model,2,cells,input_ids,error,tag=351_int64)
    call check(error)
    if (size(cells) == 0 .or. size(input_ids) == 0) &
        error stop 'Input surface 351 is empty'
    allocate(fixed(nn),input(nn))
    call group_mask(fixed_ids,fixed)
    call group_mask(input_ids,input)
    if (any(fixed .and. input)) error stop 'Input and fixed surfaces overlap'

    ! The bore axis is the global Z axis. Place the shaft reference point at
    ! the midpoint of the input bore's axial extent, not at a mesh node.
    center = [0d0,0d0,0.5d0*(minval(model%coordinates(3,:),mask=input)+ &
        maxval(model%coordinates(3,:),mask=input))]
    length_scale = maxval(abs(model%coordinates(3,:)-center(3)),mask=input)
    if (.not. ieee_is_finite(length_scale) .or. length_scale <= 0d0) &
        error stop 'Input bore has invalid axial extent'
    material(1)%young = 70000d0
    material(1)%poisson = 0.33d0
    write(*,'(a)') 'Assembling 3D elasticity...'
    call assemble_elasticity_3d(model,material,[0d0,0d0,0d0], &
        'displacement',0d0,stiffness,rhs,error)
    call check(error)

    ! Add five generalized shaft coordinates: Y and Z translations, followed
    ! by length_scale times rotations about X, Y, and Z. Scaling the rotation
    ! coordinates keeps their units and matrix magnitudes comparable to mm.
    ! The rigid-bore displacement is shift*ex + translation + rotation x r.
    ! The absent X translation is prescribed; the five other motions are free.
    m = 3*(count(fixed)+count(input))
    allocate(slaves(m),offsets(m),row_ptr(m+1), &
        masters(8*count(input)),weights(8*count(input)),dependent(n+5))
    dependent = .false.
    row = 0
    entry = 0
    row_ptr(1) = 1
    do i = 1, nn
        if (fixed(i)) then
            do j = 1, 3
                call relation(3*(i-1)+j,0d0,[integer ::],[real(real64) ::])
            end do
        else if (input(i)) then
            x = model%coordinates(:,i)-center
            call relation(3*i-2,shift,[n+4,n+5], &
                [x(3)/length_scale,-x(2)/length_scale])
            call relation(3*i-1,0d0,[n+1,n+3,n+5], &
                [1d0,-x(3)/length_scale,x(1)/length_scale])
            call relation(3*i,0d0,[n+2,n+3,n+4], &
                [1d0,x(2)/length_scale,-x(1)/length_scale])
        end if
    end do
    call constraints%initialize_relations(n+5,slaves,offsets,row_ptr, &
        masters,weights,error)
    call check(error)

    ! The appended shaft DOFs have no independent stiffness. Their stiffness
    ! and coupling arise from the constraint transform. Virtual work gives
    ! the Z-rotation coordinate the generalized load torque/length_scale.
    full_matrix = create_empty_csr_matrix(n+5,n+5,size(stiffness%values))
    full_matrix%values = stiffness%values
    full_matrix%column_indices = stiffness%column_indices
    full_matrix%row_indices(:n+1) = stiffness%row_indices
    full_matrix%row_indices(n+2:) = stiffness%row_indices(n+1)
    allocate(full_rhs(n+5),source=0d0)
    full_rhs(:n) = rhs
    full_rhs(n+5) = torque/length_scale
    allocate(zero(constraints%free_size()),source=0d0)
    call constraints%expand(zero,offset,error)
    call check(error)
    write(*,'(a)') 'Reducing rigid-shaft constraints...'
    call constraints%reduce_matrix(full_matrix,reduced_matrix,error)
    call check(error)
    call constraints%reduce_vector(full_rhs-matmul(full_matrix,offset), &
        reduced_rhs,error)
    call check(error)

    ! AMG accepts explicit near-rigid modes. The last five rows represent
    ! generalized shaft coordinates rather than ordinary displacement DOFs.
    allocate(nodes(size(reduced_rhs)))
    allocate(modes(size(reduced_rhs),6),source=0d0)
    free_row = 0
    do i = 1, n+5
        if (dependent(i)) cycle
        free_row = free_row+1
        if (i <= n) then
            j = (i-1)/3+1
            k = mod(i-1,3)+1
            nodes(free_row) = j
            x = (model%coordinates(:,j)-center)/length_scale
            modes(free_row,k) = 1d0
            select case (k)
            case (1)
                modes(free_row,5:6) = [x(3),-x(2)]
            case (2)
                modes(free_row,4) = -x(3)
                modes(free_row,6) = x(1)
            case (3)
                modes(free_row,4:5) = [x(2),-x(1)]
            end select
        else
            nodes(free_row) = nn+1
            modes(free_row,i-n+1) = 1d0
        end if
    end do
    write(*,'(a)') 'Building elasticity-aware multigrid preconditioner...'
    call elasticity_amg_setup(reduced_matrix,preconditioner,flag,nodes, &
        candidates=modes)
    if (flag /= 0) then
        write(status_text,'(i0)') flag
        error stop 'Elasticity AMG setup failed with status '//trim(status_text)
    end if
    operator = csr_operator(reduced_matrix)
    write(*,'(a)') 'Solving constrained system...'
    allocate(previous(size(reduced_rhs)),source=0d0)
    products = 0
    do
        call gmres_solve(operator,reduced_rhs,q,preconditioner=preconditioner, &
            tol=1d-9,im=100,maxits=500,x0=previous,flag=flag,info=info)
        products = products+info%matvecs
        write(*,'(a,i0,a,es12.4,a,es12.4)') &
            'GMRES matrix products: ',products,', residual: ', &
            info%residual_norm,', target: ',info%target_residual
        if (flag /= LA_CONVERGENCE_ERROR .or. products >= 8000) exit
        call move_alloc(q,previous)
    end do
    if (flag /= 0 .or. .not. info%converged) then
        write(status_text,'(i0)') flag
        error stop 'Elasticity GMRES failed with status '//trim(status_text)
    end if
    call constraints%expand(q,u,error)
    call check(error)
    shaft_motion = u(n+1:n+5)
    rotation = shaft_motion(3:5)/length_scale
    kinematic_error = 0d0
    do i = 1, nn
        if (fixed(i)) &
            kinematic_error = max(kinematic_error,maxval(abs(u(3*i-2:3*i))))
        if (.not. input(i)) cycle
        x = model%coordinates(:,i)-center
        expected = [shift,shaft_motion(1:2)]+[ &
            rotation(2)*x(3)-rotation(3)*x(2), &
            rotation(3)*x(1)-rotation(1)*x(3), &
            rotation(1)*x(2)-rotation(2)*x(1)]
        kinematic_error = max(kinematic_error, &
            maxval(abs(u(3*i-2:3*i)-expected)))
    end do
    if (kinematic_error > 1d-10) &
        error stop 'Fixed support or rigid-shaft displacement is incorrect'

    ! A reduced residual checks equilibrium for all admissible motions. The
    ! full nodal residual gives the support and rigid-shaft interface forces.
    residual = matmul(full_matrix,u)-full_rhs
    call constraints%reduce_vector(residual,reduced_residual,error)
    call check(error)
    residual_norm = norm2(reduced_residual)
    load_scale = max(1d0,norm2(reduced_rhs))
    if (residual_norm > 1d-7*load_scale) &
        error stop 'Reduced equilibrium residual is too large'
    support = 0d0
    input_force = 0d0
    input_moment = 0d0
    do i = 1, nn
        if (fixed(i)) support = support+residual(3*i-2:3*i)
        if (.not. input(i)) cycle
        x = model%coordinates(:,i)-center
        input_force = input_force+residual(3*i-2:3*i)
        input_moment = input_moment+[ &
            x(2)*residual(3*i)-x(3)*residual(3*i-1), &
            x(3)*residual(3*i-2)-x(1)*residual(3*i), &
            x(1)*residual(3*i-1)-x(2)*residual(3*i-2)]
    end do
    if (abs(input_moment(3)-torque) > 1d-6*torque .or. &
        maxval(abs(input_moment(:2))) > 1d-6*torque .or. &
        maxval(abs(input_force(2:3))) > 1d-6*load_scale .or. &
        maxval(abs(support+input_force)) > 1d-6*load_scale) &
        error stop 'Shaft or support equilibrium check failed'

    write(*,'(a)') 'Recovering stresses and writing VTU...'
    call recover_solid_fields(model,material,3,0,u(:n),0d0,report,error)
    call check(error)
    if (.not. all(ieee_is_finite(report%stress)) .or. &
        maxval(abs(report%stress)) <= 0d0) &
        error stop 'Recovered stresses are invalid'
    call write_structural_fields_vtu(trim(output_path),model,u(:n),3, &
        report,error)
    call check(error)
    write(*,'(a,i0,a,i0)') 'Nodes: ',nn,', linear tetrahedra: ', &
        count(model%cell_types == cell_tetrahedron)
    write(*,'(a,3f12.6)') 'Shaft reference XYZ (mm): ',center
    write(*,'(a,3es14.6)') 'Shaft translation XYZ (mm): ', &
        shift,shaft_motion(1:2)
    write(*,'(a,3es14.6)') 'Shaft rotation XYZ (rad): ', &
        rotation
    write(*,'(a,3es14.6)') 'Shaft force XYZ (N): ',input_force
    write(*,'(a,3es14.6)') 'Shaft moment XYZ (N mm): ',input_moment
    write(*,'(a,3es14.6)') 'Fixed support force XYZ (N): ',support
    write(*,'(a,es14.6)') 'Maximum nodal displacement magnitude (mm): ', &
        maxval(sqrt(u(1:n:3)**2+u(2:n:3)**2+u(3:n:3)**2))
    write(*,'(a,es14.6)') 'Maximum absolute strain component: ', &
        maxval(abs(report%strain))
    write(*,'(a,es14.6)') 'Reduced residual norm (N): ',residual_norm
    write(*,'(a,i0)') 'Solver matrix products: ',products
    write(*,'(a,a)') 'Wrote ',trim(output_path)
contains
! ------------------------------------------------------------------------------
    subroutine group_mask(ids, mask)
        !! Convert a group in mesh-node order to a mask of mesh node positions.
        integer(int64), intent(in) :: ids(:)
            !! External node IDs returned by collect_physical_group.
        logical, intent(out) :: mask(:)
            !! Selection indexed by mesh node position.
        integer :: index, node

        mask = .false.
        index = 1
        do node = 1, size(mask)
            if (index > size(ids)) exit
            if (model%node_ids(node) /= ids(index)) cycle
            mask(node) = .true.
            index = index+1
        end do
        if (index /= size(ids)+1) error stop 'Group node IDs are invalid'
    end subroutine
! ------------------------------------------------------------------------------
    subroutine relation(slave, constant, parent, coefficient)
        !! Append one sparse affine relation to the shaft constraint arrays.
        integer, intent(in) :: slave
            !! Dependent full-system DOF.
        real(real64), intent(in) :: constant
            !! Prescribed displacement offset in mm.
        integer, intent(in) :: parent(:)
            !! Independent generalized shaft DOFs.
        real(real64), intent(in) :: coefficient(:)
            !! Coefficients of the independent DOFs.
        integer :: count_parent

        count_parent = size(parent)
        row = row+1
        slaves(row) = slave
        dependent(slave) = .true.
        offsets(row) = constant
        masters(entry+1:entry+count_parent) = parent
        weights(entry+1:entry+count_parent) = coefficient
        entry = entry+count_parent
        row_ptr(row+1) = entry+1
    end subroutine
! ------------------------------------------------------------------------------
    subroutine check(message)
        !! Stop the example when an API call reports an error.
        character(*), intent(in) :: message
            !! Empty on success, otherwise a diagnostic.
        if (len(message) /= 0) error stop message
    end subroutine
end program
