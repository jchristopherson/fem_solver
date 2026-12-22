! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_mixed_hyperelastic
    !! Mixed displacement-pressure finite-strain hyperelasticity.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix
    use fem_elasticity_materials, only : cell_id_text
    use fem_mesh, only : mesh, cell_dimension, cell_triangle, cell_triangle6, &
        cell_quadrilateral, cell_quadrilateral9, cell_tetrahedron, &
        cell_tetrahedron10
    use fem_elements, only : reference_element, create_element
    use fem_mapping, only : map_gradients_2d, map_gradients_3d
    use fem_quadrature, only : quadrature_rule, create_quadrature
    use fem_assembly, only : csr_pattern
    use fem_elasticity, only : plane_strain, plane_stress
    use fem_hyperelastic_material, only : mooney_rivlin_material, &
        mixed_hyperelastic_response
    use fem_nonlinear_solvers, only : nonlinear_problem, nonlinear_ok, &
        nonlinear_retry, nonlinear_error
    implicit none
    private
    public :: mixed_hyperelastic_problem
    public :: mixed_hyperelastic_dofs
    public :: assemble_mixed_hyperelastic

    integer, parameter :: max_cell_dofs = 34
        !! Largest number of DOFs on one mixed cell, from T10/P1.
    integer, parameter :: parallel_threshold = 8
        !! Smallest number of cells worth sharing between threads.

    type :: cell_table
        !! Reference shape data shared by all cells of one type.
        integer :: kind = 0
            !! Displacement cell type.
        integer :: corners = 0
            !! Number of corner nodes, which carry pressure.
        real(real64), allocatable, dimension(:) :: weights
            !! Quadrature weights.
        real(real64), allocatable, dimension(:,:) :: shape
            !! Displacement shape functions by node and point.
        real(real64), allocatable, dimension(:,:,:) :: gradient
            !! Reference gradients by node, direction and point.
        real(real64), allocatable, dimension(:,:) :: pressure
            !! Pressure shape functions by corner and point.
    end type

    type, extends(nonlinear_problem) :: mixed_hyperelastic_problem
        !! Quasistatic mixed hyperelastic equilibrium with dead nodal forces.
        type(mesh) :: model
            !! Conforming quadratic mesh.
        integer :: dimension = 0
            !! Spatial dimension, 2 or 3.
        integer :: formulation = plane_strain
            !! Plane stress or plane strain when dimension is 2.
        real(real64) :: thickness = 1d0
            !! Positive reference thickness for a planar problem.
        type(mooney_rivlin_material), allocatable :: materials(:)
            !! One material or one entry per mesh cell.
        real(real64) :: body_force(3) = 0d0
            !! Dead body force per reference volume.
        real(real64), allocatable :: nodal_force(:)
            !! Optional dead forces in displacement DOF order.
        real(real64) :: pressure_scale = 1d0
            !! Physical pressure per unit pressure unknown.
        integer :: volume_degree = 4
            !! Volume quadrature degree, 4 to 13.
        type(csr_pattern), allocatable, private :: pattern
            !! Tangent structure reused between Newton iterations.
    contains
        procedure :: residual => mixed_residual
        procedure :: tangent => mixed_tangent
    end type
contains
! ------------------------------------------------------------------------------
    subroutine mixed_hyperelastic_dofs(model, dimension, pressure_dofs, n, &
        error)
        !! Number displacements first, followed by pressure at corner nodes.
        !! Supports T6/P1, Q9/Q1 and T10/P1 on conforming meshes.
        type(mesh), intent(in) :: model
            !! Reference mesh.
        integer, intent(in) :: dimension
            !! Two or three.
        integer, allocatable, intent(out), dimension(:) :: pressure_dofs
            !! Global pressure DOF at each node, or zero at noncorner nodes.
        integer, intent(out) :: n
            !! Total number of mixed DOFs.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        integer, parameter :: tet_edges(3,6) = reshape([ &
            1,2,5, 2,3,6, 3,1,7, 1,4,8, 2,4,9, 3,4,10],[3,6])
        integer, parameter :: tri_edges(3,3) = reshape([ &
            1,2,4, 2,3,5, 3,1,6],[3,3])
        integer, parameter :: quad_edges(3,4) = reshape([ &
            1,2,5, 2,3,6, 3,4,7, 4,1,8],[3,4])
        integer, allocatable :: roles(:), edge_a(:), edge_b(:), edge_mid(:)
        integer, allocatable :: mid_a(:), mid_b(:), edge_count(:)
        integer :: nodes(10), cell, first, nn, corners, ne, i, j, a, b, mid
        integer :: slot, table_size, count_cells, kind, nc, nt, stat
        integer(int64) :: hash, capacity
        character(512) :: message

        n = 0
        call model%validate(error)
        if (len(error) /= 0) return
        if (dimension /= 2 .and. dimension /= 3) then
            error = 'Mixed hyperelastic dimension must be 2 or 3'
            return
        end if
        if (.not. all(ieee_is_finite(model%coordinates))) then
            error = 'Mixed hyperelastic mesh coordinates must be finite'
            return
        end if
        if (dimension == 2) then
            if (any(model%coordinates(3,:) /= 0d0)) then
                error = 'Mixed planar mesh must lie in the XY plane'
                return
            end if
        end if
        nt = size(model%cell_types)
        nc = size(model%node_ids)
        if (nc == 0 .or. nt == 0) then
            error = 'Mixed hyperelastic mesh must contain cells and nodes'
            return
        end if
        capacity = 12_int64*int(nt,int64)+1_int64
        if (capacity > int(huge(table_size),int64)) then
            error = 'Mixed mesh exceeds edge lookup capacity'
            return
        end if
        table_size = int(capacity)
        allocate(roles(nc),edge_a(table_size),edge_b(table_size), &
            edge_mid(table_size),edge_count(table_size),mid_a(nc),mid_b(nc), &
            stat=stat,errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate mixed DOF workspace: '//trim(message)
            return
        end if
        roles = 0
        edge_a = 0
        edge_b = 0
        edge_mid = 0
        edge_count = 0
        mid_a = 0
        mid_b = 0
        count_cells = 0
        do cell = 1, nt
            kind = model%cell_types(cell)
            if (cell_dimension(kind) < dimension) cycle
            if (dimension == 2) then
                select case (kind)
                case (cell_triangle6)
                    corners = 3
                    ne = 3
                case (cell_quadrilateral9)
                    corners = 4
                    ne = 4
                case default
                    error = 'Mixed planar cells must be T6 or Q9'
                    return
                end select
            else
                if (kind /= cell_tetrahedron10) then
                    error = 'Mixed solid cells must be T10'
                    return
                end if
                corners = 4
                ne = 6
            end if
            count_cells = count_cells+1
            first = model%offsets(cell)
            nn = model%offsets(cell+1)-first
            nodes(:nn) = model%connectivity(first:first+nn-1)
            do i = 1, nn
                if (any(nodes(:i-1) == nodes(i))) then
                    error = 'Mixed cell has repeated nodes'
                    return
                end if
                if (i <= corners) then
                    roles(nodes(i)) = ior(roles(nodes(i)),1)
                else if (kind == cell_quadrilateral9 .and. i == 9) then
                    if (roles(nodes(i)) /= 0) then
                        error = 'Mixed quadrilateral center must be cell-local'
                        return
                    end if
                    roles(nodes(i)) = 4
                else
                    roles(nodes(i)) = ior(roles(nodes(i)),2)
                end if
            end do
            do i = 1, ne
                if (kind == cell_triangle6) then
                    a = nodes(tri_edges(1,i))
                    b = nodes(tri_edges(2,i))
                    mid = nodes(tri_edges(3,i))
                else if (kind == cell_quadrilateral9) then
                    a = nodes(quad_edges(1,i))
                    b = nodes(quad_edges(2,i))
                    mid = nodes(quad_edges(3,i))
                else
                    a = nodes(tet_edges(1,i))
                    b = nodes(tet_edges(2,i))
                    mid = nodes(tet_edges(3,i))
                end if
                j = min(a,b)
                b = max(a,b)
                a = j
                if (mid_a(mid) /= 0) then
                    if (mid_a(mid) /= a .or. mid_b(mid) /= b) then
                        error = 'Mixed edge node belongs to different edges'
                        return
                    end if
                else
                    mid_a(mid) = a
                    mid_b(mid) = b
                end if
                hash = int(a,int64)*73856093_int64 + &
                    int(b,int64)*19349663_int64
                slot = int(modulo(hash,int(table_size,int64)))+1
                do while (edge_a(slot) /= 0)
                    if (edge_a(slot) == a .and. edge_b(slot) == b) exit
                    slot = mod(slot,table_size)+1
                end do
                if (edge_a(slot) == 0) then
                    edge_a(slot) = a
                    edge_b(slot) = b
                    edge_mid(slot) = mid
                else if (edge_mid(slot) /= mid) then
                    error = 'Mixed mesh has nonconforming quadratic edges'
                    return
                end if
                edge_count(slot) = edge_count(slot)+1
                if (dimension == 2 .and. edge_count(slot) > 2) then
                    error = 'Mixed planar mesh has a nonmanifold edge'
                    return
                end if
            end do
        end do
        if (count_cells == 0 .or. any(roles == 0)) then
            error = 'Every mixed mesh node must belong to a volume cell'
            return
        end if
        if (any(roles /= 1 .and. roles /= 2 .and. roles /= 4)) then
            error = 'Mixed node has incompatible cell roles'
            return
        end if
        capacity = int(dimension,int64)*int(nc,int64) + &
            int(count(roles == 1),int64)
        if (capacity >= int(huge(n),int64)) then
            error = 'Mixed DOF count exceeds supported integer range'
            return
        end if
        n = dimension*nc
        allocate(pressure_dofs(nc),stat=stat,errmsg=message)
        if (stat /= 0) then
            n = 0
            error = 'Cannot allocate mixed pressure DOFs: '//trim(message)
            return
        end if
        pressure_dofs = 0
        do i = 1, nc
            if (roles(i) == 1) then
                n = n+1
                pressure_dofs(i) = n
            end if
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine mixed_residual(this, x, residual, status, error)
        !! Evaluate the unconstrained mixed residual; report invalid trials.
        class(mixed_hyperelastic_problem), intent(inout) :: this
            !! Quasistatic problem data.
        real(real64), intent(in), dimension(:) :: x
            !! Trial displacement and scaled pressure unknowns.
        real(real64), intent(out), dimension(:) :: residual
            !! Full residual on success.
        integer, intent(out) :: status
            !! Nonlinear success, retry, or error status.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(csr_matrix) :: unused
        real(real64), allocatable :: values(:)
        logical :: retry

        status = nonlinear_error
        if (size(residual) /= size(x)) then
            error = 'Mixed residual and state dimensions must match'
            return
        end if
        call assemble_mixed_hyperelastic( &
            this, &
            x, &
            unused, &
            values, &
            error, &
            retry, &
            .true. &
        )
        if (len(error) /= 0) then
            if (retry) status = nonlinear_retry
            return
        end if
        residual = values
        status = nonlinear_ok
    end subroutine
! ------------------------------------------------------------------------------
    subroutine mixed_tangent(this, x, tangent, error)
        !! Assemble the mixed Jacobian, returning a diagnostic on failure.
        class(mixed_hyperelastic_problem), intent(inout) :: this
            !! Quasistatic problem data.
        real(real64), intent(in), dimension(:) :: x
            !! Trial displacement and scaled pressure unknowns.
        type(csr_matrix), intent(out) :: tangent
            !! Full consistent Jacobian on success.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), allocatable :: residual(:)
        type(csr_pattern), allocatable :: pattern
        logical :: retry

        ! Detach the structure so that it does not alias the problem argument.
        call move_alloc(this%pattern,pattern)
        if (.not. allocated(pattern)) allocate(pattern)
        call assemble_mixed_hyperelastic( &
            this, &
            x, &
            tangent, &
            residual, &
            error, &
            retry, &
            pattern=pattern &
        )
        call move_alloc(pattern,this%pattern)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assemble_mixed_hyperelastic(problem, x, tangent, residual, &
        error, retry, residual_only, pattern)
        !! Assemble mixed internal forces minus dead nodal and body forces.
        !!
        !! OpenMP threads share the cells. Tangent contributions are added one
        !! cell color at a time and residual contributions are summed in cell
        !! order, so the results do not depend on the number of threads.
        type(mixed_hyperelastic_problem), intent(in) :: problem
            !! Mesh, materials, loads and controls.
        real(real64), intent(in), dimension(:) :: x
            !! Displacements followed by scaled nodal pressures.
        type(csr_matrix), intent(out) :: tangent
            !! Consistent mixed Jacobian, empty for residual-only evaluation.
        real(real64), allocatable, intent(out), dimension(:) :: residual
            !! Full unconstrained mixed residual, unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        logical, intent(out) :: retry
            !! True for an invalid trial that may be backtracked.
        logical, optional, intent(in) :: residual_only
            !! Skip global tangent construction.
        type(csr_pattern), optional, intent(inout) :: pattern
            !! Sparsity structure to reuse between assemblies of one mesh.
        type(csr_pattern) :: local_pattern
        type(csr_matrix) :: assembled_tangent
        type(cell_table) :: tables(2)
        integer, allocatable :: pdofs(:), volume_cells(:), table_index(:)
        integer, allocatable :: offsets(:), cell_dofs(:)
        real(real64), allocatable :: result(:), cell_residual(:,:)
        character(:), allocatable :: cell_error
        integer(int64) :: total
        integer :: n, d, nt, count_cells, cell, kind, table, first, nn, corners
        integer :: i, a, k, color, last, position, failed, stat
        logical :: vector_only, failed_retry
        character(512) :: message

        retry = .false.
        vector_only = .false.
        if (present(residual_only)) vector_only = residual_only
        call mixed_hyperelastic_dofs( &
            problem%model, &
            problem%dimension, &
            pdofs, &
            n, &
            error &
        )
        if (len(error) /= 0) return
        d = problem%dimension
        nt = size(problem%model%cell_types)
        if (.not. allocated(problem%materials)) then
            error = 'Mixed hyperelastic materials must be allocated'
            return
        end if
        if (size(problem%materials) /= 1 .and. &
            size(problem%materials) /= nt) then
            error = 'Materials must contain one entry or one per mesh cell'
            return
        end if
        if (size(x) /= n .or. .not. all(ieee_is_finite(x))) then
            error = 'Mixed hyperelastic state has invalid dimensions or values'
            return
        end if
        if (.not. ieee_is_finite(problem%pressure_scale) .or. &
            problem%pressure_scale <= 0d0 .or. &
            .not. all(ieee_is_finite(problem%body_force))) then
            error = 'Mixed pressure scale or body force is invalid'
            return
        end if
        if (problem%pressure_scale < sqrt(tiny(1d0)) .or. &
            problem%pressure_scale > sqrt(huge(1d0))) then
            error = 'Mixed pressure scale squared is outside normal range'
            return
        end if
        if (d == 2) then
            if ((problem%formulation /= plane_strain .and. &
                problem%formulation /= plane_stress) .or. &
                .not. ieee_is_finite(problem%thickness) .or. &
                problem%thickness <= 0d0) then
                error = 'Mixed planar formulation or thickness is invalid'
                return
            end if
        end if
        if (problem%volume_degree < 4 .or. problem%volume_degree > 13) then
            error = 'Mixed volume quadrature degree must be between 4 and 13'
            return
        end if
        if (allocated(problem%nodal_force)) then
            if (size(problem%nodal_force) /= &
                d*size(problem%model%node_ids)) then
                error = 'Mixed nodal force must match the displacement DOFs'
                return
            end if
            if (.not. all(ieee_is_finite(problem%nodal_force))) then
                error = 'Mixed nodal force must be finite'
                return
            end if
        end if
        call list_cells()
        if (len(error) /= 0) return
        if (.not. vector_only) then
            if (present(pattern)) then
                call pattern%update(n,offsets,cell_dofs,error)
                if (len(error) /= 0) return
                assembled_tangent = pattern%create_matrix()
            else
                call local_pattern%update(n,offsets,cell_dofs,error)
                if (len(error) /= 0) return
                assembled_tangent = local_pattern%create_matrix()
            end if
        end if

        failed = huge(failed)
        failed_retry = .false.
        if (vector_only) then
            !$omp parallel do default(shared) private(position) &
            !$omp schedule(static) if(count_cells >= parallel_threshold)
            do position = 1, count_cells
                call process_cell(position)
            end do
            !$omp end parallel do
        else if (present(pattern)) then
            call assemble_colors(pattern)
        else
            call assemble_colors(local_pattern)
        end if
        if (failed /= huge(failed)) then
            retry = failed_retry
            error = cell_error
            return
        end if
        result = 0d0
        do position = 1, count_cells
            first = offsets(position)
            do i = first, offsets(position+1)-1
                result(cell_dofs(i)) = result(cell_dofs(i)) + &
                    cell_residual(i-first+1,position)
            end do
        end do
        if (.not. vector_only) then
            if (.not. all(ieee_is_finite(assembled_tangent%values))) then
                error = 'Mixed assembled tangent is not finite'
                return
            end if
        end if
        if (allocated(problem%nodal_force)) &
            result(:size(problem%nodal_force)) = &
                result(:size(problem%nodal_force))-problem%nodal_force
        if (.not. all(ieee_is_finite(result))) then
            error = 'Mixed assembled residual is not finite'
            return
        end if
        if (.not. vector_only) tangent = assembled_tangent
        call move_alloc(result,residual)
    contains
! ------------------------------------------------------------------------------
        subroutine list_cells()
            !! List the volume cells with their DOFs and tabulated shape data.

            allocate(volume_cells(nt),table_index(nt),offsets(nt+1), &
                result(n),stat=stat,errmsg=message)
            if (stat /= 0) then
                error = 'Cannot allocate mixed assembly workspace: '// &
                    trim(message)
                return
            end if
            count_cells = 0
            total = 1_int64
            offsets(1) = 1
            do cell = 1, nt
                kind = problem%model%cell_types(cell)
                if (cell_dimension(kind) /= d) cycle
                table = 1
                if (tables(1)%kind /= 0 .and. tables(1)%kind /= kind) table = 2
                if (tables(table)%kind == 0) then
                    call tabulate_cell( &
                        kind, &
                        problem%volume_degree, &
                        tables(table), &
                        error &
                    )
                    if (len(error) /= 0) return
                end if
                count_cells = count_cells+1
                volume_cells(count_cells) = cell
                table_index(count_cells) = table
                total = total+int(d*size(tables(table)%shape,1) + &
                    tables(table)%corners,int64)
                if (total >= int(huge(k),int64)) then
                    error = 'Mixed cell DOF count exceeds integer range'
                    return
                end if
                offsets(count_cells+1) = int(total)
            end do
            offsets = offsets(:count_cells+1)
            allocate(cell_dofs(offsets(count_cells+1)-1), &
                cell_residual(max_cell_dofs,count_cells), &
                stat=stat,errmsg=message)
            if (stat /= 0) then
                error = 'Cannot allocate mixed cell workspace: '//trim(message)
                return
            end if
            k = 0
            do position = 1, count_cells
                first = problem%model%offsets(volume_cells(position))-1
                nn = size(tables(table_index(position))%shape,1)
                corners = tables(table_index(position))%corners
                do i = 1, nn
                    do a = 1, d
                        k = k+1
                        cell_dofs(k) = a + &
                            d*(problem%model%connectivity(first+i)-1)
                    end do
                end do
                do i = 1, corners
                    k = k+1
                    cell_dofs(k) = pdofs(problem%model%connectivity(first+i))
                end do
            end do
        end subroutine
! ------------------------------------------------------------------------------
        subroutine assemble_colors(structure)
            !! Evaluate all cells, sharing the cells of one color at a time.
            type(csr_pattern), intent(in) :: structure
                !! Structure of the assembled tangent.

            do color = 1, structure%color_count()
                call structure%color_range(color,first,last)
                !$omp parallel do default(shared) private(position) &
                !$omp schedule(static) if(last-first+1 >= parallel_threshold)
                do position = first, last
                    call process_cell(structure%colored_cell(position), &
                        structure)
                end do
                !$omp end parallel do
            end do
        end subroutine
! ------------------------------------------------------------------------------
        subroutine process_cell(index, structure)
            !! Evaluate one cell and store its contributions. The retained
            !! failure is always that of the first invalid cell in the mesh.
            integer, intent(in) :: index
                !! Position in the list of volume cells.
            type(csr_pattern), optional, intent(in) :: structure
                !! Tangent structure, absent for residual-only evaluation.
            real(real64) :: local_matrix(max_cell_dofs,max_cell_dofs)
            character(:), allocatable :: local_error
            integer :: lowest, start, finish, m
            logical :: local_retry, valid

            !$omp atomic read
            lowest = failed
            if (index > lowest) return
            start = offsets(index)
            finish = offsets(index+1)-1
            m = finish-start+1
            call evaluate_cell( &
                problem, &
                volume_cells(index), &
                tables(table_index(index)), &
                x(cell_dofs(start:finish)), &
                local_matrix(:m,:m), &
                cell_residual(:m,index), &
                local_error, &
                local_retry, &
                vector_only &
            )
            if (len(local_error) == 0 .and. present(structure)) then
                call structure%scatter(cell_dofs(start:finish), &
                    local_matrix(:m,:m),assembled_tangent%values,valid)
                if (.not. valid) &
                    local_error = 'Mixed cell does not fit the tangent pattern'
            end if
            if (len(local_error) == 0) return
            !$omp critical (mixed_hyperelastic_failure)
            if (index < failed) then
                !$omp atomic write
                failed = index
                failed_retry = local_retry
                cell_error = local_error
            end if
            !$omp end critical (mixed_hyperelastic_failure)
        end subroutine
    end subroutine
! ------------------------------------------------------------------------------
    subroutine tabulate_cell(kind, degree, table, error)
        !! Evaluate the reference shape functions at every quadrature point.
        integer, intent(in) :: kind
            !! Displacement cell type: T6, Q9 or T10.
        integer, intent(in) :: degree
            !! Volume quadrature degree.
        type(cell_table), intent(out) :: table
            !! Tabulated shape data.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        class(reference_element), allocatable :: element, pressure_element
        type(quadrature_rule) :: rule
        real(real64), allocatable :: values(:), gradients(:,:)
        integer :: pressure_kind, q, points

        select case (kind)
        case (cell_triangle6)
            table%corners = 3
            pressure_kind = cell_triangle
        case (cell_quadrilateral9)
            table%corners = 4
            pressure_kind = cell_quadrilateral
        case default
            table%corners = 4
            pressure_kind = cell_tetrahedron
        end select
        call create_element(kind,element,error)
        if (len(error) /= 0) return
        call create_element(pressure_kind,pressure_element,error)
        if (len(error) /= 0) return
        call create_quadrature(kind,degree,rule,error)
        if (len(error) /= 0) return
        table%weights = rule%weights
        points = size(rule%weights)
        do q = 1, points
            call element%evaluate(rule%points(:,q),values,error,gradients)
            if (len(error) /= 0) return
            if (q == 1) allocate(table%shape(size(values),points), &
                table%gradient(size(gradients,1),size(gradients,2),points), &
                table%pressure(table%corners,points))
            table%shape(:,q) = values
            table%gradient(:,:,q) = gradients
            call pressure_element%evaluate(rule%points(:,q),values,error)
            if (len(error) /= 0) return
            table%pressure(:,q) = values
        end do
        table%kind = kind
    end subroutine
! ------------------------------------------------------------------------------
    subroutine evaluate_cell(problem, cell, table, state, local_matrix, &
        local_residual, error, retry, vector_only)
        !! Integrate the residual and tangent of one mixed cell. This routine
        !! writes only to its own arguments, so threads may call it together.
        type(mixed_hyperelastic_problem), intent(in) :: problem
            !! Mesh, materials, loads and controls.
        integer, intent(in) :: cell
            !! Mesh cell index.
        type(cell_table), intent(in) :: table
            !! Shape data for this cell type.
        real(real64), intent(in), dimension(:) :: state
            !! Displacements by node, followed by scaled corner pressures.
        real(real64), intent(out), dimension(:,:) :: local_matrix
            !! Local tangent, zero when VECTOR_ONLY is true.
        real(real64), intent(out), dimension(:) :: local_residual
            !! Local residual.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        logical, intent(out) :: retry
            !! True for an invalid trial that may be backtracked.
        logical, intent(in) :: vector_only
            !! Skip the tangent.
        real(real64), allocatable :: grad(:,:)
        real(real64) :: ref_grad(size(table%shape,1),problem%dimension)
        real(real64) :: points(3,10)
        real(real64) :: shape(size(table%shape,1)), ps(table%corners)
        real(real64) :: f(3,3), stress(3,3), c(3,3,3,3), coupling(3,3)
        real(real64) :: increment(3,3)
        real(real64) :: pressure, constraint, pt, energy, det, weight, term
        integer :: d, corners, nn, first, i, j, k, a, b, q, row, col, index
        logical :: planar_stress

        d = problem%dimension
        nn = size(table%shape,1)
        corners = table%corners
        first = problem%model%offsets(cell)
        do i = 1, nn
            points(:,i) = problem%model%coordinates(:, &
                problem%model%connectivity(first+i-1))
        end do
        index = 1
        if (size(problem%materials) /= 1) index = cell
        planar_stress = d == 2 .and. problem%formulation == plane_stress
        error = ''
        retry = .false.
        local_matrix = 0d0
        local_residual = 0d0
        do q = 1, size(table%weights)
            shape = table%shape(:,q)
            ref_grad = table%gradient(:,:,q)
            ps = table%pressure(:,q)
            if (d == 2) then
                call map_gradients_2d( &
                    points(:2,:nn), &
                    ref_grad, &
                    grad, &
                    det, &
                    error &
                )
            else
                call map_gradients_3d( &
                    points(:,:nn), &
                    ref_grad, &
                    grad, &
                    det, &
                    error &
                )
            end if
            if (len(error) /= 0) then
                error = 'Mixed cell '// &
                    trim(cell_id_text(problem%model%cell_ids(cell)))// &
                    ': '//error
                return
            end if
            weight = det*table%weights(q)
            if (d == 2) weight = weight*problem%thickness
            if (.not. ieee_is_finite(weight) .or. weight <= 0d0) then
                error = 'Mixed integration weight is invalid'
                return
            end if
            f = 0d0
            do i = 1, 3
                f(i,i) = 1d0
            end do
            do i = 1, nn
                do a = 1, d
                    f(a,:d) = f(a,:d)+state(d*(i-1)+a)*grad(i,:)
                end do
            end do
            if (.not. all(ieee_is_finite(f))) then
                error = 'Mixed trial deformation is not representable'
                retry = .true.
                return
            end if
            pressure = problem%pressure_scale * &
                dot_product(ps,state(d*nn+1:))
            if (.not. ieee_is_finite(pressure)) then
                error = 'Mixed trial pressure is not representable'
                retry = .true.
                return
            end if
            call mixed_hyperelastic_response( &
                problem%materials(index), &
                f, &
                pressure, &
                planar_stress, &
                stress, &
                c, &
                coupling, &
                constraint, &
                pt, &
                energy, &
                error, &
                retry, &
                .not.vector_only &
            )
            if (len(error) /= 0) then
                error = 'Mixed cell '// &
                    trim(cell_id_text(problem%model%cell_ids(cell)))// &
                    ': '//error
                return
            end if
            if (.not. vector_only) then
                ! Contract the moduli with each trial gradient once, so
                ! that the test-function loop needs only dot products.
                do j = 1, nn
                    do b = 1, d
                        col = d*(j-1)+b
                        increment = 0d0
                        do k = 1, d
                            increment = increment+c(:,:,b,k)*grad(j,k)
                        end do
                        do i = 1, nn
                            do a = 1, d
                                row = d*(i-1)+a
                                term = 0d0
                                do k = 1, d
                                    term = term+grad(i,k)*increment(a,k)
                                end do
                                local_matrix(row,col) = &
                                    local_matrix(row,col)+weight*term
                            end do
                        end do
                    end do
                end do
            end if
            do i = 1, nn
                do a = 1, d
                    row = d*(i-1)+a
                    local_residual(row) = local_residual(row)+weight * &
                        (dot_product(stress(a,:d),grad(i,:)) - &
                        shape(i)*problem%body_force(a))
                    if (vector_only) cycle
                    do j = 1, corners
                        term = weight*problem%pressure_scale*ps(j)* &
                            dot_product(coupling(a,:d),grad(i,:))
                        local_matrix(row,d*nn+j) = &
                            local_matrix(row,d*nn+j)+term
                        local_matrix(d*nn+j,row) = &
                            local_matrix(d*nn+j,row)+term
                    end do
                end do
            end do
            do i = 1, corners
                row = d*nn+i
                local_residual(row) = local_residual(row) + &
                    weight*problem%pressure_scale*ps(i)*constraint
                if (vector_only) cycle
                do j = 1, corners
                    local_matrix(row,d*nn+j) = local_matrix(row,d*nn+j) + &
                        weight*problem%pressure_scale**2*ps(i)*ps(j)*pt
                end do
            end do
        end do
        if (.not. all(ieee_is_finite(local_residual)) .or. &
            .not. all(ieee_is_finite(local_matrix))) then
            error = 'Mixed cell contributions are not finite'
            return
        end if
    end subroutine
end module
