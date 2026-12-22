! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_assembly
    !! Physics-independent nodal DOF numbering and sparse assembly.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use fem_mesh, only : mesh, cell_dimension
    use linalg_sparse, only : csr_matrix, create_csr_matrix, &
        create_empty_csr_matrix
    implicit none
    private
    public :: nodal_dof_map
    public :: csr_pattern
    public :: assembly_target
    public :: csr_assembler

    type :: nodal_dof_map
        !! Uniform node-major numbering with copied connectivity.
        private
        integer :: nodes = 0
            !! Number of mesh nodes.
        integer :: components = 0
            !! Number of DOFs per node.
        integer, allocatable, dimension(:) :: offsets
            !! Copied cell connectivity offsets.
        integer, allocatable, dimension(:) :: connectivity
            !! Copied mesh node indices by cell.
    contains
        procedure :: initialize => initialize_map
        procedure :: size => map_size
        procedure :: node_dof
        procedure :: cell_dofs
        procedure :: update_pattern
    end type

    type :: csr_pattern
        !! Reusable sparsity structure and cell coloring for a fixed mesh.
        !!
        !! The structure couples every pair of DOFs that share a cell. Cells
        !! with the same color share no DOFs, so their local matrices can be
        !! added concurrently without locks. Because the colors are processed
        !! in order, the assembled values do not depend on the thread count.
        private
        integer :: ndof = 0
            !! Number of global DOFs.
        integer :: builds = 0
            !! Number of times that the structure has been constructed.
        integer, allocatable, dimension(:) :: offsets
            !! Start of each cell in DOFS, plus the final end position.
        integer, allocatable, dimension(:) :: dofs
            !! Concatenated global DOFs of every cell.
        integer, allocatable, dimension(:) :: row_indices
            !! One-based CSR row pointers.
        integer, allocatable, dimension(:) :: column_indices
            !! Sorted, unique CSR column indices.
        integer, allocatable, dimension(:) :: color_offsets
            !! Start of each color in COLOR_CELLS, plus the end position.
        integer, allocatable, dimension(:) :: color_cells
            !! Cell positions grouped by color.
    contains
        procedure :: update => update_structure
        procedure :: revision => pattern_revision
        procedure :: create_matrix => create_pattern_matrix
        procedure :: scatter => scatter_pattern
        procedure :: color_count
        procedure :: color_range
        procedure :: colored_cell
    end type

    type, abstract :: assembly_target
        !! Extend this interface to accumulate local contributions elsewhere.
    contains
        procedure(initialize_target), deferred :: initialize
        procedure(add_contribution), deferred :: add
    end type

    type, extends(assembly_target) :: csr_assembler
        !! Accumulates contributions and exports an linalg CSR matrix.
        !! Operations on the same instance are not thread-safe.
        private
        logical :: initialized = .false.
            !! True after successful initialization.
        integer :: ndof = 0
            !! Number of global DOFs.
        integer :: used = 0
            !! Number of stored sparse triplets.
        integer, allocatable, dimension(:) :: rows
            !! Row index for each stored triplet.
        integer, allocatable, dimension(:) :: columns
            !! Column index for each stored triplet.
        real(real64), allocatable, dimension(:) :: entries
            !! Value for each stored triplet.
        real(real64), allocatable, dimension(:) :: rhs
            !! Accumulated global vector.
        logical :: fixed = .false.
            !! True when entries are added to a fixed sparsity pattern.
        type(csr_matrix) :: fixed_matrix
            !! Accumulated matrix when the pattern is fixed.
        logical :: overflow = .false.
            !! True when a fixed-pattern sum was not representable.
    contains
        procedure :: initialize => initialize_csr
        procedure :: initialize_with_pattern
        procedure :: add => add_csr
        procedure :: finalize => finalize_csr
    end type

    abstract interface
        subroutine initialize_target(this, ndof, error)
            !! Reset the target for a global system of the requested size.
            import :: assembly_target
            class(assembly_target), intent(inout) :: this
                !! Assembly target.
            integer, intent(in) :: ndof
                !! Nonnegative number of global DOFs.
            character(:), allocatable, intent(out) :: error
                !! Empty on success, otherwise a description of the failure.
        end subroutine
        subroutine add_contribution(this, dofs, error, matrix, vector)
            !! Add a local matrix and/or vector at the given global DOFs.
            import :: assembly_target, real64
            class(assembly_target), intent(inout) :: this
                !! Initialized assembly target.
            integer, intent(in), dimension(:) :: dofs
                !! One-based global DOF indices in local order.
            character(:), allocatable, intent(out) :: error
                !! Empty on success, otherwise a description of the failure.
            real(real64), optional, intent(in), dimension(:,:) :: matrix
                !! Local square matrix, with one row and column per DOF.
            real(real64), optional, intent(in), dimension(:) :: vector
                !! Local vector, with one entry per DOF.
        end subroutine
    end interface
contains
! ------------------------------------------------------------------------------
    subroutine initialize_map(this, model, components, error)
        !! Number each node's components consecutively in mesh node order.
        !! Invalid input leaves the previous map unchanged.
        class(nodal_dof_map), intent(inout) :: this
            !! Map to initialize or replace.
        type(mesh), intent(in) :: model
            !! Valid mesh; its connectivity is copied.
        integer, intent(in) :: components
            !! Positive number of DOFs at each node.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        integer(int64) :: total
        integer, allocatable, dimension(:) :: offsets, connectivity
        integer :: stat
        character(512) :: message

        call model%validate(error)
        if (len(error) /= 0) return
        if (components < 1) then
            error = 'DOFs per node must be positive'
            return
        end if
        total = int(size(model%node_ids), int64) * int(components, int64)
        if (total > int(huge(this%nodes), int64)) then
            error = 'Global DOF count exceeds supported integer range'
            return
        end if
        allocate(offsets(size(model%offsets)), &
            connectivity(size(model%connectivity)), stat=stat, errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate DOF map: ' // trim(message)
            return
        end if
        offsets = model%offsets
        connectivity = model%connectivity
        this%nodes = size(model%node_ids)
        this%components = components
        call move_alloc(offsets, this%offsets)
        call move_alloc(connectivity, this%connectivity)
    end subroutine
! ------------------------------------------------------------------------------
    integer function map_size(this) result(n)
        !! Return the global DOF count, or zero before initialization.
        class(nodal_dof_map), intent(in) :: this
            !! Nodal map.
        n = this%nodes * this%components
    end function
! ------------------------------------------------------------------------------
    subroutine node_dof(this, node, component, dof, error)
        !! Resolve a one-based mesh node index and component to a global DOF.
        class(nodal_dof_map), intent(in) :: this
            !! Initialized nodal map.
        integer, intent(in) :: node
            !! One-based index into mesh node arrays, not the node ID.
        integer, intent(in) :: component
            !! One-based component at the node.
        integer, intent(out) :: dof
            !! Global DOF, or zero on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        error = ''
        dof = 0
        if (.not. allocated(this%offsets)) then
            error = 'DOF map is not initialized'
        else if (node < 1 .or. node > this%nodes) then
            error = 'Node index is outside the DOF map'
        else if (component < 1 .or. component > this%components) then
            error = 'Component is outside the DOF map'
        else
            dof = (node-1)*this%components + component
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine cell_dofs(this, cell, dofs, error)
        !! Return DOFs in connectivity order, with components within each node.
        class(nodal_dof_map), intent(in) :: this
            !! Initialized nodal map.
        integer, intent(in) :: cell
            !! One-based index into mesh cell arrays, not the cell ID.
        integer, allocatable, intent(out), dimension(:) :: dofs
            !! Local-to-global indices, unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        integer :: i, c, k, first, last, stat
        integer(int64) :: total
        character(512) :: message

        error = ''
        if (.not. allocated(this%offsets)) then
            error = 'DOF map is not initialized'
            return
        end if
        if (cell < 1 .or. cell >= size(this%offsets)) then
            error = 'Cell index is outside the DOF map'
            return
        end if
        first = this%offsets(cell)
        last = this%offsets(cell+1)-1
        total = int(last-first+1,int64)*int(this%components,int64)
        if (total > int(huge(k),int64)) then
            error = 'Cell DOF count exceeds supported integer range'
            return
        end if
        allocate(dofs(int(total)), stat=stat, errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate cell DOFs: ' // trim(message)
            return
        end if
        k = 0
        do i = first, last
            do c = 1, this%components
                k = k + 1
                dofs(k) = (this%connectivity(i)-1)*this%components+c
            end do
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine update_pattern(this, model, dimension, pattern, error)
        !! Bring a sparsity pattern up to date with the cells of one topological
        !! dimension. An unchanged pattern is reused without reconstruction.
        class(nodal_dof_map), intent(in) :: this
            !! Map initialized from MODEL.
        type(mesh), intent(in) :: model
            !! Valid mesh supplying the cell types.
        integer, intent(in) :: dimension
            !! Topological dimension of the assembled cells, 1 to 3.
        type(csr_pattern), intent(inout) :: pattern
            !! Pattern to reuse or reconstruct; unchanged on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        integer, allocatable, dimension(:) :: offsets, dofs
        integer(int64) :: total
        integer :: cell, i, c, k, cells, stat
        character(512) :: message

        error = ''
        if (.not. allocated(this%offsets)) then
            error = 'DOF map is not initialized'
            return
        end if
        if (size(model%cell_types) /= size(this%offsets)-1) then
            error = 'DOF map does not match the mesh'
            return
        end if
        total = 0_int64
        cells = 0
        do cell = 1, size(model%cell_types)
            if (cell_dimension(model%cell_types(cell)) /= dimension) cycle
            cells = cells+1
            total = total+int(this%components,int64)* &
                int(this%offsets(cell+1)-this%offsets(cell),int64)
        end do
        if (total >= int(huge(k),int64)) then
            error = 'Cell DOF count exceeds supported integer range'
            return
        end if
        allocate(offsets(cells+1), dofs(int(total)), stat=stat, &
            errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate cell DOFs: ' // trim(message)
            return
        end if
        offsets(1) = 1
        cells = 0
        k = 0
        do cell = 1, size(model%cell_types)
            if (cell_dimension(model%cell_types(cell)) /= dimension) cycle
            do i = this%offsets(cell), this%offsets(cell+1)-1
                do c = 1, this%components
                    k = k+1
                    dofs(k) = (this%connectivity(i)-1)*this%components+c
                end do
            end do
            cells = cells+1
            offsets(cells+1) = k+1
        end do
        call pattern%update(this%size(), offsets, dofs, error)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine update_structure(this, ndof, offsets, dofs, error)
        !! Construct the pattern, or return immediately when it already
        !! represents the same cells. Failure leaves the pattern unchanged.
        class(csr_pattern), intent(inout) :: this
            !! Pattern to reuse or reconstruct.
        integer, intent(in) :: ndof
            !! Nonnegative number of global DOFs.
        integer, intent(in), dimension(:) :: offsets
            !! One-based start of each cell in DOFS, plus the end position.
        integer, intent(in), dimension(:) :: dofs
            !! Concatenated one-based global DOFs of every cell.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        integer, allocatable, dimension(:) :: rows, columns, first, cells
        integer, allocatable, dimension(:) :: next, seen, colors
        integer, allocatable, dimension(:) :: color_offsets, color_cells
        integer, allocatable, dimension(:) :: saved_offsets, saved_dofs
        integer :: count_cells, cell, row, column, color, ncolors, p, q, stat
        integer(int64) :: total
        logical :: same
        character(512) :: message

        error = ''
        if (allocated(this%offsets)) then
            same = this%ndof == ndof .and. &
                size(this%offsets) == size(offsets) .and. &
                size(this%dofs) == size(dofs)
            if (same) same = all(this%offsets == offsets)
            if (same) same = all(this%dofs == dofs)
            if (same) return
        end if
        count_cells = size(offsets)-1
        if (ndof < 0 .or. ndof == huge(ndof) .or. count_cells < 0) then
            error = 'Invalid sparsity pattern dimensions'
            return
        end if
        if (offsets(1) /= 1 .or. offsets(count_cells+1) /= size(dofs)+1 .or. &
            any(offsets(2:) < offsets(:count_cells))) then
            error = 'Invalid sparsity pattern cell offsets'
            return
        end if
        if (any(dofs < 1) .or. any(dofs > ndof)) then
            error = 'Invalid sparsity pattern DOF indices'
            return
        end if
        allocate(rows(ndof+1), first(ndof+1), next(ndof), seen(ndof), &
            cells(size(dofs)), colors(count_cells), &
            color_cells(count_cells), saved_offsets(count_cells+1), &
            saved_dofs(size(dofs)), stat=stat, errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate sparsity pattern: ' // trim(message)
            return
        end if
        saved_offsets = offsets
        saved_dofs = dofs

        ! List the cells that contain each DOF.
        next = 0
        do p = 1, size(dofs)
            next(dofs(p)) = next(dofs(p))+1
        end do
        first(1) = 1
        do row = 1, ndof
            first(row+1) = first(row)+next(row)
            next(row) = first(row)
        end do
        do cell = 1, count_cells
            do p = offsets(cell), offsets(cell+1)-1
                cells(next(dofs(p))) = cell
                next(dofs(p)) = next(dofs(p))+1
            end do
        end do

        ! Count the distinct DOFs coupled to each row.
        seen = 0
        total = 1_int64
        rows(1) = 1
        do row = 1, ndof
            do p = first(row), first(row+1)-1
                cell = cells(p)
                do q = offsets(cell), offsets(cell+1)-1
                    if (seen(dofs(q)) == row) cycle
                    seen(dofs(q)) = row
                    total = total+1_int64
                end do
            end do
            if (total >= int(huge(row),int64)) then
                error = 'Sparsity pattern exceeds integer range'
                return
            end if
            rows(row+1) = int(total)
        end do
        allocate(columns(rows(ndof+1)-1), stat=stat, errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate sparsity pattern: ' // trim(message)
            return
        end if

        ! The structure is symmetric. Appending each row index to the columns
        ! it couples therefore yields every row in sorted order.
        seen = 0
        next = rows(:ndof)
        do row = 1, ndof
            do p = first(row), first(row+1)-1
                cell = cells(p)
                do q = offsets(cell), offsets(cell+1)-1
                    column = dofs(q)
                    if (seen(column) == row) cycle
                    seen(column) = row
                    columns(next(column)) = row
                    next(column) = next(column)+1
                end do
            end do
        end do

        ! Give each cell the lowest color that no neighbor has taken.
        deallocate(seen)
        allocate(seen(count_cells+1), source=0)
        colors = 0
        ncolors = 0
        do cell = 1, count_cells
            do p = offsets(cell), offsets(cell+1)-1
                do q = first(dofs(p)), first(dofs(p)+1)-1
                    color = colors(cells(q))
                    if (color /= 0) seen(color) = cell
                end do
            end do
            color = 1
            do while (seen(color) == cell)
                color = color+1
            end do
            colors(cell) = color
            ncolors = max(ncolors,color)
        end do
        allocate(color_offsets(ncolors+1), source=0)
        do cell = 1, count_cells
            color_offsets(colors(cell)+1) = color_offsets(colors(cell)+1)+1
        end do
        color_offsets(1) = 1
        do color = 1, ncolors
            color_offsets(color+1) = color_offsets(color+1) + &
                color_offsets(color)
        end do
        seen(:ncolors) = color_offsets(:ncolors)
        do cell = 1, count_cells
            color_cells(seen(colors(cell))) = cell
            seen(colors(cell)) = seen(colors(cell))+1
        end do

        this%ndof = ndof
        this%builds = this%builds+1
        call move_alloc(saved_offsets, this%offsets)
        call move_alloc(saved_dofs, this%dofs)
        call move_alloc(rows, this%row_indices)
        call move_alloc(columns, this%column_indices)
        call move_alloc(color_offsets, this%color_offsets)
        call move_alloc(color_cells, this%color_cells)
    end subroutine
! ------------------------------------------------------------------------------
    integer function pattern_revision(this) result(n)
        !! Return how many times the structure has been constructed. The value
        !! changes only when data derived from the structure is out of date.
        class(csr_pattern), intent(in) :: this
            !! Sparsity pattern.
        n = this%builds
    end function
! ------------------------------------------------------------------------------
    type(csr_matrix) function create_pattern_matrix(this) result(matrix)
        !! Return a square matrix with this structure and zero values. The
        !! components are unallocated when the pattern is not constructed.
        class(csr_pattern), intent(in) :: this
            !! Constructed sparsity pattern.
        if (.not. allocated(this%row_indices)) return
        matrix = create_empty_csr_matrix(this%ndof, this%ndof, &
            size(this%column_indices))
        matrix%row_indices = this%row_indices
        matrix%column_indices = this%column_indices
        matrix%values = 0d0
    end function
! ------------------------------------------------------------------------------
    subroutine scatter_pattern(this, dofs, local, values, valid)
        !! Add a local matrix to the values of a matrix with this structure.
        !! Concurrent calls are safe for cells that have the same color. The
        !! caller must check the finished values for overflow.
        class(csr_pattern), intent(in) :: this
            !! Constructed sparsity pattern.
        integer, intent(in), dimension(:) :: dofs
            !! Valid one-based global index of each local row and column.
        real(real64), intent(in), dimension(:,:) :: local
            !! Local square matrix with one row and column per DOF.
        real(real64), intent(inout), dimension(:) :: values
            !! CSR values in the order of this pattern.
        logical, intent(out) :: valid
            !! False, with VALUES unchanged, if an entry is not in the pattern.
        integer :: positions(size(dofs),size(dofs)), i, j

        call locate_entries(this%row_indices, this%column_indices, dofs, &
            positions)
        valid = all(positions /= 0)
        if (.not. valid) return
        do j = 1, size(dofs)
            do i = 1, size(dofs)
                values(positions(i,j)) = values(positions(i,j))+local(i,j)
            end do
        end do
    end subroutine
! ------------------------------------------------------------------------------
    integer function color_count(this) result(n)
        !! Return the number of cell colors, or zero before construction.
        class(csr_pattern), intent(in) :: this
            !! Sparsity pattern.
        n = 0
        if (allocated(this%color_offsets)) n = size(this%color_offsets)-1
    end function
! ------------------------------------------------------------------------------
    subroutine color_range(this, color, first, last)
        !! Return the range of COLORED_CELL arguments that share a color.
        class(csr_pattern), intent(in) :: this
            !! Constructed sparsity pattern.
        integer, intent(in) :: color
            !! Color, from one to COLOR_COUNT.
        integer, intent(out) :: first
            !! First position with this color.
        integer, intent(out) :: last
            !! Last position with this color.
        first = this%color_offsets(color)
        last = this%color_offsets(color+1)-1
    end subroutine
! ------------------------------------------------------------------------------
    integer function colored_cell(this, position) result(cell)
        !! Return the cell at a position in the color ordering. Cells are
        !! numbered in the order supplied when the pattern was constructed.
        class(csr_pattern), intent(in) :: this
            !! Constructed sparsity pattern.
        integer, intent(in) :: position
            !! Position from COLOR_RANGE.
        cell = this%color_cells(position)
    end function
! ------------------------------------------------------------------------------
    subroutine locate_entries(row_indices, column_indices, dofs, positions)
        !! Find local matrix entries in a CSR structure by binary search.
        integer, intent(in), dimension(:) :: row_indices
            !! One-based CSR row pointers.
        integer, intent(in), dimension(:) :: column_indices
            !! Sorted CSR column indices.
        integer, intent(in), dimension(:) :: dofs
            !! Global index of each local row and column.
        integer, intent(out), dimension(:,:) :: positions
            !! Position of each local entry, or zero when it is absent.
        integer :: i, j, low, high, middle

        do i = 1, size(dofs)
            do j = 1, size(dofs)
                low = row_indices(dofs(i))
                high = row_indices(dofs(i)+1)-1
                do while (low < high)
                    middle = low+(high-low)/2
                    if (column_indices(middle) < dofs(j)) then
                        low = middle+1
                    else
                        high = middle
                    end if
                end do
                positions(i,j) = 0
                if (low > high) cycle
                if (column_indices(low) == dofs(j)) positions(i,j) = low
            end do
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine initialize_csr(this, ndof, error)
        !! Reset the accumulator; invalid input leaves it unchanged.
        class(csr_assembler), intent(inout) :: this
            !! Accumulator to initialize or reset.
        integer, intent(in) :: ndof
            !! Nonnegative global system size, less than huge(ndof).
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        integer, allocatable, dimension(:) :: rows, columns
        real(real64), allocatable, dimension(:) :: entries, rhs
        integer :: stat
        character(512) :: message

        error = ''
        if (ndof < 0 .or. ndof == huge(ndof)) then
            error = 'Invalid global DOF count'
            return
        end if
        allocate(rows(0), columns(0), entries(0), rhs(ndof), &
            stat=stat, errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate assembly target: ' // trim(message)
            return
        end if
        rhs = 0d0
        call move_alloc(rows, this%rows)
        call move_alloc(columns, this%columns)
        call move_alloc(entries, this%entries)
        call move_alloc(rhs, this%rhs)
        this%ndof = ndof
        this%used = 0
        this%fixed = .false.
        this%overflow = .false.
        this%fixed_matrix = csr_matrix()
        this%initialized = .true.
    end subroutine
! ------------------------------------------------------------------------------
    subroutine initialize_with_pattern(this, pattern, error)
        !! Reset the accumulator to add entries directly into a fixed pattern.
        !! This avoids storing and sorting triplets. Every pattern entry is
        !! retained by FINALIZE, including entries that remain zero.
        class(csr_assembler), intent(inout) :: this
            !! Accumulator to initialize or reset.
        type(csr_pattern), intent(in) :: pattern
            !! Constructed sparsity pattern, which is copied.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.

        if (.not. allocated(pattern%row_indices)) then
            error = 'Sparsity pattern is not constructed'
            return
        end if
        call this%initialize(pattern%ndof, error)
        if (len(error) /= 0) return
        this%fixed_matrix = pattern%create_matrix()
        this%fixed = .true.
    end subroutine
! ------------------------------------------------------------------------------
    subroutine add_csr(this, dofs, error, matrix, vector)
        !! Add finite local contributions. Errors leave the accumulator
        !! unchanged. Repeated DOFs are permitted and all entries are summed.
        class(csr_assembler), intent(inout) :: this
            !! Initialized sparse accumulator.
        integer, intent(in), dimension(:) :: dofs
            !! One-based global indices, one per local matrix row/column.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        real(real64), optional, intent(in), dimension(:,:) :: matrix
            !! Finite local square matrix; exact zero entries are omitted
            !! unless they belong to a fixed pattern.
        real(real64), optional, intent(in), dimension(:) :: vector
            !! Finite local vector.
        integer :: n, i, j, k, stat
        integer(int64) :: needed
        integer, allocatable, dimension(:,:) :: positions
        real(real64), allocatable, dimension(:) :: next_rhs
        real(real64) :: sum_value
        logical :: valid_sum
        character(512) :: message

        error = ''
        if (.not. this%initialized) then
            error = 'Assembly target is not initialized'
            return
        end if
        n = size(dofs)
        if (n == 0 .or. any(dofs < 1) .or. any(dofs > this%ndof)) then
            error = 'Invalid global DOF indices'
            return
        end if
        if (.not. present(matrix) .and. .not. present(vector)) then
            error = 'Provide a local matrix or vector'
            return
        end if
        needed = int(this%used, int64)
        if (present(matrix)) then
            if (size(matrix,1) /= n .or. size(matrix,2) /= n) then
                error = 'Local matrix shape does not match DOFs'
                return
            end if
            if (.not. all(ieee_is_finite(matrix))) then
                error = 'Local matrix must be finite'
                return
            end if
            if (this%fixed) then
                allocate(positions(n,n), stat=stat, errmsg=message)
                if (stat /= 0) then
                    error = 'Cannot allocate local matrix positions: ' // &
                        trim(message)
                    return
                end if
                call locate_entries(this%fixed_matrix%row_indices, &
                    this%fixed_matrix%column_indices, dofs, positions)
                if (any(positions == 0 .and. matrix /= 0d0)) then
                    error = 'Local matrix does not fit the sparsity pattern'
                    return
                end if
            else
                needed = needed + count(matrix /= 0d0, kind=int64)
                if (needed >= int(huge(this%used), int64)) then
                    error = 'Sparse contribution count exceeds integer range'
                    return
                end if
            end if
        end if
        if (present(vector)) then
            if (size(vector) /= n) then
                error = 'Local vector size does not match DOFs'
                return
            end if
            if (.not. all(ieee_is_finite(vector))) then
                error = 'Local vector must be finite'
                return
            end if
            allocate(next_rhs(n), stat=stat, errmsg=message)
            if (stat /= 0) then
                error = 'Cannot allocate local vector storage: ' // &
                    trim(message)
                return
            end if
            do i = 1, n
                next_rhs(i) = this%rhs(dofs(i))
                do j = 1, i-1
                    if (dofs(j) == dofs(i)) next_rhs(i) = next_rhs(j)
                end do
                call checked_sum(next_rhs(i), vector(i), sum_value, valid_sum)
                if (.not. valid_sum) then
                    error = 'Global vector accumulation is nonfinite'
                    return
                end if
                next_rhs(i) = sum_value
            end do
        end if
        if (present(matrix) .and. this%fixed) then
            do j = 1, n
                do i = 1, n
                    k = positions(i,j)
                    if (k == 0) cycle
                    call checked_sum(this%fixed_matrix%values(k), &
                        matrix(i,j), sum_value, valid_sum)
                    ! As for triplets, overflow is reported by finalize.
                    if (.not. valid_sum) this%overflow = .true.
                    this%fixed_matrix%values(k) = sum_value
                end do
            end do
        else if (present(matrix)) then
            call reserve_entries(this, int(needed), error)
            if (len(error) /= 0) return
            k = this%used
            do j = 1, n
                do i = 1, n
                    if (matrix(i,j) == 0d0) cycle
                    k = k+1
                    this%rows(k) = dofs(i)
                    this%columns(k) = dofs(j)
                    this%entries(k) = matrix(i,j)
                end do
            end do
            this%used = k
        end if
        if (present(vector)) then
            do i = 1, n
                this%rhs(dofs(i)) = next_rhs(i)
            end do
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine checked_sum(a, b, value, valid)
        !! Detect overflow before addition, including with IEEE traps enabled.
        real(real64), intent(in) :: a
            !! First finite addend.
        real(real64), intent(in) :: b
            !! Second finite addend.
        real(real64), intent(out) :: value
            !! Sum when representable, otherwise zero.
        logical, intent(out) :: valid
            !! True when the sum is finite.

        valid = .false.
        value = 0d0
        if (b > 0d0) then
            if (a > huge(a)-b) return
        else if (b < 0d0) then
            if (a < -huge(a)-b) return
        end if
        value = a+b
        valid = ieee_is_finite(value)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine reserve_entries(this, needed, error)
        !! Grow triplet storage geometrically without changing existing data.
        class(csr_assembler), intent(inout) :: this
            !! Accumulator whose triplet capacity may grow.
        integer, intent(in) :: needed
            !! Minimum required triplet capacity.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise an allocation diagnostic.
        integer, allocatable, dimension(:) :: rows, columns
        real(real64), allocatable, dimension(:) :: entries
        integer :: capacity, stat
        integer(int64) :: grown
        character(512) :: message

        error = ''
        if (needed <= size(this%entries)) return
        grown = max(int(needed,int64), &
            max(16_int64, 2_int64*int(size(this%entries),int64)))
        capacity = int(min(grown, int(huge(capacity)-1,int64)))
        allocate(rows(capacity), columns(capacity), entries(capacity), &
            stat=stat, errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate sparse assembly storage: ' // trim(message)
            return
        end if
        rows(1:this%used) = this%rows(1:this%used)
        columns(1:this%used) = this%columns(1:this%used)
        entries(1:this%used) = this%entries(1:this%used)
        call move_alloc(rows, this%rows)
        call move_alloc(columns, this%columns)
        call move_alloc(entries, this%entries)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine finalize_csr(this, matrix, vector, error)
        !! Return a snapshot without resetting the accumulator. Duplicate
        !! triplets are merged; zeros created by cancellation are retained.
        !! On failure the outputs are unallocated/empty and error is nonempty.
        class(csr_assembler), intent(in) :: this
            !! Initialized sparse accumulator.
        type(csr_matrix), intent(out) :: matrix
            !! Square linalg CSR matrix, with sorted unique columns per row.
        real(real64), allocatable, intent(out), dimension(:) :: vector
            !! Assembled global vector.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        type(csr_matrix) :: sorted, combined
        integer :: row, p, last, unique_count, k
        real(real64) :: value
        logical :: valid_sum

        error = ''
        if (.not. this%initialized) then
            error = 'Assembly target is not initialized'
            return
        end if
        if (this%fixed) then
            if (this%overflow) then
                error = 'Global matrix accumulation is nonfinite'
                return
            end if
            matrix = this%fixed_matrix
            vector = this%rhs
            return
        end if
        ! linalg sorts COO entries but deliberately retains duplicate pairs.
        sorted = create_csr_matrix(this%ndof, this%ndof, &
            this%rows(1:this%used), this%columns(1:this%used), &
            this%entries(1:this%used))
        unique_count = 0
        do row = 1, this%ndof
            last = 0
            do p = sorted%row_indices(row), sorted%row_indices(row+1)-1
                if (sorted%column_indices(p) /= last) then
                    unique_count = unique_count+1
                    last = sorted%column_indices(p)
                end if
            end do
        end do
        combined = create_empty_csr_matrix(this%ndof, this%ndof, unique_count)
        combined%row_indices(1) = 1
        k = 0
        do row = 1, this%ndof
            last = 0
            do p = sorted%row_indices(row), sorted%row_indices(row+1)-1
                if (sorted%column_indices(p) /= last) then
                    k = k+1
                    last = sorted%column_indices(p)
                    combined%column_indices(k) = last
                    combined%values(k) = sorted%values(p)
                else
                    call checked_sum(combined%values(k), sorted%values(p), &
                        value, valid_sum)
                    if (.not. valid_sum) then
                        error = 'Global matrix accumulation is nonfinite'
                        return
                    end if
                    combined%values(k) = value
                end if
            end do
            combined%row_indices(row+1) = k+1
        end do
        matrix = combined
        vector = this%rhs
    end subroutine
end module
