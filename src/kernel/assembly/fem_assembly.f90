! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_assembly
    !! Physics-independent nodal DOF numbering and sparse assembly.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use fem_mesh, only : mesh
    use linalg_sparse, only : csr_matrix, create_csr_matrix, &
        create_empty_csr_matrix
    implicit none
    private
    public :: nodal_dof_map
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
    contains
        procedure :: initialize => initialize_csr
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
        this%initialized = .true.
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
            !! Finite local square matrix; exact zero entries are omitted.
        real(real64), optional, intent(in), dimension(:) :: vector
            !! Finite local vector.
        integer :: n, i, j, k, stat
        integer(int64) :: needed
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
            needed = needed + count(matrix /= 0d0, kind=int64)
            if (needed >= int(huge(this%used), int64)) then
                error = 'Sparse contribution count exceeds integer range'
                return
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
        if (present(matrix)) then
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
