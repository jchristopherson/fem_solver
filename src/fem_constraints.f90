! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_constraints
    !! Affine reduction of prescribed and multipoint constraints.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix, create_empty_csr_matrix, &
        validate_csr_storage, size, matmul, transpose
    use lapack, only : dgeqp3, dormqr
    implicit none
    private
    public :: constraint_manager

    type :: sparse_row
        !! One row of the transform, in independent-DOF coordinates.
        integer, allocatable, dimension(:) :: columns
            !! One-based independent-DOF indices.
        real(real64), allocatable, dimension(:) :: values
            !! Coefficients corresponding to COLUMNS.
    end type

    type :: constraint_manager
        !! Represents u = offset + transform*q, with independent DOFs q.
        private
        integer :: n = 0
            !! Full DOF count; zero denotes an uninitialized manager.
        integer, allocatable, dimension(:) :: free_dofs
            !! Full-vector index for each independent coordinate.
        integer, allocatable, dimension(:) :: position
            !! Independent-coordinate index for each full DOF, or zero.
        logical :: selection_only = .false.
            !! True when the transform only selects unconstrained DOFs.
        real(real64), allocatable, dimension(:) :: offset
            !! Particular feasible full vector.
        type(csr_matrix) :: transform, transposed
            !! Sparse transform and its transpose, cached for reductions.
    contains
        procedure :: initialize_relations
        procedure :: initialize_equations
        procedure :: size => constraint_size
        procedure :: free_size
        procedure :: coordinates
        procedure :: expand
        procedure :: reduce_vector
        procedure :: reduce_matrix
    end type
contains
! ------------------------------------------------------------------------------
    subroutine initialize_relations(this, n, slaves, offsets, row_ptr, &
        masters, weights, error)
        !! Initialize sparse acyclic relations u(slave)=offset+sum(weight*u).
        !! Each slave must be unique; nonzero cyclic dependencies and repeated
        !! masters are errors. Zero-weight masters do not form dependencies.
        !! Invalid input leaves the previous manager unchanged.
        class(constraint_manager), intent(inout) :: this
            !! Manager to initialize or replace.
        integer, intent(in) :: n
            !! Positive number of full DOFs.
        integer, intent(in), dimension(:) :: slaves
            !! Unique one-based dependent DOFs, one per relation.
        real(real64), intent(in), dimension(:) :: offsets
            !! Finite constant term for each relation.
        integer, intent(in), dimension(:) :: row_ptr
            !! One-based CSR-style row offsets, with size SIZE(SLAVES)+1.
        integer, intent(in), dimension(:) :: masters
            !! One-based master DOFs, grouped by relation.
        real(real64), intent(in), dimension(:) :: weights
            !! Finite master coefficients, in MASTERS order.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        type(sparse_row), allocatable, dimension(:) :: rows
        integer, allocatable, dimension(:) :: which, indegree, head, next, &
            owner, queue, seen, marks, touched, free, free_position
        real(real64), allocatable, dimension(:) :: shift, work
        integer :: m, nf, i, j, p, k, v, dep, edge, front, back, count, col
        integer :: stat
        real(real64) :: value
        character(512) :: message

        error = ''
        m = size(slaves)
        if (n < 1 .or. n == huge(n) .or. m > n .or. &
            size(masters) == huge(n) .or. size(offsets) /= m .or. &
            size(row_ptr) /= m+1 .or. size(masters) /= size(weights)) then
            error = 'Invalid constraint relation dimensions'
            return
        end if
        if (row_ptr(1) /= 1 .or. row_ptr(m+1) /= size(masters)+1 .or. &
            any(row_ptr < 1) .or. any(row_ptr > size(masters)+1) .or. &
            any(row_ptr(2:) < row_ptr(:m))) then
            error = 'Invalid constraint relation row pointers'
            return
        end if
        if (any(slaves < 1) .or. any(slaves > n) .or. &
            any(masters < 1) .or. any(masters > n) .or. &
            .not. all(ieee_is_finite(offsets)) .or. &
            .not. all(ieee_is_finite(weights))) then
            error = 'Invalid constraint relation values or DOFs'
            return
        end if
        allocate(which(n), indegree(m), head(m), next(size(masters)), &
            owner(size(masters)), queue(m), seen(n), rows(n), shift(n), &
            free_position(n), stat=stat, errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate constraint workspace: ' // trim(message)
            return
        end if
        which = 0
        seen = 0
        do i = 1, m
            if (which(slaves(i)) /= 0) then
                error = 'A DOF cannot be a slave more than once'
                return
            end if
            which(slaves(i)) = i
        end do
        nf = n-m
        allocate(free(nf), work(nf), marks(nf), touched(nf), &
            stat=stat, errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate constraint workspace: ' // trim(message)
            return
        end if
        marks = 0
        shift = 0d0
        free_position = 0
        k = 0
        do i = 1, n
            if (which(i) /= 0) cycle
            k = k+1
            free(k) = i
            free_position(i) = k
        end do
        ! Reverse edges let each completed master release its dependent rows.
        head = 0
        indegree = 0
        edge = 0
        do i = 1, m
            do p = row_ptr(i), row_ptr(i+1)-1
                v = masters(p)
                if (seen(v) == i) then
                    error = 'A relation cannot repeat a master DOF'
                    return
                end if
                seen(v) = i
                if (weights(p) == 0d0) cycle
                dep = which(v)
                if (dep == 0) cycle
                indegree(i) = indegree(i)+1
                edge = edge+1
                owner(edge) = i
                next(edge) = head(dep)
                head(dep) = edge
            end do
        end do
        front = 1
        back = 0
        do i = 1, m
            if (indegree(i) /= 0) cycle
            back = back+1
            queue(back) = i
        end do
        do while (front <= back)
            i = queue(front)
            front = front+1
            v = slaves(i)
            shift(v) = offsets(i)
            count = 0
            do p = row_ptr(i), row_ptr(i+1)-1
                if (weights(p) == 0d0) cycle
                dep = masters(p)
                if (.not. add_product(shift(v), weights(p), shift(dep), &
                    value)) then
                    error = 'Constraint arithmetic overflows'
                    return
                end if
                shift(v) = value
                if (which(dep) == 0) then
                    col = free_position(dep)
                    if (marks(col) /= i) then
                        marks(col) = i
                        count = count+1
                        touched(count) = col
                        work(col) = 0d0
                    end if
                    if (.not. add_product(work(col), weights(p), 1d0, &
                        value)) then
                        error = 'Constraint arithmetic overflows'
                        return
                    end if
                    work(col) = value
                else
                    do j = 1, size(rows(dep)%columns)
                        col = rows(dep)%columns(j)
                        if (marks(col) /= i) then
                            marks(col) = i
                            count = count+1
                            touched(count) = col
                            work(col) = 0d0
                        end if
                        if (.not. add_product(work(col), weights(p), &
                            rows(dep)%values(j), value)) then
                            error = 'Constraint arithmetic overflows'
                            return
                        end if
                        work(col) = value
                    end do
                end if
            end do
            allocate(rows(v)%columns(count), rows(v)%values(count), &
                stat=stat, errmsg=message)
            if (stat /= 0) then
                error = 'Cannot allocate constraint row: ' // trim(message)
                return
            end if
            do j = 1, count
                rows(v)%columns(j) = touched(j)
                rows(v)%values(j) = work(touched(j))
            end do
            edge = head(i)
            do while (edge /= 0)
                dep = owner(edge)
                indegree(dep) = indegree(dep)-1
                if (indegree(dep) == 0) then
                    back = back+1
                    queue(back) = dep
                end if
                edge = next(edge)
            end do
        end do
        if (back /= m) then
            error = 'Cyclic multipoint constraints are not supported'
            return
        end if
        call set_transform(this, n, free, shift, rows, error)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine initialize_equations(this, equations, rhs, error)
        !! Reduce independent general equations C*u=rhs using pivoted dense QR.
        !! The sparse equations are densified; dependent or numerically
        !! rank-deficient rows are rejected. Invalid input leaves the previous
        !! manager unchanged.
        class(constraint_manager), intent(inout) :: this
            !! Manager to initialize or replace.
        type(csr_matrix), intent(in) :: equations
            !! Nonempty finite M-by-N CSR matrix, with M <= N and unique
            !! columns per row.
        real(real64), intent(in), dimension(:) :: rhs
            !! Finite M-element right-hand side.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        type(sparse_row), allocatable, dimension(:) :: rows
        real(real64), allocatable, dimension(:,:) :: a, y, coefficients
        real(real64), allocatable, dimension(:) :: tau, workspace, shift
        integer, allocatable, dimension(:) :: pivot, free
        real(real64) :: query(1), scale, threshold, t
        integer :: m, n, nf, i, j, p, k, info, lwork, stat
        character(512) :: message

        error = ''
        if (validate_csr_storage(equations) /= 0) then
            error = 'Invalid constraint equation CSR matrix'
            return
        end if
        m = size(equations, 1)
        n = size(equations, 2)
        if (m > n .or. size(rhs) /= m .or. &
            .not. all(ieee_is_finite(rhs))) then
            error = 'Invalid constraint equation dimensions or RHS'
            return
        end if
        nf = n-m
        allocate(a(m,n), y(m,1), tau(m), pivot(n), shift(n), rows(n), &
            free(nf), coefficients(m,nf), stat=stat, errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate dense constraint reduction: ' // &
                trim(message)
            return
        end if
        ! Row scaling keeps the numerical rank test independent of units.
        a = 0d0
        do i = 1, m
            do p = equations%row_indices(i), equations%row_indices(i+1)-1
                a(i,equations%column_indices(p)) = equations%values(p)
            end do
            scale = maxval(abs(a(i,:)))
            if (scale == 0d0) then
                error = 'Constraint equations are linearly dependent'
                return
            end if
            if (scale < 1d0) then
                if (abs(rhs(i)) > huge(t)*scale) then
                    error = 'Constraint equation scaling overflows'
                    return
                end if
            end if
            a(i,:) = a(i,:)/scale
            y(i,1) = rhs(i)/scale
        end do
        pivot = 0
        call dgeqp3(m, n, a, m, pivot, tau, query, -1, info)
        if (info /= 0 .or. .not. ieee_is_finite(query(1))) then
            error = 'Constraint QR workspace query failed'
            return
        end if
        if (query(1) > real(huge(lwork),real64)) then
            error = 'Constraint QR workspace exceeds integer range'
            return
        end if
        lwork = max(1, int(query(1)))
        allocate(workspace(lwork), stat=stat, errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate constraint QR workspace: ' // trim(message)
            return
        end if
        call dgeqp3(m, n, a, m, pivot, tau, workspace, lwork, info)
        if (info /= 0 .or. .not. all(ieee_is_finite(a))) then
            error = 'Constraint QR factorization failed'
            return
        end if
        threshold = epsilon(1d0)*real(max(m,n),real64)*abs(a(1,1))
        do i = 1, m
            if (abs(a(i,i)) <= threshold) then
                error = 'Constraint equations are numerically dependent'
                return
            end if
        end do
        call dormqr('L', 'T', m, 1, m, a, m, tau, y, m, &
            query, -1, info)
        if (info /= 0 .or. .not. ieee_is_finite(query(1))) then
            error = 'Constraint QR transform workspace query failed'
            return
        end if
        if (query(1) > real(huge(lwork),real64)) then
            error = 'Constraint QR workspace exceeds integer range'
            return
        end if
        lwork = max(1, int(query(1)))
        deallocate(workspace)
        allocate(workspace(lwork), stat=stat, errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate constraint QR workspace: ' // trim(message)
            return
        end if
        call dormqr('L', 'T', m, 1, m, a, m, tau, y, m, &
            workspace, lwork, info)
        if (info /= 0 .or. .not. all(ieee_is_finite(y))) then
            error = 'Constraint QR transform failed'
            return
        end if
        ! QR gives C*P=Q*[R11 R12]. Solve R11*[g T]=[Q^T*d -R12].
        coefficients = -a(:,m+1:n)
        do i = m, 1, -1
            do k = i+1, m
                if (.not. add_product(y(i,1), -a(i,k), y(k,1), t)) then
                    error = 'Constraint arithmetic overflows'
                    return
                end if
                y(i,1) = t
                do j = 1, nf
                    if (.not. add_product(coefficients(i,j), -a(i,k), &
                        coefficients(k,j), t)) then
                        error = 'Constraint arithmetic overflows'
                        return
                    end if
                    coefficients(i,j) = t
                end do
            end do
            if (.not. safe_divide(y(i,1), a(i,i), t)) then
                error = 'Constraint arithmetic overflows'
                return
            end if
            y(i,1) = t
            do j = 1, nf
                if (.not. safe_divide(coefficients(i,j), a(i,i), t)) then
                    error = 'Constraint arithmetic overflows'
                    return
                end if
                coefficients(i,j) = t
            end do
        end do
        shift = 0d0
        do i = 1, m
            shift(pivot(i)) = y(i,1)
            k = count(coefficients(i,:) /= 0d0)
            allocate(rows(pivot(i))%columns(k), rows(pivot(i))%values(k), &
                stat=stat, errmsg=message)
            if (stat /= 0) then
                error = 'Cannot allocate constraint row: ' // trim(message)
                return
            end if
            k = 0
            do j = 1, nf
                if (coefficients(i,j) == 0d0) cycle
                k = k+1
                rows(pivot(i))%columns(k) = j
                rows(pivot(i))%values(k) = coefficients(i,j)
            end do
        end do
        do j = 1, nf
            free(j) = pivot(m+j)
        end do
        call set_transform(this, n, free, shift, rows, error)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine set_transform(this, n, free, shift, rows, error)
        !! Install a completed transform only after all inputs have succeeded.
        class(constraint_manager), intent(inout) :: this
            !! Manager to initialize or replace.
        integer, intent(in) :: n
            !! Number of full DOFs.
        integer, intent(in), dimension(:) :: free
            !! Full indices of independent DOFs.
        real(real64), intent(in), dimension(:) :: shift
            !! Particular feasible vector.
        type(sparse_row), intent(in), dimension(:) :: rows
            !! Dependent transform rows in full-DOF order; free rows are
            !! implicit identity rows and must be unallocated.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        type(csr_matrix) :: t, tt
        integer, allocatable, dimension(:) :: position
        integer :: i, k, count, stat
        integer(int64) :: total
        logical :: selection_only
        character(512) :: message

        error = ''
        allocate(position(n), source=0, stat=stat, errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate constraint map: ' // trim(message)
            return
        end if
        do i = 1, size(free)
            position(free(i)) = i
        end do
        total = 0_int64
        selection_only = .true.
        do i = 1, n
            if (position(i) /= 0) then
                total = total+1
            else
                count = size(rows(i)%columns)
                total = total+int(count,int64)
                if (count /= 0) selection_only = .false.
            end if
        end do
        if (total >= int(huge(k),int64)) then
            error = 'Constraint transform exceeds integer range'
            return
        end if
        t = create_empty_csr_matrix(n, size(free), int(total))
        t%row_indices(1) = 1
        k = 0
        do i = 1, n
            if (position(i) /= 0) then
                k = k+1
                t%column_indices(k) = position(i)
                t%values(k) = 1d0
            else
                count = size(rows(i)%columns)
                t%column_indices(k+1:k+count) = rows(i)%columns
                t%values(k+1:k+count) = rows(i)%values
                k = k+count
            end if
            t%row_indices(i+1) = k+1
        end do
        tt = transpose(t)
        this%n = n
        this%free_dofs = free
        call move_alloc(position, this%position)
        this%selection_only = selection_only
        this%offset = shift
        this%transform = t
        this%transposed = tt
    end subroutine
! ------------------------------------------------------------------------------
    integer function constraint_size(this) result(n)
        !! Return the full DOF count, or zero when uninitialized.
        class(constraint_manager), intent(in) :: this
            !! Manager to query.
        n = this%n
    end function
! ------------------------------------------------------------------------------
    integer function free_size(this) result(n)
        !! Return the independent DOF count, or zero when uninitialized.
        class(constraint_manager), intent(in) :: this
            !! Manager to query.
        n = 0
        if (allocated(this%free_dofs)) n = size(this%free_dofs)
    end function
! ------------------------------------------------------------------------------
    subroutine coordinates(this, x, q, error)
        !! Extract independent coordinates from a full vector. The input need
        !! not already satisfy the constraints. Q is unallocated on failure.
        class(constraint_manager), intent(in) :: this
            !! Initialized constraint manager.
        real(real64), intent(in), dimension(:) :: x
            !! Finite full vector in global DOF order.
        real(real64), allocatable, intent(out), dimension(:) :: q
            !! Values of the independent DOFs.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        error = ''
        if (.not. allocated(this%free_dofs)) then
            error = 'Constraint manager is not initialized'
        else if (size(x) /= this%n .or. .not. all(ieee_is_finite(x))) then
            error = 'Invalid full vector'
        else
            q = x(this%free_dofs)
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine expand(this, q, x, error, homogeneous)
        !! Form the full feasible vector from independent coordinates.
        !! X is unallocated on failure.
        class(constraint_manager), intent(in) :: this
            !! Initialized constraint manager.
        real(real64), intent(in), dimension(:) :: q
            !! Finite independent coordinates.
        real(real64), allocatable, intent(out), dimension(:) :: x
            !! Full vector OFFSET + TRANSFORM*Q.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        logical, optional, intent(in) :: homogeneous
            !! If true, omit the offset and form TRANSFORM*Q.
        real(real64), allocatable, dimension(:) :: result
        integer :: i, p
        real(real64) :: value
        error = ''
        if (.not. allocated(this%free_dofs)) then
            error = 'Constraint manager is not initialized'
            return
        end if
        if (size(q) /= size(this%free_dofs) .or. &
            .not. all(ieee_is_finite(q))) then
            error = 'Invalid independent vector'
            return
        end if
        result = this%offset
        if (present(homogeneous)) then
            if (homogeneous) result = 0d0
        end if
        if (this%selection_only) then
            result(this%free_dofs) = q
            call move_alloc(result, x)
            return
        end if
        do i = 1, this%n
            do p = this%transform%row_indices(i), &
                this%transform%row_indices(i+1)-1
                if (.not. add_product(result(i), this%transform%values(p), &
                    q(this%transform%column_indices(p)), value)) then
                    error = 'Constraint arithmetic overflows'
                    return
                end if
                result(i) = value
            end do
        end do
        call move_alloc(result, x)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine reduce_vector(this, full, reduced, error)
        !! Form transform-transpose times a full residual. REDUCED is
        !! unallocated on failure.
        class(constraint_manager), intent(in) :: this
            !! Initialized constraint manager.
        real(real64), intent(in), dimension(:) :: full
            !! Finite full residual in global DOF order.
        real(real64), allocatable, intent(out), dimension(:) :: reduced
            !! Residual in independent coordinates.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        real(real64), allocatable, dimension(:) :: result
        integer :: i, p
        real(real64) :: value
        error = ''
        if (.not. allocated(this%free_dofs)) then
            error = 'Constraint manager is not initialized'
            return
        end if
        if (size(full) /= this%n .or. .not. all(ieee_is_finite(full))) then
            error = 'Invalid full residual'
            return
        end if
        if (this%selection_only) then
            reduced = full(this%free_dofs)
            return
        end if
        allocate(result(size(this%free_dofs)), source=0d0)
        do i = 1, size(result)
            do p = this%transposed%row_indices(i), &
                this%transposed%row_indices(i+1)-1
                if (.not. add_product(result(i), this%transposed%values(p), &
                    full(this%transposed%column_indices(p)), value)) then
                    error = 'Constraint arithmetic overflows'
                    return
                end if
                result(i) = value
            end do
        end do
        call move_alloc(result, reduced)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine reduce_matrix(this, full, reduced, error)
        !! Form transform-transpose * full * transform in CSR. REDUCED has
        !! unallocated components on failure.
        class(constraint_manager), intent(in) :: this
            !! Initialized constraint manager.
        type(csr_matrix), intent(in) :: full
            !! Finite square CSR tangent of full-DOF order.
        type(csr_matrix), intent(out) :: reduced
            !! Tangent in independent coordinates.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        type(csr_matrix) :: product, result
        integer :: nf, i, p, k, row, col
        integer(int64) :: entries
        error = ''
        if (.not. allocated(this%free_dofs)) then
            error = 'Constraint manager is not initialized'
            return
        end if
        if (validate_csr_storage(full) /= 0) then
            error = 'Invalid full tangent CSR matrix'
            return
        end if
        if (size(full,1) /= this%n .or. size(full,2) /= this%n) then
            error = 'Full tangent dimensions do not match constraints'
            return
        end if
        nf = size(this%free_dofs)
        if (nf == 0) then
            reduced = create_empty_csr_matrix(0, 0, 0)
            reduced%row_indices(1) = 1
            return
        end if
        ! Prescribed-only constraints need a submatrix, not sparse products.
        if (this%selection_only) then
            entries = 0_int64
            do i = 1, nf
                row = this%free_dofs(i)
                do p = full%row_indices(row), full%row_indices(row+1)-1
                    if (this%position(full%column_indices(p)) /= 0) &
                        entries = entries+1
                end do
            end do
            if (entries >= int(huge(k),int64)) then
                error = 'Reduced tangent exceeds integer range'
                return
            end if
            result = create_empty_csr_matrix(nf, nf, int(entries))
            result%row_indices(1) = 1
            k = 0
            do i = 1, nf
                row = this%free_dofs(i)
                do p = full%row_indices(row), full%row_indices(row+1)-1
                    col = this%position(full%column_indices(p))
                    if (col == 0) cycle
                    k = k+1
                    result%column_indices(k) = col
                    result%values(k) = full%values(p)
                end do
                result%row_indices(i+1) = k+1
            end do
            reduced = result
            return
        end if
        product = matmul(full, this%transform)
        if (.not. all(ieee_is_finite(product%values))) then
            error = 'Constraint tangent reduction is nonfinite'
            return
        end if
        result = matmul(this%transposed, product)
        if (validate_csr_storage(result) /= 0) then
            error = 'Reduced tangent is invalid or nonfinite'
            return
        end if
        reduced = result
    end subroutine
! ------------------------------------------------------------------------------
    logical function add_product(a, b, c, result) result(valid)
        !! Compute A+B*C with overflow checks before arithmetic; return false
        !! if the result cannot be represented.
        real(real64), intent(in) :: a
            !! Finite accumulated value.
        real(real64), intent(in) :: b
            !! Finite first factor.
        real(real64), intent(in) :: c
            !! Finite second factor.
        real(real64), intent(out) :: result
            !! Computed sum, or zero on failure.
        real(real64) :: product
        valid = .false.
        result = 0d0
        if (abs(c) > 1d0) then
            if (abs(b) > huge(product)/abs(c)) return
        end if
        product = b*c
        if (product > 0d0) then
            if (a > huge(a)-product) return
        else if (product < 0d0) then
            if (a < -huge(a)-product) return
        end if
        result = a+product
        valid = .true.
    end function
! ------------------------------------------------------------------------------
    logical function safe_divide(a, b, result) result(valid)
        !! Divide finite A by nonzero B; return false if the quotient overflows.
        real(real64), intent(in) :: a
            !! Numerator.
        real(real64), intent(in) :: b
            !! Nonzero denominator.
        real(real64), intent(out) :: result
            !! Quotient, or zero on failure.
        valid = .false.
        result = 0d0
        if (abs(b) < 1d0) then
            if (abs(a) > huge(a)*abs(b)) return
        end if
        result = a/b
        valid = .true.
    end function
end module
