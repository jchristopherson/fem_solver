! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_dirichlet
    !! Translation and elimination of prescribed nodal DOFs.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use fem_mesh, only : mesh
    use fem_assembly, only : nodal_dof_map
    use fem_boundary_conditions, only : dirichlet_condition
    use linalg_sparse, only : csr_matrix, create_empty_csr_matrix, &
        validate_csr_storage, size
    implicit none
    private
    public :: collect_dirichlet_dofs
    public :: apply_dirichlet_dofs

contains
! ------------------------------------------------------------------------------
    subroutine collect_dirichlet_dofs(model, map, field_name, conditions, &
        time, dofs, values, error)
        !! Resolve conditions for one named nodal field. Identical repeated
        !! prescriptions are coalesced; conflicting ones are rejected.
        !! Outputs are unallocated on failure.
        type(mesh), intent(in) :: model
            !! Mesh whose node ordering is used by the map.
        type(nodal_dof_map), intent(in) :: map
            !! Initialized map for the same mesh and one named field.
        character(*), intent(in) :: field_name
            !! Nonempty field name matched against every condition.
        type(dirichlet_condition), intent(in), dimension(:) :: conditions
            !! Conditions for the field, possibly empty.
        real(real64), intent(in) :: time
            !! Finite evaluation time.
        integer, allocatable, intent(out), dimension(:) :: dofs
            !! Unique prescribed global DOFs, in ascending order.
        real(real64), allocatable, intent(out), dimension(:) :: values
            !! Prescribed values corresponding to DOFS.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        logical, allocatable, dimension(:) :: fixed
        real(real64), allocatable, dimension(:) :: prescribed
        integer, allocatable, dimension(:) :: result_dofs, table
        real(real64), allocatable, dimension(:) :: result_values
        integer :: i, j, node, dof, n, k, stat, slot, table_size
        real(real64) :: value
        character(512) :: message
        character(:), allocatable :: local_error

        call model%validate(error)
        if (len(error) /= 0) return
        if (len_trim(field_name) == 0 .or. .not. ieee_is_finite(time)) then
            error = 'Field name and time must be valid'
            return
        end if
        n = size(model%node_ids)
        if (n == 0) then
            error = 'Dirichlet mapping requires at least one node'
            return
        end if
        if (n > (huge(n)-1)/2) then
            error = 'Node count exceeds Dirichlet lookup capacity'
            return
        end if
        call map%node_dof(n, 1, dof, error)
        if (len(error) /= 0) return
        call map%node_dof(n+1, 1, dof, local_error)
        if (len(local_error) == 0) then
            error = 'DOF map node count does not match mesh'
            return
        end if
        table_size = 2*n+1
        allocate(fixed(map%size()), prescribed(map%size()), table(table_size), &
            stat=stat, errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate Dirichlet mapping: ' // trim(message)
            return
        end if
        fixed = .false.
        prescribed = 0d0
        table = 0
        do i = 1, n
            slot = int(modulo(model%node_ids(i), int(table_size, int64)))+1
            do while (table(slot) /= 0)
                node = abs(table(slot))
                if (model%node_ids(node) == model%node_ids(i)) exit
                slot = mod(slot, table_size)+1
            end do
            if (table(slot) == 0) then
                table(slot) = i
            else
                table(slot) = -abs(table(slot))
            end if
        end do
        do i = 1, size(conditions)
            call conditions(i)%validate(error)
            if (len(error) /= 0) return
            if (trim(conditions(i)%field_name) /= trim(field_name)) then
                error = 'Dirichlet condition field does not match the map field'
                return
            end if
            do j = 1, size(conditions(i)%target_ids)
                slot = int(modulo(conditions(i)%target_ids(j), &
                    int(table_size, int64)))+1
                do while (table(slot) /= 0)
                    node = abs(table(slot))
                    if (model%node_ids(node) == &
                        conditions(i)%target_ids(j)) exit
                    slot = mod(slot, table_size)+1
                end do
                if (table(slot) <= 0) then
                    error = 'Dirichlet node ID is missing or ambiguous'
                    return
                end if
                node = table(slot)
                call map%node_dof(node, conditions(i)%component, dof, error)
                if (len(error) /= 0) return
                if (.not. all(ieee_is_finite(model%coordinates(:,node)))) then
                    error = 'Dirichlet node coordinates must be finite'
                    return
                end if
                value = conditions(i)%value%evaluate( &
                    model%coordinates(:,node), time)
                if (.not. ieee_is_finite(value)) then
                    error = 'Dirichlet value must be finite'
                    return
                end if
                if (fixed(dof)) then
                    if (prescribed(dof) /= value) then
                        error = 'Conflicting Dirichlet values for a DOF'
                        return
                    end if
                end if
                fixed(dof) = .true.
                prescribed(dof) = value
            end do
        end do
        allocate(result_dofs(count(fixed)), result_values(count(fixed)), &
            stat=stat, errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate prescribed DOFs: ' // trim(message)
            return
        end if
        k = 0
        do i = 1, size(fixed)
            if (.not. fixed(i)) cycle
            k = k+1
            result_dofs(k) = i
            result_values(k) = prescribed(i)
        end do
        call move_alloc(result_dofs, dofs)
        call move_alloc(result_values, values)
        error = ''
    end subroutine
! ------------------------------------------------------------------------------
    subroutine apply_dirichlet_dofs(matrix, rhs, dofs, values, &
        constrained_matrix, constrained_rhs, error)
        !! Eliminate prescribed columns and replace their rows by identity.
        !! Inputs are preserved; outputs are unallocated on failure.
        type(csr_matrix), intent(in) :: matrix
            !! Nonempty finite square CSR matrix with unique columns per row.
        real(real64), intent(in), dimension(:) :: rhs
            !! Finite right-hand side.
        integer, intent(in), dimension(:) :: dofs
            !! One-based prescribed DOFs; may be empty or repeated.
        real(real64), intent(in), dimension(:) :: values
            !! Finite prescribed values; duplicates must agree exactly.
        type(csr_matrix), intent(out) :: constrained_matrix
            !! Independent matrix with constrained rows and columns eliminated.
        real(real64), allocatable, intent(out), dimension(:) :: constrained_rhs
            !! Adjusted RHS, with prescribed values in constrained rows.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        type(csr_matrix) :: result
        logical, allocatable, dimension(:) :: fixed
        real(real64), allocatable, dimension(:) :: prescribed, b
        integer :: n, i, j, p, k, stat
        integer(int64) :: entries
        real(real64) :: product, adjusted
        character(512) :: message

        error = ''
        if (validate_csr_storage(matrix) /= 0) then
            error = 'Invalid CSR matrix'
            return
        end if
        n = size(matrix, 1)
        if (size(matrix, 2) /= n .or. size(rhs) /= n) then
            error = 'Linear system dimensions do not match'
            return
        end if
        if (size(dofs) /= size(values)) then
            error = 'Prescribed DOF and value counts do not match'
            return
        end if
        if (.not. all(ieee_is_finite(rhs)) .or. &
            .not. all(ieee_is_finite(values))) then
            error = 'Linear system and prescribed values must be finite'
            return
        end if
        allocate(fixed(n), prescribed(n), b(n), stat=stat, errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate constraint workspace: ' // trim(message)
            return
        end if
        fixed = .false.
        prescribed = 0d0
        do i = 1, size(dofs)
            j = dofs(i)
            if (j < 1 .or. j > n) then
                error = 'Prescribed DOF is outside the system'
                return
            end if
            if (fixed(j)) then
                if (prescribed(j) /= values(i)) then
                    error = 'Conflicting Dirichlet values for a DOF'
                    return
                end if
            end if
            fixed(j) = .true.
            prescribed(j) = values(i)
        end do

        entries = int(count(fixed), int64)
        b = rhs
        do i = 1, n
            if (fixed(i)) then
                b(i) = prescribed(i)
                cycle
            end if
            do p = matrix%row_indices(i), matrix%row_indices(i+1)-1
                j = matrix%column_indices(p)
                if (.not. fixed(j)) then
                    entries = entries+1
                    cycle
                end if
                if (abs(prescribed(j)) > 1d0) then
                    if (abs(matrix%values(p)) > &
                        huge(product)/abs(prescribed(j))) then
                        error = 'Dirichlet RHS adjustment overflows'
                        return
                    end if
                end if
                product = matrix%values(p)*prescribed(j)
                if (product < 0d0) then
                    if (b(i) > huge(adjusted)+product) then
                        error = 'Dirichlet RHS adjustment overflows'
                        return
                    end if
                else if (product > 0d0) then
                    if (b(i) < -huge(adjusted)+product) then
                        error = 'Dirichlet RHS adjustment overflows'
                        return
                    end if
                end if
                b(i) = b(i)-product
            end do
        end do
        if (entries >= int(huge(k), int64)) then
            error = 'Constrained matrix exceeds supported integer range'
            return
        end if
        result = create_empty_csr_matrix(n, n, int(entries))
        result%row_indices(1) = 1
        k = 0
        do i = 1, n
            if (fixed(i)) then
                k = k+1
                result%column_indices(k) = i
                result%values(k) = 1d0
            else
                do p = matrix%row_indices(i), matrix%row_indices(i+1)-1
                    j = matrix%column_indices(p)
                    if (fixed(j)) cycle
                    k = k+1
                    result%column_indices(k) = j
                    result%values(k) = matrix%values(p)
                end do
            end if
            result%row_indices(i+1) = k+1
        end do
        constrained_matrix = result
        call move_alloc(b, constrained_rhs)
    end subroutine
end module
