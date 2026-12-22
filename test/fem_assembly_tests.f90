! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program fem_assembly_tests
    !! Verify nodal DOF numbering and sparse assembly.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use linalg_sparse, only : csr_matrix, csr_to_dense
    use fem_kernel, only : mesh, cell_triangle, cell_line, cell_tetrahedron, &
        nodal_dof_map, assembly_target, csr_assembler, csr_pattern
    implicit none
    type(mesh) :: model, tetra
    type(nodal_dof_map) :: map, scalar_map, invalid_map
    type(csr_assembler) :: assembler, overflow
    class(assembly_target), allocatable :: polymorphic
    type(csr_matrix) :: matrix
    real(real64), allocatable, dimension(:) :: rhs
    real(real64), allocatable, dimension(:,:) :: dense
    real(real64) :: first(3,3), second(3,3), expected(4,4), nan
    real(real64) :: local3d(12,12), vector3d(12)
    integer, allocatable, dimension(:) :: dofs
    integer :: dof, i
    character(:), allocatable :: error

    ! Two triangles share nodes, with a lower-dimensional boundary cell.
    allocate(model%coordinates(3,4), model%node_ids(4), model%cell_ids(3))
    model%coordinates = 0d0
    model%node_ids = [100_int64, 7_int64, -4_int64, 300_int64]
    model%cell_ids = [10_int64, 20_int64, 30_int64]
    model%cell_types = [cell_triangle, cell_triangle, cell_line]
    model%offsets = [1,4,7,9]
    model%connectivity = [1,2,3, 2,4,3, 1,2]

    call map%cell_dofs(1, dofs, error)
    call require(len(error) > 0 .and. .not. allocated(dofs), &
        'reject uninitialized DOF map')
    call map%initialize(model, 2, error)
    call require(error == '', 'initialize vector DOF map: ' // error)
    call require(map%size() == 8, 'global vector DOF count')
    call map%node_dof(2, 2, dof, error)
    call require(error == '' .and. dof == 4, 'node component numbering')
    call map%cell_dofs(2, dofs, error)
    call require(error == '', 'map triangle DOFs: ' // error)
    call require(all(dofs == [3,4,7,8,5,6]), 'node-major local DOF order')
    call map%cell_dofs(3, dofs, error)
    call require(error == '', 'map boundary cell: ' // error)
    call require(all(dofs == [1,2,3,4]), 'mixed-dimensional boundary cell')
    call map%initialize(model, 0, error)
    call require(len(error) > 0 .and. map%size() == 8, &
        'invalid map initialization preserves old map')
    tetra = model
    tetra%connectivity(1) = 5
    call map%initialize(tetra, 2, error)
    call require(len(error) > 0 .and. map%size() == 8, &
        'invalid mesh preserves old map')
    call map%cell_dofs(1, dofs, error)
    call require(error == '', 'map retained after failed initialization')
    call require(all(dofs == [1,2,3,4,5,6]), 'preserve map connectivity')
    call map%node_dof(2, 3, dof, error)
    call require(len(error) > 0 .and. dof == 0, 'invalid component')
    call map%cell_dofs(4, dofs, error)
    call require(len(error) > 0 .and. .not. allocated(dofs), 'invalid cell')

    tetra = model
    tetra%cell_ids = [99_int64]
    tetra%cell_types = [cell_tetrahedron]
    tetra%offsets = [1,5]
    tetra%connectivity = [4,2,1,3]
    call invalid_map%initialize(tetra, 3, error)
    call require(error == '', 'initialize tetrahedron map: ' // error)
    call invalid_map%cell_dofs(1, dofs, error)
    call require(error == '', 'map tetrahedron: ' // error)
    call require(all(dofs == [10,11,12,4,5,6,1,2,3,7,8,9]), &
        '3D multi-component numbering')

    call scalar_map%initialize(model, 1, error)
    call require(error == '', 'initialize scalar DOF map: ' // error)
    call assembler%add([1], error, vector=[1d0])
    call require(len(error) > 0, 'reject uninitialized assembler')
    call assembler%finalize(matrix, rhs, error)
    call require(len(error) > 0 .and. .not. allocated(rhs), &
        'reject uninitialized finalization')
    local3d = 0d0
    do i = 1, 12
        local3d(i,i) = real(i,real64)
        vector3d(i) = real(i,real64)
    end do
    call assembler%initialize(invalid_map%size(), error)
    call require(error == '', 'initialize 3D vector assembler')
    call assembler%add(dofs, error, matrix=local3d, vector=vector3d)
    call require(error == '', 'add 3D vector element')
    call assembler%finalize(matrix, rhs, error)
    call require(error == '', 'finalize 3D vector element')
    call require(size(matrix%values) == 12, '3D sparse diagonal entries')
    do i = 1, 12
        call require(abs(matrix%get(dofs(i),dofs(i))-real(i,real64)) &
            < 1d-12, '3D matrix component placement')
        call require(abs(rhs(dofs(i))-real(i,real64)) < 1d-12, &
            '3D vector component placement')
    end do
    call assembler%initialize(scalar_map%size(), error)
    call require(error == '', 'initialize CSR assembler: ' // error)

    first = reshape([1d0,4d0,7d0, 2d0,5d0,8d0, 3d0,6d0,9d0], [3,3])
    second = reshape([10d0,40d0,70d0, 20d0,50d0,80d0, &
        30d0,60d0,90d0], [3,3])
    call scalar_map%cell_dofs(1, dofs, error)
    call require(error == '', 'map first triangle')
    call assembler%add(dofs, error, matrix=first, vector=[1d0,2d0,3d0])
    call require(error == '', 'add first element: ' // error)
    call scalar_map%cell_dofs(2, dofs, error)
    call require(error == '', 'map second triangle')
    call assembler%add(dofs, error, matrix=second, vector=[4d0,5d0,6d0])
    call require(error == '', 'add second element: ' // error)
    call assembler%finalize(matrix, rhs, error)
    call require(error == '', 'finalize CSR: ' // error)
    expected = reshape([1d0,4d0,7d0,0d0, 2d0,15d0,78d0,40d0, &
        3d0,36d0,99d0,60d0, 0d0,20d0,80d0,50d0], [4,4])
    dense = csr_to_dense(matrix)
    call require(all(abs(dense-expected) < 1d-12), 'shared-node assembly')
    call require(all(abs(rhs-[1d0,6d0,9d0,5d0]) < 1d-12), &
        'global vector assembly')
    call require(abs(matrix%get(2,3)-36d0) < 1d-12, &
        'CSR entries are coalesced for linalg get')
    do i = 1, 4
        call require(all(matrix%column_indices( &
            matrix%row_indices(i):matrix%row_indices(i+1)-2) < &
            matrix%column_indices( &
            matrix%row_indices(i)+1:matrix%row_indices(i+1)-1)), &
            'CSR columns are sorted and unique')
    end do

    ! Repeat indices deliberately to model identified local DOFs.
    call assembler%add([2,2], error, &
        matrix=reshape([1d0,3d0,2d0,4d0], [2,2]), vector=[1d0,2d0])
    call require(error == '', 'assemble repeated DOFs')
    call assembler%add([1], error, matrix=reshape([-1d0], [1,1]))
    call require(error == '', 'assemble cancelling matrix entry')
    call assembler%finalize(matrix, rhs, error)
    call require(error == '', 'finalize repeated DOFs')
    expected(2,2) = 25d0
    expected(1,1) = 0d0
    dense = csr_to_dense(matrix)
    call require(all(abs(dense-expected) < 1d-12), 'sum repeated DOFs')
    call require(all(abs(rhs-[1d0,9d0,9d0,5d0]) < 1d-12), &
        'sum repeated vector indices')
    call require(matrix%column_indices(matrix%row_indices(1)) == 1 .and. &
        matrix%values(matrix%row_indices(1)) == 0d0, &
        'retain structural zero after cancellation')

    ! Failed additions and reinitialization must not alter a valid snapshot.
    nan = ieee_value(0d0, ieee_quiet_nan)
    call assembler%add([1], error, matrix=reshape([nan], [1,1]))
    call require(len(error) > 0, 'reject nonfinite matrix')
    call assembler%add([1], error, vector=[nan])
    call require(len(error) > 0, 'reject nonfinite vector')
    call assembler%add([0], error, vector=[1d0])
    call require(len(error) > 0, 'reject invalid global DOF')
    call assembler%add([1,2], error, matrix=reshape([1d0], [1,1]))
    call require(len(error) > 0, 'reject wrong local matrix shape')
    call assembler%add([1], error, vector=[1d0,2d0])
    call require(len(error) > 0, 'reject wrong local vector shape')
    call assembler%add([1], error)
    call require(len(error) > 0, 'reject missing contributions')
    call assembler%initialize(-1, error)
    call require(len(error) > 0, 'reject invalid system size')
    call assembler%finalize(matrix, rhs, error)
    call require(error == '', 'finalize after rejected additions')
    dense = csr_to_dense(matrix)
    call require(all(abs(dense-expected) < 1d-12), 'failed add is atomic')
    call require(all(abs(rhs-[1d0,9d0,9d0,5d0]) < 1d-12), &
        'failed add preserves vector')

    call overflow%initialize(1, error)
    call require(error == '', 'initialize overflow test')
    call overflow%add([1], error, vector=[huge(1d0)])
    call require(error == '', 'add finite large vector')
    call overflow%add([1], error, matrix=reshape([2d0], [1,1]), &
        vector=[huge(1d0)])
    call require(len(error) > 0, 'reject vector accumulation overflow')
    call overflow%finalize(matrix, rhs, error)
    call require(error == '' .and. size(matrix%values) == 0, &
        'overflow does not add matrix contribution')
    call require(rhs(1) == huge(1d0), 'overflow does not change vector')
    call overflow%initialize(1, error)
    call require(error == '', 'reset overflow test')
    call overflow%add([1], error, vector=[-huge(1d0)])
    call require(error == '', 'add finite negative vector')
    call overflow%add([1], error, vector=[-huge(1d0)])
    call require(len(error) > 0, 'reject negative accumulation overflow')
    call overflow%initialize(1, error)
    call require(error == '', 'reset overflow test')
    call overflow%add([1], error, matrix=reshape([huge(1d0)], [1,1]))
    call require(error == '', 'add finite large matrix')
    call overflow%add([1], error, matrix=reshape([huge(1d0)], [1,1]))
    call require(error == '', 'add second finite large matrix')
    call overflow%finalize(matrix, rhs, error)
    call require(len(error) > 0 .and. .not. allocated(matrix%values) &
        .and. .not. allocated(rhs), 'report matrix accumulation overflow')

    allocate(csr_assembler :: polymorphic)
    call polymorphic%initialize(1, error)
    call require(error == '', 'polymorphic initialize')
    call polymorphic%add([1], error, vector=[2d0])
    call require(error == '', 'polymorphic add')
    select type (polymorphic)
    type is (csr_assembler)
        call polymorphic%finalize(matrix, rhs, error)
        call require(error == '', 'polymorphic CSR finalize')
        call require(size(matrix%values) == 0 .and. size(rhs) == 1, &
            'empty CSR with vector-only contribution')
        call require(abs(rhs(1)-2d0) < 1d-12, 'vector-only contribution')
    class default
        call require(.false., 'preserve dynamic assembler type')
    end select
    call assembler%initialize(0, error)
    call require(error == '', 'initialize empty system')
    call assembler%finalize(matrix, rhs, error)
    call require(error == '', 'finalize empty system')
    call require(size(matrix%row_indices) == 1 .and. &
        matrix%row_indices(1) == 1 .and. size(rhs) == 0, 'empty CSR system')
    call test_pattern()
contains
! ------------------------------------------------------------------------------
    subroutine test_pattern()
        !! Compare fixed-pattern and triplet assembly, pattern reuse, cell
        !! coloring, and rejection of entries outside the pattern.
        type(nodal_dof_map) :: dof_map
        type(mesh) :: changed
        type(csr_pattern) :: pattern
        type(csr_assembler) :: fixed, triplets
        type(csr_matrix) :: fixed_matrix, triplet_matrix, scattered
        real(real64), allocatable, dimension(:) :: fixed_rhs, triplet_rhs
        real(real64), allocatable, dimension(:,:) :: before, after
        real(real64) :: local(6,6)
        integer, allocatable, dimension(:) :: cell_dofs
        integer :: cell, color, first, last, k, visits(2), touched(8)
        logical :: valid

        call fixed%initialize_with_pattern(pattern, error)
        call require(len(error) > 0, 'reject unconstructed pattern')
        call dof_map%initialize(model, 2, error)
        call require(error == '', 'initialize pattern map: ' // error)
        call dof_map%update_pattern(model, 2, pattern, error)
        call require(error == '', 'construct pattern: ' // error)
        call dof_map%update_pattern(model, 2, pattern, error)
        call require(error == '' .and. pattern%revision() == 1, &
            'reuse unchanged pattern')

        call fixed%initialize_with_pattern(pattern, error)
        call require(error == '', 'initialize fixed assembler: ' // error)
        call triplets%initialize(dof_map%size(), error)
        call require(error == '', 'initialize triplet assembler: ' // error)
        scattered = pattern%create_matrix()
        do cell = 1, 2
            call dof_map%cell_dofs(cell, cell_dofs, error)
            call require(error == '', 'pattern cell DOFs: ' // error)
            local = reshape([(real(k+100*cell,real64), k = 1, 36)], [6,6])
            local(1,2) = 0d0
            call fixed%add(cell_dofs, error, local, local(:,1))
            call require(error == '', 'add to fixed pattern: ' // error)
            call triplets%add(cell_dofs, error, local, local(:,1))
            call require(error == '', 'add triplets: ' // error)
            call pattern%scatter(cell_dofs, local, scattered%values, valid)
            call require(valid, 'scatter into pattern')
        end do
        call fixed%add([1,7], error, reshape([1d0,1d0,1d0,1d0], [2,2]))
        call require(len(error) > 0, 'reject entry outside pattern')
        call fixed%finalize(fixed_matrix, fixed_rhs, error)
        call require(error == '', 'finalize fixed pattern: ' // error)
        call triplets%finalize(triplet_matrix, triplet_rhs, error)
        call require(error == '', 'finalize triplets: ' // error)
        before = csr_to_dense(fixed_matrix)
        after = csr_to_dense(triplet_matrix)
        call require(all(before == after) .and. all(fixed_rhs == triplet_rhs), &
            'fixed pattern matches triplet assembly')
        call require(all(scattered%values == fixed_matrix%values), &
            'scatter matches fixed assembly')
        do k = 1, size(fixed_matrix%row_indices)-1
            first = fixed_matrix%row_indices(k)
            last = fixed_matrix%row_indices(k+1)-1
            call require(all(fixed_matrix%column_indices(first+1:last) > &
                fixed_matrix%column_indices(first:last-1)), 'sorted columns')
        end do

        visits = 0
        do color = 1, pattern%color_count()
            touched = 0
            call pattern%color_range(color, first, last)
            do k = first, last
                cell = pattern%colored_cell(k)
                visits(cell) = visits(cell)+1
                call dof_map%cell_dofs(cell, cell_dofs, error)
                touched(cell_dofs) = touched(cell_dofs)+1
            end do
            call require(all(touched <= 1), 'cells of one color are disjoint')
        end do
        call require(all(visits == 1), 'every cell has one color')

        ! Changed connectivity must invalidate the cached structure.
        changed = model
        changed%connectivity(1:6) = [1,2,4, 1,4,3]
        call dof_map%initialize(changed, 2, error)
        call require(error == '', 'initialize changed map: ' // error)
        call dof_map%update_pattern(changed, 2, pattern, error)
        call require(error == '' .and. pattern%revision() == 2, &
            'rebuild changed pattern')
        call fixed%initialize_with_pattern(pattern, error)
        call require(error == '', 'reinitialize fixed assembler: ' // error)
        call fixed%add([1,7], error, reshape([1d0,1d0,1d0,1d0], [2,2]))
        call require(error == '', 'accept entry in changed pattern: ' // error)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine require(condition, message)
        !! Stop the test with a diagnostic when the assertion fails.
        logical, intent(in) :: condition
            !! Assertion to check.
        character(*), intent(in) :: message
            !! Failure description.
        if (.not. condition) then
            write(*, '(a)') 'FAIL: ' // message
            error stop 1
        end if
    end subroutine
end program
