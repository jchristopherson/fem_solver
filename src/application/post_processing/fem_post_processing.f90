! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_post_processing
    !! Recover weighted cell and nodal averages from quadrature samples.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use fem_mesh, only : mesh, cell_dimension
    implicit none
    private
    public :: average_quadrature_samples
contains
! ------------------------------------------------------------------------------
    subroutine average_quadrature_samples(model, cell_ids, weights, samples, &
        cells, nodes, cell_valid, node_valid, error)
        !! Average samples per cell, then average adjacent cells by measure.
        !! All sampled cells must have the same topological dimension.
        !! Missing cells and nodes have zero values and a zero validity flag.
        !! On failure the output arrays are unallocated and error is nonempty.
        type(mesh), intent(in) :: model
            !! Mesh owning the sample cell IDs.
        integer(int64), intent(in), dimension(:) :: cell_ids
            !! External cell ID for each quadrature sample.
        real(real64), intent(in), dimension(:) :: weights
            !! Positive physical quadrature weights.
        real(real64), intent(in), dimension(:,:) :: samples
            !! Sample components by quadrature point.
        real(real64), allocatable, intent(out), dimension(:,:) :: cells
            !! Averaged components in mesh cell order.
        real(real64), allocatable, intent(out), dimension(:,:) :: nodes
            !! Measure-weighted components in mesh node order.
        real(real64), allocatable, intent(out), dimension(:) :: cell_valid
            !! One for cells with samples, otherwise zero.
        real(real64), allocatable, intent(out), dimension(:) :: node_valid
            !! One for nodes adjacent to sampled cells, otherwise zero.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), allocatable, dimension(:,:) :: cell_result, node_result
        real(real64), allocatable, dimension(:) :: measures, node_measures
        real(real64), allocatable, dimension(:) :: cv, nv
        integer, allocatable, dimension(:) :: cell_table
        integer :: i, cell, j, node, nc, nn, dimension, slot, table_size, stat
        character(512) :: message

        call model%validate(error)
        if (len(error) /= 0) return
        if (size(samples,1) == 0 .or. size(samples,2) /= size(weights) .or. &
            size(cell_ids) /= size(weights) .or. size(weights) == 0) then
            error = 'Quadrature sample dimensions are inconsistent'
            return
        end if
        if (.not. all(ieee_is_finite(weights)) .or. &
            .not. all(ieee_is_finite(samples))) then
            error = 'Quadrature samples and weights must be finite'
            return
        end if
        if (any(weights <= 0d0)) then
            error = 'Quadrature weights must be positive'
            return
        end if
        nc = size(model%cell_ids)
        nn = size(model%node_ids)
        if (nc > (huge(nc)-1)/2) then
            error = 'Quadrature cell lookup exceeds integer range'
            return
        end if
        table_size = 2*nc+1
        allocate(cell_table(table_size),stat=stat,errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate quadrature cell lookup: '//trim(message)
            return
        end if
        cell_table = 0
        do cell = 1, nc
            slot = int(modulo(model%cell_ids(cell),int(table_size,int64)))+1
            do while (cell_table(slot) /= 0)
                if (model%cell_ids(abs(cell_table(slot))) == &
                    model%cell_ids(cell)) exit
                slot = mod(slot,table_size)+1
            end do
            if (cell_table(slot) == 0) then
                cell_table(slot) = cell
            else
                cell_table(slot) = -abs(cell_table(slot))
            end if
        end do
        allocate(cell_result(size(samples,1),nc), &
            node_result(size(samples,1),nn), measures(nc), &
            node_measures(nn),cv(nc),nv(nn))
        cell_result = 0d0
        node_result = 0d0
        measures = 0d0
        node_measures = 0d0
        cv = 0d0
        nv = 0d0
        dimension = -1
        do i = 1, size(weights)
            slot = int(modulo(cell_ids(i),int(table_size,int64)))+1
            do while (cell_table(slot) /= 0)
                cell = abs(cell_table(slot))
                if (model%cell_ids(cell) == cell_ids(i)) exit
                slot = mod(slot,table_size)+1
            end do
            if (cell_table(slot) <= 0) then
                error = 'Quadrature cell ID is missing or ambiguous'
                return
            end if
            cell = cell_table(slot)
            if (dimension < 0) &
                dimension = cell_dimension(model%cell_types(cell))
            if (cell_dimension(model%cell_types(cell)) /= dimension) then
                error = 'Sampled cells must have the same dimension'
                return
            end if
            measures(cell) = measures(cell) + weights(i)
            cell_result(:,cell) = cell_result(:,cell) + weights(i)*samples(:,i)
        end do
        if (.not. all(ieee_is_finite(measures)) .or. &
            .not. all(ieee_is_finite(cell_result))) then
            error = 'Quadrature cell averages exceed the finite range'
            return
        end if
        do cell = 1, nc
            if (measures(cell) <= 0d0) cycle
            cell_result(:,cell) = cell_result(:,cell)/measures(cell)
            cv(cell) = 1d0
            do j = model%offsets(cell), model%offsets(cell+1)-1
                node = model%connectivity(j)
                node_measures(node) = node_measures(node) + measures(cell)
                node_result(:,node) = node_result(:,node) + &
                    measures(cell)*cell_result(:,cell)
            end do
        end do
        if (.not. all(ieee_is_finite(node_measures)) .or. &
            .not. all(ieee_is_finite(node_result)) .or. &
            .not. all(ieee_is_finite(cell_result))) then
            error = 'Quadrature nodal averages exceed the finite range'
            return
        end if
        do node = 1, nn
            if (node_measures(node) <= 0d0) cycle
            node_result(:,node) = node_result(:,node)/node_measures(node)
            nv(node) = 1d0
        end do
        if (.not. all(ieee_is_finite(node_result))) then
            error = 'Quadrature nodal averages exceed the finite range'
            return
        end if
        call move_alloc(cell_result,cells)
        call move_alloc(node_result,nodes)
        call move_alloc(cv,cell_valid)
        call move_alloc(nv,node_valid)
    end subroutine
end module
