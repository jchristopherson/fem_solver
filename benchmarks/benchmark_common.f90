! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module benchmark_common
    !! Shared mesh, constraint, validation, and timing utilities for benchmarks.
    use iso_fortran_env, only : real64, int64
    use omp_lib, only : omp_get_max_threads
    use fem_kernel, only : mesh, constraint_manager, cell_line, &
        cell_quadrilateral, cell_quadrilateral8, cell_hexahedron20, &
        reference_element, create_element
    use fem_physics, only : beam_section
    implicit none
    private
    public :: benchmark_size, make_grid, make_beam, fixed_constraints
    public :: make_section, check, require, timestamp, print_header, print_time
contains
! ------------------------------------------------------------------------------
    integer function benchmark_size(default, maximum) result(n)
        !! Read the optional mesh subdivision argument.
        integer, intent(in) :: default
            !! Subdivision count used when no argument is supplied.
        integer, optional, intent(in) :: maximum
            !! Largest allowed subdivision count; defaults to 80.
        character(64) :: text
        integer :: status, limit

        n = default
        limit = 80
        if (present(maximum)) limit = maximum
        if (command_argument_count() > 1) error stop 'Expected at most one size argument'
        if (command_argument_count() == 1) then
            call get_command_argument(1,text,status=status)
            if (status /= 0) error stop 'Cannot read size argument'
            read(text,*,iostat=status) n
            if (status /= 0) error stop 'Size must be an integer'
        end if
        if (n < 1 .or. n > limit) then
            write(*,'(a,i0)') 'Size must be between 1 and ',limit
            error stop 1
        end if
    end function
! ------------------------------------------------------------------------------
    subroutine make_grid(model, nx, ny, nz, kind)
        !! Create a structured Q4, Q8, or H20 grid over the unit domain.
        type(mesh), intent(out) :: model
            !! Generated mesh with external IDs in node/cell order.
        integer, intent(in) :: nx
            !! Number of cells in x.
        integer, intent(in) :: ny
            !! Number of cells in y.
        integer, intent(in) :: nz
            !! Number of cells in z, or one for a planar grid.
        integer, intent(in) :: kind
            !! Supported reference cell type.
        class(reference_element), allocatable :: element
        real(real64), allocatable :: reference(:,:)
        integer, allocatable :: lookup(:,:,:)
        integer :: stride, dim, izmax, i, j, k, ix, iy, iz, a, cell, nn, nodes
        character(:), allocatable :: error

        dim = 2
        stride = 2
        if (kind == cell_quadrilateral) stride = 1
        if (kind == cell_hexahedron20) dim = 3
        if (kind /= cell_quadrilateral .and. kind /= cell_quadrilateral8 .and. &
            kind /= cell_hexahedron20) error stop 'Unsupported benchmark grid'
        if (min(nx,ny,nz) < 1 .or. (dim == 2 .and. nz /= 1)) &
            error stop 'Invalid benchmark grid dimensions'
        izmax = 0
        if (dim == 3) izmax = stride*nz
        allocate(lookup(0:stride*nx,0:stride*ny,0:izmax),source=0)
        nodes = 0
        do k = 0, izmax
            do j = 0, stride*ny
                do i = 0, stride*nx
                    if (stride == 2) then
                        if (mod(i,2)+mod(j,2)+mod(k,2) > 1) cycle
                    end if
                    nodes = nodes+1
                    lookup(i,j,k) = nodes
                end do
            end do
        end do
        allocate(model%coordinates(3,nodes),model%node_ids(nodes))
        do k = 0, izmax
            do j = 0, stride*ny
                do i = 0, stride*nx
                    a = lookup(i,j,k)
                    if (a == 0) cycle
                    model%coordinates(:,a) = [real(i,real64)/(stride*nx), &
                        real(j,real64)/(stride*ny),real(k,real64)/(stride*nz)]
                    model%node_ids(a) = int(a,int64)
                end do
            end do
        end do
        call create_element(kind,element,error)
        call check(error)
        call element%reference_nodes(reference)
        nn = element%node_count()
        allocate(model%cell_ids(nx*ny*nz),model%cell_types(nx*ny*nz), &
            model%offsets(nx*ny*nz+1), &
            model%connectivity(nn*nx*ny*nz))
        cell = 0
        do k = 0, nz-1
            do j = 0, ny-1
                do i = 0, nx-1
                    cell = cell+1
                    model%cell_ids(cell) = int(cell,int64)
                    model%cell_types(cell) = kind
                    model%offsets(cell) = 1+nn*(cell-1)
                    do a = 1, nn
                        ix = stride*i+nint((reference(1,a)+1d0)*stride/2d0)
                        iy = stride*j+nint((reference(2,a)+1d0)*stride/2d0)
                        iz = 0
                        if (dim == 3) iz = stride*k+ &
                            nint((reference(3,a)+1d0)*stride/2d0)
                        model%connectivity(nn*(cell-1)+a) = lookup(ix,iy,iz)
                    end do
                end do
            end do
        end do
        model%offsets(cell+1) = nn*cell+1
    end subroutine
! ------------------------------------------------------------------------------
    subroutine make_beam(model, n)
        !! Create a unit-length beam mesh in the global x direction.
        type(mesh), intent(out) :: model
            !! Straight line mesh.
        integer, intent(in) :: n
            !! Number of line elements.
        integer :: i

        allocate(model%coordinates(3,n+1),model%node_ids(n+1), &
            model%cell_ids(n),model%cell_types(n),model%offsets(n+1), &
            model%connectivity(2*n))
        do i = 1, n+1
            model%coordinates(:,i) = [real(i-1,real64)/n,0d0,0d0]
            model%node_ids(i) = int(i,int64)
        end do
        do i = 1, n
            model%cell_ids(i) = int(i,int64)
            model%cell_types(i) = cell_line
            model%offsets(i) = 2*i-1
            model%connectivity(2*i-1:2*i) = [i,i+1]
        end do
        model%offsets(n+1) = 2*n+1
    end subroutine
! ------------------------------------------------------------------------------
    function make_section() result(section)
        !! Return a dimensionless Timoshenko beam section.
        type(beam_section) :: section
            !! Positive elastic and geometric section properties.

        section%young = 100d0
        section%shear = 40d0
        section%area = 0.1d0
        section%iy = 0.001d0
        section%iz = 0.001d0
        section%torsion_constant = 0.002d0
        section%shear_area_y = 0.08d0
        section%shear_area_z = 0.08d0
        section%orientation = [0d0,0d0,1d0]
    end function
! ------------------------------------------------------------------------------
    subroutine fixed_constraints(mask, values, constraints)
        !! Initialize fixed-value constraints from a full-DOF mask.
        logical, intent(in) :: mask(:)
            !! True for prescribed DOFs.
        real(real64), intent(in) :: values(:)
            !! Full-DOF prescribed values.
        type(constraint_manager), intent(out) :: constraints
            !! Initialized constraint manager.
        integer, allocatable :: slaves(:), rows(:)
        real(real64), allocatable :: offsets(:)
        integer :: i, j, count_fixed
        character(:), allocatable :: error

        if (size(mask) /= size(values)) error stop 'Invalid benchmark constraint data'
        count_fixed = count(mask)
        allocate(slaves(count_fixed),offsets(count_fixed),rows(count_fixed+1))
        rows = 1
        j = 0
        do i = 1, size(mask)
            if (.not. mask(i)) cycle
            j = j+1
            slaves(j) = i
            offsets(j) = values(i)
        end do
        call constraints%initialize_relations(size(mask),slaves,offsets,rows, &
            [integer ::],[real(real64) ::],error)
        call check(error)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine check(error)
        !! Abort a benchmark when an operation reports an error.
        character(*), intent(in) :: error
            !! Empty on success, otherwise a diagnostic.
        if (len(error) /= 0) then
            write(*,'(a)') error
            error stop 1
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine require(condition, message)
        !! Abort a benchmark when its numerical check fails.
        logical, intent(in) :: condition
            !! Numerical check result.
        character(*), intent(in) :: message
            !! Failure description.
        if (.not. condition) then
            write(*,'(a)') message
            error stop 1
        end if
    end subroutine
! ------------------------------------------------------------------------------
    real(real64) function timestamp() result(seconds)
        !! Return wall-clock time in seconds using the int64 system clock.
        integer(int64) :: count, rate

        call system_clock(count,rate)
        if (rate <= 0_int64) error stop 'No system wall clock is available'
        seconds = real(count,real64)/real(rate,real64)
    end function
! ------------------------------------------------------------------------------
    subroutine print_header(name, n, nodes, cells)
        !! Print benchmark identity and problem dimensions.
        character(*), intent(in) :: name
            !! Benchmark name.
        integer, intent(in) :: n
            !! Mesh subdivision count.
        integer, intent(in) :: nodes
            !! Number of nodes.
        integer, intent(in) :: cells
            !! Number of volume or structural elements.
        integer(int64) :: rate

        call system_clock(count_rate=rate)
        write(*,'(a,a)') 'benchmark=',name
        write(*,'(a,i0)') 'size=',n
        write(*,'(a,i0)') 'nodes=',nodes
        write(*,'(a,i0)') 'cells=',cells
        write(*,'(a,i0)') 'omp_max_threads=',omp_get_max_threads()
        write(*,'(a,i0)') 'clock_ticks_per_second=',rate
    end subroutine
! ------------------------------------------------------------------------------
    subroutine print_time(name, seconds)
        !! Print a measured wall-clock phase in seconds.
        character(*), intent(in) :: name
            !! Phase label.
        real(real64), intent(in) :: seconds
            !! Wall-clock duration.
        write(*,'(a,a,es16.8)') trim(name),'_s=',seconds
    end subroutine
end module
