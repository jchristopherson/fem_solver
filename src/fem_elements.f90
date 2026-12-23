! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_elements
    !! Extensible reference elements and standard Lagrange shape functions.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use autodiff_dual_numbers, only : dual, operator(+), operator(-), &
        operator(*), operator(/), assignment(=)
    use fem_mesh, only : cell_dimension, cell_node_count, cell_line, &
        cell_line3, cell_triangle, &
        cell_triangle6, cell_quadrilateral, cell_quadrilateral8, &
        cell_quadrilateral9, cell_tetrahedron, cell_tetrahedron10, &
        cell_hexahedron, cell_hexahedron20, cell_wedge, cell_pyramid
    implicit none
    private
    public :: reference_element
    public :: create_element

    type, abstract :: reference_element
        !! Reference-cell interpolation independent of physics and geometry.
    contains
        procedure(element_integer), deferred :: cell_type
        procedure(element_integer), deferred :: dimension
        procedure(element_integer), deferred :: node_count
        procedure(element_nodes), deferred :: reference_nodes
        procedure(element_evaluate), deferred :: evaluate
    end type

    type, extends(reference_element) :: standard_element
        !! Built-in Lagrange reference element identified by its cell type.
        private
        integer :: kind
            !! Kernel cell type selecting the interpolation.
    contains
        procedure :: cell_type => standard_type
        procedure :: dimension => standard_dimension
        procedure :: node_count => standard_node_count
        procedure :: reference_nodes => standard_nodes
        procedure :: evaluate => standard_evaluate
    end type

    abstract interface
        integer function element_integer(this)
            !! Return the element's mesh type, dimension or node count.
            import :: reference_element
            class(reference_element), intent(in) :: this
                !! Reference element implementation.
        end function
        subroutine element_nodes(this, nodes)
            !! Return reference coordinates in connectivity order.
            import :: reference_element, real64
            class(reference_element), intent(in) :: this
                !! Reference element implementation.
            real(real64), allocatable, intent(out), dimension(:,:) :: nodes
                !! Coordinates with shape (dimension, node count).
        end subroutine
        subroutine element_evaluate(this, position, values, error, gradients)
            !! Evaluate shape functions and optional reference derivatives.
            !! On failure, return a nonempty error and unallocated outputs.
            import :: reference_element, real64
            class(reference_element), intent(in) :: this
                !! Reference element implementation.
            real(real64), intent(in), dimension(:) :: position
                !! Reference position, of length dimension.
            real(real64), allocatable, intent(out), dimension(:) :: values
                !! Shape values, in mesh connectivity order.
            character(:), allocatable, intent(out) :: error
                !! Empty on success, otherwise a description of the failure.
            real(real64), allocatable, optional, intent(out), &
                dimension(:,:) :: gradients
                !! Reference gradients, shape (node count, dimension).
        end subroutine
    end interface
contains
! ------------------------------------------------------------------------------
    subroutine create_element(kind, element, error)
        !! Construct an element for a supported 1D, 2D or 3D mesh cell type.
        !! Unsupported types return an unallocated element and a nonempty error.
        integer, intent(in) :: kind
            !! One of the supported mesh cell type identifiers.
        class(reference_element), allocatable, intent(out) :: element
            !! Allocated standard element on success.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        error = ''
        select case (kind)
        case (cell_line, cell_line3, cell_triangle, cell_triangle6, &
            cell_quadrilateral, &
            cell_quadrilateral8, cell_quadrilateral9, cell_tetrahedron, &
            cell_tetrahedron10, cell_hexahedron, cell_hexahedron20, &
            cell_wedge, cell_pyramid)
            allocate(standard_element :: element)
            select type (element)
            type is (standard_element)
                element%kind = kind
            end select
        case default
            error = 'Unsupported reference element type'
        end select
    end subroutine
! ------------------------------------------------------------------------------
    integer function standard_type(this) result(kind)
        !! Return the element's mesh cell identifier.
        class(standard_element), intent(in) :: this
            !! Standard reference element.
        kind = this%kind
    end function
! ------------------------------------------------------------------------------
    integer function standard_dimension(this) result(n)
        !! Return the reference element dimension.
        class(standard_element), intent(in) :: this
            !! Standard reference element.
        n = cell_dimension(this%kind)
    end function
! ------------------------------------------------------------------------------
    integer function standard_node_count(this) result(n)
        !! Return the number of element nodes.
        class(standard_element), intent(in) :: this
            !! Standard reference element.
        n = cell_node_count(this%kind)
    end function
! ------------------------------------------------------------------------------
    subroutine standard_nodes(this, nodes)
        !! Return reference coordinates with shape (dimension, node count).
        class(standard_element), intent(in) :: this
            !! Standard reference element.
        real(real64), allocatable, intent(out), dimension(:,:) :: nodes
            !! Reference coordinates in connectivity order.
        integer :: dim, n
        dim = this%dimension()
        n = this%node_count()
        allocate(nodes(dim, n))
        select case (this%kind)
        case (cell_line, cell_line3)
            nodes(1,1:2) = [-1d0, 1d0]
            if (n == 3) nodes(1,3) = 0d0
        case (cell_triangle, cell_triangle6)
            nodes(:,1:3) = reshape([0d0,0d0, 1d0,0d0, 0d0,1d0], [2,3])
            if (n == 6) nodes(:,4:6) = reshape([ &
                0.5d0,0d0, 0.5d0,0.5d0, 0d0,0.5d0], [2,3])
        case (cell_quadrilateral, cell_quadrilateral8, cell_quadrilateral9)
            nodes(:,1:4) = reshape([ &
                -1d0,-1d0, 1d0,-1d0, 1d0,1d0, -1d0,1d0], [2,4])
            if (n >= 8) nodes(:,5:8) = reshape([ &
                0d0,-1d0, 1d0,0d0, 0d0,1d0, -1d0,0d0], [2,4])
            if (n == 9) nodes(:,9) = [0d0,0d0]
        case (cell_tetrahedron, cell_tetrahedron10)
            nodes(:,1:4) = reshape([ &
                0d0,0d0,0d0, 1d0,0d0,0d0, &
                0d0,1d0,0d0, 0d0,0d0,1d0], [3,4])
            if (n == 10) nodes(:,5:10) = reshape([ &
                0.5d0,0d0,0d0, 0.5d0,0.5d0,0d0, 0d0,0.5d0,0d0, &
                0d0,0d0,0.5d0, 0.5d0,0d0,0.5d0, 0d0,0.5d0,0.5d0], &
                [3,6])
        case (cell_hexahedron, cell_hexahedron20)
            nodes(:,1:8) = reshape([ &
                -1d0,-1d0,-1d0, 1d0,-1d0,-1d0, &
                1d0,1d0,-1d0, -1d0,1d0,-1d0, &
                -1d0,-1d0,1d0, 1d0,-1d0,1d0, &
                1d0,1d0,1d0, -1d0,1d0,1d0], [3,8])
            if (n == 20) nodes(:,9:20) = reshape([ &
                0d0,-1d0,-1d0, 1d0,0d0,-1d0, &
                0d0,1d0,-1d0, -1d0,0d0,-1d0, &
                0d0,-1d0,1d0, 1d0,0d0,1d0, &
                0d0,1d0,1d0, -1d0,0d0,1d0, &
                -1d0,-1d0,0d0, 1d0,-1d0,0d0, &
                1d0,1d0,0d0, -1d0,1d0,0d0], [3,12])
        case (cell_wedge)
            ! Wedge nodes follow the ordering used by the mesh I/O adapters.
            nodes = reshape([ &
                0d0,0d0,-1d0, 0d0,1d0,-1d0, 1d0,0d0,-1d0, &
                0d0,0d0,1d0, 0d0,1d0,1d0, 1d0,0d0,1d0], [3,6])
        case (cell_pyramid)
            nodes = reshape([ &
                -1d0,-1d0,0d0, 1d0,-1d0,0d0, &
                1d0,1d0,0d0, -1d0,1d0,0d0, 0d0,0d0,1d0], [3,5])
        end select
    end subroutine
! ------------------------------------------------------------------------------
    subroutine standard_evaluate(this, position, values, error, gradients)
        !! Evaluate shape functions and optional reference derivatives.
        !! Extrapolation is permitted. At the pyramid apex values are defined,
        !! but derivatives are path-dependent and return an error. For other
        !! points with pyramid coordinate z=1, evaluation is undefined.
        class(standard_element), intent(in) :: this
            !! Standard reference element.
        real(real64), intent(in), dimension(:) :: position
            !! Reference coordinates, with size equal to the element dimension.
        real(real64), allocatable, intent(out), dimension(:) :: values
            !! Shape values in mesh node order; unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        real(real64), allocatable, optional, intent(out), &
            dimension(:,:) :: gradients
            !! Reference derivatives, shape (node count, dimension).
        type(dual) :: x(3)
        type(dual), allocatable, dimension(:) :: result
        integer :: dim, n, i, j

        error = ''
        dim = this%dimension()
        n = this%node_count()
        if (size(position) /= dim) then
            error = 'Reference coordinate dimension does not match element'
            return
        end if
        if (.not. all(ieee_is_finite(position))) then
            error = 'Reference coordinates must be finite'
            return
        end if
        if (this%kind == cell_pyramid) then
            if (position(3) == 1d0) then
                if (position(1) /= 0d0 .or. position(2) /= 0d0) then
                    error = 'Pyramid shape functions are undefined at z=1'
                else if (present(gradients)) then
                    error = 'Pyramid derivatives are undefined at the apex'
                else
                    allocate(values(n))
                    values = [0d0, 0d0, 0d0, 0d0, 1d0]
                end if
                return
            end if
        end if
        allocate(result(n), values(n))
        do i = 1, 3
            x(i)%x = 0d0
            x(i)%dx = 0d0
        end do
        do i = 1, dim
            x(i)%x = position(i)
        end do
        call shape_functions(this%kind, x, result)
        values = result%x
        if (.not. all(ieee_is_finite(values))) then
            deallocate(values)
            error = 'Shape function evaluation produced nonfinite values'
            return
        end if
        if (present(gradients)) then
            allocate(gradients(n, dim))
            do j = 1, dim
                x(j)%dx = 1d0
                call shape_functions(this%kind, x, result)
                gradients(:,j) = result%dx
                x(j)%dx = 0d0
            end do
            if (.not. all(ieee_is_finite(gradients))) then
                deallocate(values, gradients)
                error = 'Shape function evaluation produced nonfinite gradients'
            end if
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine shape_functions(kind, x, n)
        !! A single dual-number implementation supplies values and derivatives.
        integer, intent(in) :: kind
            !! Supported reference cell type.
        type(dual), intent(in) :: x(3)
            !! Reference coordinates and differentiation seeds.
        type(dual), intent(out), dimension(:) :: n
            !! Shape functions in reference node order.
        type(dual) :: l(4), r, s, t, a(3), b(3)
        integer :: i
        integer, parameter :: hx(8) = [-1,1,1,-1,-1,1,1,-1]
        integer, parameter :: hy(8) = [-1,-1,1,1,-1,-1,1,1]
        integer, parameter :: hz(8) = [-1,-1,-1,-1,1,1,1,1]
        integer, parameter :: px(4) = [-1,1,1,-1]
        integer, parameter :: py(4) = [-1,-1,1,1]
        r = x(1)
        s = x(2)
        t = x(3)
        select case (kind)
        case (cell_line)
            n(1) = 0.5d0*(1d0-r)
            n(2) = 0.5d0*(1d0+r)
        case (cell_line3)
            n(1) = 0.5d0*r*(r-1d0)
            n(2) = 0.5d0*r*(r+1d0)
            n(3) = 1d0-r*r
        case (cell_triangle, cell_triangle6)
            l(1) = 1d0 - r - s
            l(2) = r
            l(3) = s
            if (kind == cell_triangle) then
                n(1:3) = l(1:3)
            else
                do i = 1, 3
                    n(i) = l(i) * (2d0 * l(i) - 1d0)
                end do
                n(4) = 4d0 * l(1) * l(2)
                n(5) = 4d0 * l(2) * l(3)
                n(6) = 4d0 * l(3) * l(1)
            end if
        case (cell_quadrilateral)
            do i = 1, 4
                n(i) = 0.25d0 * (1d0 + px(i) * r) * (1d0 + py(i) * s)
            end do
        case (cell_quadrilateral8)
            do i = 1, 4
                n(i) = 0.25d0 * (1d0 + px(i)*r) * (1d0 + py(i)*s) * &
                    (px(i)*r + py(i)*s - 1d0)
            end do
            n(5) = 0.5d0 * (1d0-r*r) * (1d0-s)
            n(6) = 0.5d0 * (1d0+r) * (1d0-s*s)
            n(7) = 0.5d0 * (1d0-r*r) * (1d0+s)
            n(8) = 0.5d0 * (1d0-r) * (1d0-s*s)
        case (cell_quadrilateral9)
            a(1) = 0.5d0*r*(r-1d0)
            a(2) = 0.5d0*r*(r+1d0)
            a(3) = 1d0-r*r
            b(1) = 0.5d0*s*(s-1d0)
            b(2) = 0.5d0*s*(s+1d0)
            b(3) = 1d0-s*s
            n(1) = a(1)*b(1)
            n(2) = a(2)*b(1)
            n(3) = a(2)*b(2)
            n(4) = a(1)*b(2)
            n(5) = a(3)*b(1)
            n(6) = a(2)*b(3)
            n(7) = a(3)*b(2)
            n(8) = a(1)*b(3)
            n(9) = a(3)*b(3)
        case (cell_tetrahedron, cell_tetrahedron10)
            l(1) = 1d0-r-s-t
            l(2) = r
            l(3) = s
            l(4) = t
            if (kind == cell_tetrahedron) then
                n(1:4) = l
            else
                do i = 1, 4
                    n(i) = l(i)*(2d0*l(i)-1d0)
                end do
                n(5) = 4d0*l(1)*l(2)
                n(6) = 4d0*l(2)*l(3)
                n(7) = 4d0*l(3)*l(1)
                n(8) = 4d0*l(1)*l(4)
                n(9) = 4d0*l(2)*l(4)
                n(10) = 4d0*l(3)*l(4)
            end if
        case (cell_hexahedron)
            do i = 1, 8
                n(i) = 0.125d0*(1d0+hx(i)*r)*(1d0+hy(i)*s)*(1d0+hz(i)*t)
            end do
        case (cell_hexahedron20)
            do i = 1, 8
                n(i) = 0.125d0*(1d0+hx(i)*r)*(1d0+hy(i)*s)* &
                    (1d0+hz(i)*t)*(hx(i)*r+hy(i)*s+hz(i)*t-2d0)
            end do
            n(9)  = 0.25d0*(1d0-r*r)*(1d0-s)*(1d0-t)
            n(10) = 0.25d0*(1d0+r)*(1d0-s*s)*(1d0-t)
            n(11) = 0.25d0*(1d0-r*r)*(1d0+s)*(1d0-t)
            n(12) = 0.25d0*(1d0-r)*(1d0-s*s)*(1d0-t)
            n(13) = 0.25d0*(1d0-r*r)*(1d0-s)*(1d0+t)
            n(14) = 0.25d0*(1d0+r)*(1d0-s*s)*(1d0+t)
            n(15) = 0.25d0*(1d0-r*r)*(1d0+s)*(1d0+t)
            n(16) = 0.25d0*(1d0-r)*(1d0-s*s)*(1d0+t)
            n(17) = 0.25d0*(1d0-r)*(1d0-s)*(1d0-t*t)
            n(18) = 0.25d0*(1d0+r)*(1d0-s)*(1d0-t*t)
            n(19) = 0.25d0*(1d0+r)*(1d0+s)*(1d0-t*t)
            n(20) = 0.25d0*(1d0-r)*(1d0+s)*(1d0-t*t)
        case (cell_wedge)
            l(1) = 1d0-r-s
            l(2) = s
            l(3) = r
            do i = 1, 3
                n(i) = 0.5d0*l(i)*(1d0-t)
                n(i+3) = 0.5d0*l(i)*(1d0+t)
            end do
        case (cell_pyramid)
            do i = 1, 4
                n(i) = 0.25d0*(1d0-t + px(i)*r + py(i)*s + &
                    px(i)*py(i)*r*s/(1d0-t))
            end do
            n(5) = t
        end select
    end subroutine
end module
