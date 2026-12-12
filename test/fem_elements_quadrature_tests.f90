! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program fem_elements_quadrature_tests
    !! Verify reference elements and numerical quadrature.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use fem_kernel, only : reference_element, create_element, &
        quadrature_rule, create_quadrature, cell_line, cell_line3, &
        cell_triangle, cell_triangle6, cell_quadrilateral, &
        cell_quadrilateral8, cell_quadrilateral9, cell_tetrahedron, &
        cell_tetrahedron10, cell_hexahedron, cell_hexahedron20, &
        cell_wedge, cell_pyramid, cell_point
    implicit none
    integer, parameter :: kinds(13) = [cell_line, cell_line3, &
        cell_triangle, cell_triangle6, &
        cell_quadrilateral, cell_quadrilateral8, cell_quadrilateral9, &
        cell_tetrahedron, cell_tetrahedron10, cell_hexahedron, &
        cell_hexahedron20, &
        cell_wedge, cell_pyramid]
    integer :: i, j

    do i = 1, size(kinds)
        call test_element(kinds(i))
        do j = 0, 13
            call test_quadrature(kinds(i), j)
        end do
    end do
    call test_errors()
contains
! ------------------------------------------------------------------------------
    subroutine test_element(kind)
        !! Verify interpolation and shape derivatives for one cell type.
        integer, intent(in) :: kind
            !! Reference cell type.
        class(reference_element), allocatable :: element
        type(quadrature_rule) :: rule
        real(real64), allocatable, dimension(:,:) :: nodes, gradients
        real(real64), allocatable, dimension(:) :: values
        real(real64), allocatable, dimension(:) :: plus, minus, position
        real(real64), allocatable, dimension(:,:) :: jac
        real(real64) :: step, interpolated
        character(:), allocatable :: error
        integer :: i, j, dim, n

        call create_element(kind, element, error)
        call require(error == '', 'create element: ' // error)
        call require(element%cell_type() == kind, 'element type')
        dim = element%dimension()
        n = element%node_count()
        call element%reference_nodes(nodes)
        call require(size(nodes,1) == dim .and. size(nodes,2) == n, &
            'reference node shape')
        do i = 1, n
            call element%evaluate(nodes(:,i), values, error)
            call require(error == '', 'shape functions at node: ' // error)
            do j = 1, n
                if (i == j) then
                    call require(abs(values(j)-1d0) < 1d-12, 'nodal identity')
                else
                    call require(abs(values(j)) < 1d-12, 'nodal zero')
                end if
            end do
        end do
        ! Check selected edge-node identities independently of interpolation.
        select case (kind)
        case (cell_triangle6)
            call require(all(abs(nodes(:,4)-[0.5d0,0d0]) < 1d-12), &
                'triangle edge ordering')
        case (cell_quadrilateral8, cell_quadrilateral9)
            call require(all(abs(nodes(:,6)-[1d0,0d0]) < 1d-12), &
                'quadrilateral edge ordering')
        case (cell_tetrahedron10)
            call require(all(abs(nodes(:,9)-[0.5d0,0d0,0.5d0]) < 1d-12), &
                'tetrahedron edge ordering')
        case (cell_hexahedron20)
            call require(all(abs(nodes(:,17)-[-1d0,-1d0,0d0]) < 1d-12), &
                'quadratic hexahedron vertical edge ordering')
        case (cell_wedge)
            call require(all(abs(nodes(:,2)-[0d0,1d0,-1d0]) < 1d-12), &
                'wedge node ordering')
        end select
        allocate(position(dim))
        select case (kind)
        case (cell_line, cell_line3)
            position = [0.23d0]
        case (cell_triangle, cell_triangle6)
            position = [0.2d0,0.3d0]
        case (cell_quadrilateral, cell_quadrilateral8, cell_quadrilateral9)
            position = [0.23d0,-0.17d0]
        case (cell_tetrahedron, cell_tetrahedron10)
            position = [0.1d0,0.2d0,0.3d0]
        case (cell_hexahedron, cell_hexahedron20)
            position = [0.2d0,-0.3d0,0.4d0]
        case (cell_wedge)
            position = [0.2d0,0.3d0,0.4d0]
        case (cell_pyramid)
            position = [0.1d0,-0.15d0,0.35d0]
        end select
        call element%evaluate(position, values, error, gradients)
        call require(error == '', 'shape gradients: ' // error)
        call require(abs(sum(values)-1d0) < 1d-12, 'partition of unity')
        call require(all(abs(sum(gradients,dim=1)) < 1d-12), &
            'partition gradient')
        call require(all(abs(matmul(nodes, values)-position) < 1d-12), &
            'linear coordinate reproduction')
        select case (kind)
        case (cell_line3, cell_triangle6, cell_quadrilateral8, &
            cell_quadrilateral9, &
            cell_tetrahedron10, cell_hexahedron20)
            interpolated = 0d0
            do i = 1, n
                interpolated = interpolated + &
                    values(i)*quadratic_polynomial(nodes(:,i))
            end do
            call require(abs(interpolated-quadratic_polynomial(position)) &
                < 1d-12, 'quadratic field reproduction')
        end select
        jac = matmul(nodes, gradients)
        do i = 1, dim
            do j = 1, dim
                if (i == j) then
                    call require(abs(jac(i,j)-1d0) < 1d-12, &
                        'coordinate derivative diagonal')
                else
                    call require(abs(jac(i,j)) < 1d-12, &
                        'coordinate derivative off-diagonal')
                end if
            end do
        end do
        ! Compare AD derivatives to independent central differences.
        step = 1d-6
        do i = 1, dim
            position(i) = position(i)+step
            call element%evaluate(position, plus, error)
            call require(error == '', 'positive difference: ' // error)
            position(i) = position(i)-2d0*step
            call element%evaluate(position, minus, error)
            call require(error == '', 'negative difference: ' // error)
            position(i) = position(i)+step
            call require(all(abs((plus-minus)/(2d0*step) - gradients(:,i)) &
                < 1d-8), 'AD shape derivatives')
        end do
        call create_quadrature(kind, 4, rule, error)
        call require(error == '', 'create element quadrature: ' // error)
        do i = 1, size(rule%weights)
            call element%evaluate(rule%points(:,i), values, error, gradients)
            call require(error == '', 'shape at quadrature point: ' // error)
            call require(abs(sum(values)-1d0) < 1d-12, &
                'quadrature point partition of unity')
            call require(all(abs(matmul(nodes,values)-rule%points(:,i)) &
                < 1d-12), 'quadrature point coordinate reproduction')
            jac = matmul(nodes,gradients)
            do j = 1, dim
                jac(j,j) = jac(j,j)-1d0
            end do
            call require(all(abs(jac) < 1d-12), &
                'quadrature point coordinate gradient')
        end do
        if (kind == cell_triangle6 .or. kind == cell_tetrahedron10) then
            interpolated = 0d0
            do i = 1, size(rule%weights)
                call element%evaluate(rule%points(:,i), values, error)
                call require(error == '', 'evaluate quadratic mass')
                interpolated = interpolated + rule%weights(i)*values(1)**2
            end do
            if (kind == cell_triangle6) then
                call require(abs(interpolated-1d0/60d0) < 1d-13, &
                    'quadratic triangle mass integral')
            else
                call require(abs(interpolated-1d0/420d0) < 1d-13, &
                    'quadratic tetrahedron mass integral')
            end if
        end if
    end subroutine
! ------------------------------------------------------------------------------
    real(real64) function quadratic_polynomial(position) result(value)
        !! Evaluate a reference polynomial used for interpolation checks.
        real(real64), intent(in), dimension(:) :: position
            !! One-, two-, or three-dimensional reference position.
        value = position(1)**2
        if (size(position) >= 2) value = value + &
            2d0*position(1)*position(2) + 3d0*position(2)**2
        if (size(position) == 3) value = value + position(3)**2 + &
            position(1)*position(3)
    end function
! ------------------------------------------------------------------------------
    subroutine test_quadrature(kind, degree)
        !! Check monomial exactness through the requested degree.
        integer, intent(in) :: kind
            !! Reference cell type.
        integer, intent(in) :: degree
            !! Required polynomial exactness degree.
        type(quadrature_rule) :: rule
        character(:), allocatable :: error
        real(real64) :: actual, expected
        integer :: a, b, c, dim, p
        call create_quadrature(kind, degree, rule, error)
        call require(error == '', 'create quadrature: ' // error)
        dim = size(rule%points,1)
        call require(size(rule%points,2) == size(rule%weights), &
            'quadrature dimensions')
        call require(all(rule%weights > 0d0), 'positive quadrature weights')
        do a = 0, degree
            do b = 0, degree-a
                if (dim == 1 .and. b /= 0) cycle
                do c = 0, degree-a-b
                    if (dim < 3 .and. c /= 0) cycle
                    actual = 0d0
                    do p = 1, size(rule%weights)
                        if (dim == 1) then
                            actual = actual + rule%weights(p)* &
                                rule%points(1,p)**a
                        else if (dim == 2) then
                            actual = actual + rule%weights(p)* &
                                rule%points(1,p)**a*rule%points(2,p)**b
                        else
                            actual = actual + rule%weights(p)* &
                                rule%points(1,p)**a*rule%points(2,p)**b* &
                                rule%points(3,p)**c
                        end if
                    end do
                    expected = exact_monomial(kind, a, b, c)
                    if (abs(actual-expected) > &
                        5d-13*abs(expected)+5d-15) then
                        write(*,*) 'Quadrature error:', kind, degree, a,b,c, &
                            actual, expected
                        error stop 1
                    end if
                end do
            end do
        end do
    end subroutine
! ------------------------------------------------------------------------------
    real(real64) function exact_monomial(kind, a, b, c) result(value)
        !! Return the exact integral of a reference-cell monomial.
        integer, intent(in) :: kind
            !! Reference cell type.
        integer, intent(in) :: a
            !! First-coordinate exponent.
        integer, intent(in) :: b
            !! Second-coordinate exponent, zero for one-dimensional cells.
        integer, intent(in) :: c
            !! Third-coordinate exponent, zero below three dimensions.
        select case (kind)
        case (cell_line, cell_line3)
            value = interval(a)
        case (cell_triangle, cell_triangle6)
            value = gamma(real(a+1,real64))*gamma(real(b+1,real64))/ &
                gamma(real(a+b+3,real64))
        case (cell_quadrilateral, cell_quadrilateral8, cell_quadrilateral9)
            value = interval(a)*interval(b)
        case (cell_tetrahedron, cell_tetrahedron10)
            value = gamma(real(a+1,real64))*gamma(real(b+1,real64))* &
                gamma(real(c+1,real64))/gamma(real(a+b+c+4,real64))
        case (cell_hexahedron, cell_hexahedron20)
            value = interval(a)*interval(b)*interval(c)
        case (cell_wedge)
            value = gamma(real(a+1,real64))*gamma(real(b+1,real64))/ &
                gamma(real(a+b+3,real64))*interval(c)
        case (cell_pyramid)
            value = interval(a)*interval(b)*gamma(real(c+1,real64))* &
                gamma(real(a+b+3,real64))/gamma(real(a+b+c+4,real64))
        end select
    end function
! ------------------------------------------------------------------------------
    real(real64) function interval(exponent) result(value)
        !! Integrate a monomial over the interval from minus one to one.
        integer, intent(in) :: exponent
            !! Nonnegative monomial exponent.
        value = 0d0
        if (mod(exponent,2) == 0) value = 2d0/real(exponent+1,real64)
    end function
! ------------------------------------------------------------------------------
    subroutine test_errors()
        !! Check rejection of unsupported elements and invalid quadrature.
        class(reference_element), allocatable :: element
        type(quadrature_rule) :: rule
        real(real64), allocatable, dimension(:) :: values
        real(real64), allocatable, dimension(:,:) :: gradients
        real(real64) :: nan
        character(:), allocatable :: error
        call create_element(cell_point, element, error)
        call require(len(error) > 0 .and. .not. allocated(element), &
            'reject unsupported element')
        call create_element(cell_pyramid, element, error)
        call require(error == '', 'create pyramid')
        call element%evaluate([0d0,0d0], values, error)
        call require(len(error) > 0 .and. .not. allocated(values), &
            'reject coordinate dimension')
        nan = ieee_value(0d0, ieee_quiet_nan)
        call element%evaluate([nan,0d0,0d0], values, error)
        call require(len(error) > 0 .and. .not. allocated(values), &
            'reject nonfinite coordinate')
        call element%evaluate([0d0,0d0,1d0], values, error, gradients)
        call require(len(error) > 0 .and. .not. allocated(values) .and. &
            .not. allocated(gradients), 'reject apex derivatives')
        call element%evaluate([1d0,0d0,1d0], values, error)
        call require(len(error) > 0 .and. .not. allocated(values), &
            'reject singular pyramid position')
        call create_element(cell_triangle6, element, error)
        call require(error == '', 'create triangle')
        call element%evaluate([1.2d0,-0.1d0], values, error, gradients)
        call require(error == '', 'allow finite extrapolation')
        call require(abs(sum(values)-1d0) < 1d-12, &
            'extrapolated partition of unity')
        call create_quadrature(cell_triangle, -1, rule, error)
        call require(len(error) > 0 .and. .not. allocated(rule%weights), &
            'reject negative quadrature degree')
        call create_quadrature(cell_triangle, 14, rule, error)
        call require(len(error) > 0 .and. .not. allocated(rule%points), &
            'reject excessive quadrature degree')
        call create_quadrature(-1, 1, rule, error)
        call require(len(error) > 0 .and. .not. allocated(rule%weights), &
            'reject unsupported quadrature type')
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
