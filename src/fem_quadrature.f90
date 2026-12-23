! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_quadrature
    !! Polynomial-exact integration rules on reference cells.
    use iso_fortran_env, only : real64
    use fem_mesh, only : cell_dimension, cell_line, cell_line3, &
        cell_triangle, cell_triangle6, cell_quadrilateral, &
        cell_quadrilateral8, cell_quadrilateral9, cell_tetrahedron, &
        cell_tetrahedron10, cell_hexahedron, cell_hexahedron20, &
        cell_wedge, cell_pyramid
    implicit none
    private
    public :: quadrature_rule
    public :: create_quadrature

    type :: quadrature_rule
        !! Reference points are columns; each has the corresponding weight.
        real(real64), allocatable, dimension(:,:) :: points
            !! Array with shape (reference dimension, number of points).
        real(real64), allocatable, dimension(:) :: weights
            !! Reference-domain weights, including transformation Jacobians.
    end type
contains
! ------------------------------------------------------------------------------
    subroutine create_quadrature(kind, degree, rule, error)
        !! Construct a rule exact for reference polynomials of total degree up
        !! to degree. Supported degrees are 0 through 13. Tensor-product
        !! Gauss-Legendre rules are transformed to simplex, wedge and pyramid
        !! domains; these rules are not necessarily minimal-point rules.
        !! On error, rule arrays are unallocated and error is nonempty.
        integer, intent(in) :: kind
            !! Supported mesh cell type, including line and line3.
        integer, intent(in) :: degree
            !! Minimum total polynomial degree integrated exactly, 0 to 13.
        type(quadrature_rule), intent(out) :: rule
            !! Allocated reference points and weights on success.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        type(quadrature_rule) :: tmp
        real(real64), allocatable, dimension(:) :: x, w
        real(real64) :: u, v, z, wu, wv, wz
        integer :: n, dim, count, i, j, k, p

        error = ''
        if (degree < 0 .or. degree > 13) then
            error = 'Quadrature degree must be between 0 and 13'
            return
        end if
        select case (kind)
        case (cell_line, cell_line3, cell_quadrilateral, &
            cell_quadrilateral8, cell_quadrilateral9, cell_hexahedron, &
            cell_hexahedron20)
            n = (degree + 2) / 2
        case (cell_triangle, cell_triangle6, cell_wedge)
            n = (degree + 3) / 2
        case (cell_tetrahedron, cell_tetrahedron10, cell_pyramid)
            n = (degree + 4) / 2
        case default
            error = 'Unsupported quadrature cell type'
            return
        end select
        dim = cell_dimension(kind)
        allocate(x(n), w(n))
        call gauss_legendre(n, x, w, error)
        if (len(error) /= 0) return
        count = n**dim
        allocate(tmp%points(dim, count), tmp%weights(count))
        p = 0
        select case (dim)
        case (1)
            tmp%points(1,:) = x
            tmp%weights = w
        case (2)
            do j = 1, n
                do i = 1, n
                    p = p + 1
                    if (kind == cell_triangle .or. &
                        kind == cell_triangle6) then
                        u = (x(i)+1d0)/2d0
                        v = (x(j)+1d0)/2d0
                        tmp%points(:,p) = [u, (1d0-u)*v]
                        tmp%weights(p) = w(i)*w(j)*(1d0-u)/4d0
                    else
                        tmp%points(:,p) = [x(i), x(j)]
                        tmp%weights(p) = w(i)*w(j)
                    end if
                end do
            end do
        case (3)
            do k = 1, n
                do j = 1, n
                    do i = 1, n
                        p = p + 1
                        select case (kind)
                        case (cell_tetrahedron, cell_tetrahedron10)
                            u = (x(i)+1d0)/2d0
                            v = (x(j)+1d0)/2d0
                            z = (x(k)+1d0)/2d0
                            wu = w(i)/2d0
                            wv = w(j)/2d0
                            wz = w(k)/2d0
                            tmp%points(:,p) = &
                                [u, (1d0-u)*v, (1d0-u)*(1d0-v)*z]
                            tmp%weights(p) = &
                                wu*wv*wz*(1d0-u)**2*(1d0-v)
                        case (cell_wedge)
                            u = (x(i)+1d0)/2d0
                            v = (x(j)+1d0)/2d0
                            tmp%points(:,p) = [u, (1d0-u)*v, x(k)]
                            tmp%weights(p) = w(i)*w(j)*w(k)*(1d0-u)/4d0
                        case (cell_pyramid)
                            z = (x(k)+1d0)/2d0
                            tmp%points(:,p) = [(1d0-z)*x(i), &
                                (1d0-z)*x(j), z]
                            tmp%weights(p) = &
                                w(i)*w(j)*w(k)*(1d0-z)**2/2d0
                        case default
                            tmp%points(:,p) = [x(i), x(j), x(k)]
                            tmp%weights(p) = w(i)*w(j)*w(k)
                        end select
                    end do
                end do
            end do
        end select
        rule = tmp
    end subroutine
! ------------------------------------------------------------------------------
    subroutine gauss_legendre(n, x, w, error)
        !! Find the roots of the Legendre polynomial using Newton iteration.
        integer, intent(in) :: n
            !! Number of quadrature points.
        real(real64), intent(out), dimension(:) :: x
            !! Gauss--Legendre points, with length n.
        real(real64), intent(out), dimension(:) :: w
            !! Quadrature weights, with length n.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a convergence diagnostic.
        real(real64) :: root, previous, p0, p1, p2, derivative
        integer :: i, j, iter

        error = ''
        do i = 1, (n+1)/2
            root = cos(acos(-1d0)*(real(i,real64)-0.25d0) / &
                (real(n,real64)+0.5d0))
            do iter = 1, 50
                p0 = 1d0
                p1 = root
                do j = 2, n
                    p2 = ((2*j-1)*root*p1-(j-1)*p0)/real(j,real64)
                    p0 = p1
                    p1 = p2
                end do
                derivative = real(n,real64)*(root*p1-p0)/(root*root-1d0)
                previous = root
                root = root - p1/derivative
                if (abs(root-previous) <= 8d0*epsilon(root)) exit
            end do
            if (iter > 50) then
                error = 'Gauss-Legendre root iteration did not converge'
                return
            end if
            ! Re-evaluate the derivative at the converged root for the weight.
            p0 = 1d0
            p1 = root
            do j = 2, n
                p2 = ((2*j-1)*root*p1-(j-1)*p0)/real(j,real64)
                p0 = p1
                p1 = p2
            end do
            derivative = real(n,real64)*(root*p1-p0)/(root*root-1d0)
            x(i) = -root
            x(n+1-i) = root
            w(i) = 2d0/((1d0-root*root)*derivative*derivative)
            w(n+1-i) = w(i)
        end do
    end subroutine
end module
