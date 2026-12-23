! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_shell_mass
    !! Reference inertia for quadratic director-based shell geometry.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix
    use fem_mesh, only : mesh, cell_line, cell_quadrilateral8
    use fem_elements, only : reference_element, create_element
    use fem_quadrature, only : quadrature_rule, create_quadrature
    use fem_mapping, only : map_gradients_surface
    use fem_assembly, only : nodal_dof_map, csr_assembler
    use fem_shell_geometry, only : validate_shell_geometry
    implicit none
    private
    public :: assemble_shell_mass_3d
contains
! ------------------------------------------------------------------------------
    subroutine assemble_shell_mass_3d(model, directors, thickness, density, &
        matrix, error)
        !! Assemble physical consistent inertia for a quadratic director shell.
        !! The reference placement is sum(N_i*(x_i+z*d_i)) and the velocity
        !! is sum(N_i*(v_i+z*omega_i cross d_i)), with z in [-h/2,h/2].
        !! A rotation parallel to a nodal director has no physical inertia.
        type(mesh), intent(in) :: model
            !! Spatial mesh consisting only of eight-node quadrilaterals.
        real(real64), intent(in) :: directors(:,:)
            !! Unit nodal directors, shape (3, number of mesh nodes).
        real(real64), intent(in) :: thickness(:)
            !! Positive thickness, one value or one per mesh cell.
        real(real64), intent(in) :: density(:)
            !! Positive volume density, one value or one per mesh cell.
        type(csr_matrix), intent(out) :: matrix
            !! Unconstrained consistent reference mass, empty on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(nodal_dof_map) :: map
        type(csr_assembler) :: assembler
        type(quadrature_rule) :: surface_rule, thickness_rule
        class(reference_element), allocatable :: element
        real(real64), allocatable :: values(:), deriv(:,:), grads(:,:), rhs(:)
        integer, allocatable :: dofs(:)
        real(real64) :: x(3,8), d(3,8), tangent(3,2), normal(3), area
        real(real64) :: director(3), director_deriv(3,2), jac(3,2), cross(3)
        real(real64) :: b(3,48), local(48,48), s, det, z, weight, h, rho
        integer :: ncell, cell, idx(8), first, i, j, q, k, ih, ir

        call validate_shell_geometry(model,directors,thickness,error)
        if (len(error) /= 0) return
        ncell = size(model%cell_ids)
        if (size(density) /= 1 .and. size(density) /= ncell) then
            error = 'Shell density must be uniform or per cell'
            return
        end if
        if (.not. all(ieee_is_finite(density))) then
            error = 'Shell density must be finite'
            return
        end if
        if (any(density <= 0d0)) then
            error = 'Shell density must be positive'
            return
        end if
        call create_element(cell_quadrilateral8,element,error)
        if (len(error) /= 0) return
        call create_quadrature(cell_quadrilateral8,8,surface_rule,error)
        if (len(error) /= 0) return
        call create_quadrature(cell_line,4,thickness_rule,error)
        if (len(error) /= 0) return
        call map%initialize(model,6,error)
        if (len(error) /= 0) return
        call assembler%initialize(map%size(),error)
        if (len(error) /= 0) return
        do cell = 1, ncell
            first = model%offsets(cell)
            idx = model%connectivity(first:first+7)
            x = model%coordinates(:,idx)
            d = directors(:,idx)
            ih = 1
            ir = 1
            if (size(thickness) /= 1) ih = cell
            if (size(density) /= 1) ir = cell
            h = thickness(ih)
            rho = density(ir)
            local = 0d0
            do q = 1, size(surface_rule%weights)
                call element%evaluate(surface_rule%points(:,q),values,error,deriv)
                if (len(error) /= 0) return
                call map_gradients_surface(x,deriv,grads,tangent,normal,area,error)
                if (len(error) /= 0) return
                director = matmul(d,values)
                director_deriv = matmul(d,deriv)
                do k = 1, size(thickness_rule%weights)
                    z = 0.5d0*h*thickness_rule%points(1,k)
                    jac = tangent+z*director_deriv
                    s = maxval(abs(jac))
                    if (.not. ieee_is_finite(s) .or. s <= 0d0) then
                        error = 'Shell volume Jacobian is not finite or is singular'
                        return
                    end if
                    jac = jac/s
                    cross = [jac(2,1)*jac(3,2)-jac(3,1)*jac(2,2), &
                        jac(3,1)*jac(1,2)-jac(1,1)*jac(3,2), &
                        jac(1,1)*jac(2,2)-jac(2,1)*jac(1,2)]
                    det = dot_product(cross,director)
                    if (.not. ieee_is_finite(det) .or. &
                        det <= 64d0*epsilon(1d0)) then
                        error = 'Shell volume mapping is inverted or singular'
                        return
                    end if
                    weight = (((det*s)*s)*(0.5d0*h))*rho* &
                        surface_rule%weights(q)*thickness_rule%weights(k)
                    if (.not. ieee_is_finite(weight) .or. weight <= 0d0) then
                        error = 'Shell mass integration factor is not representable'
                        return
                    end if
                    b = 0d0
                    do i = 1, 8
                        j = 6*(i-1)
                        b(1,j+1) = values(i)
                        b(2,j+2) = values(i)
                        b(3,j+3) = values(i)
                        b(1,j+5) = z*values(i)*d(3,i)
                        b(1,j+6) = -z*values(i)*d(2,i)
                        b(2,j+4) = -z*values(i)*d(3,i)
                        b(2,j+6) = z*values(i)*d(1,i)
                        b(3,j+4) = z*values(i)*d(2,i)
                        b(3,j+5) = -z*values(i)*d(1,i)
                    end do
                    local = local+weight*matmul(transpose(b),b)
                end do
            end do
            if (.not. all(ieee_is_finite(local))) then
                error = 'Shell mass matrix is not finite'
                return
            end if
            call map%cell_dofs(cell,dofs,error)
            if (len(error) /= 0) return
            call assembler%add(dofs,error,matrix=local)
            if (len(error) /= 0) return
        end do
        call assembler%finalize(matrix,rhs,error)
    end subroutine
end module
