! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_shell
    !! Small-strain curved director shell mechanics.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix
    use fem_mesh, only : mesh, cell_line, cell_quadrilateral8
    use fem_elements, only : reference_element, create_element
    use fem_quadrature, only : quadrature_rule, create_quadrature
    use fem_mapping, only : map_gradients_surface
    use fem_assembly, only : nodal_dof_map, csr_assembler
    use fem_elasticity_materials, only : isotropic_elastic_material
    use fem_shell_geometry, only : validate_shell_geometry
    use fem_structural_fields, only : structural_field_report
    implicit none
    private
    public :: assemble_shell_3d
    public :: recover_shell_fields
contains
! ------------------------------------------------------------------------------
    subroutine recover_shell_fields(model, directors, thickness, materials, &
        state, layer, report, error, temperature_nodes, &
        temperature_gradient_nodes)
        !! Recover Q8 shell stress and total strain at one through-thickness
        !! layer, using the same assumed strain and material law as assembly.
        !! Arrays are unallocated on failure and error contains a diagnostic.
        type(mesh), intent(in) :: model
            !! Q8 director-shell mesh.
        real(real64), intent(in), dimension(:,:) :: directors
            !! Unit nodal reference directors, shape (3, node count).
        real(real64), intent(in), dimension(:) :: thickness
            !! Positive shell thickness, uniform or per cell.
        type(isotropic_elastic_material), intent(in), dimension(:) :: materials
            !! Isotropic materials, uniform or per cell.
        real(real64), intent(in), dimension(:) :: state
            !! Six nodal translations and rotations in mesh node order.
        integer, intent(in) :: layer
            !! Minus one for bottom, zero for middle, one for top.
        type(structural_field_report), intent(out) :: report
            !! Global stress and engineering strain at surface points.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), optional, intent(in), dimension(:) :: temperature_nodes
            !! Nodal mid-surface temperatures.
        real(real64), optional, intent(in), dimension(:) :: &
            temperature_gradient_nodes
            !! Nodal temperature derivatives along reference directors.
        type(structural_field_report) :: result
        class(reference_element), allocatable :: element
        type(quadrature_rule) :: rule
        real(real64), allocatable, dimension(:) :: values
        real(real64) :: x(3,8), d(3,8), local_state(48), tensor(3,3,48)
        real(real64) :: strain_tensor(3,3), stress_tensor(3,3), basis(3,3)
        real(real64) :: dual(3,3), cov(5,48), normal(3), e1(3), e2(3)
        real(real64) :: strain(5), stress(5), c(5,5), delta, z, det, h
        real(real64) :: young, poisson, alpha, tref, normal_strain, shear
        integer :: ncell, cell, i, j, q, p, first, nodes(8), ih, im, n

        call validate_shell_geometry(model,directors,thickness,error)
        if (len(error) /= 0) return
        ncell = size(model%cell_ids)
        if (size(materials) /= 1 .and. size(materials) /= ncell) then
            error = 'Shell materials must be uniform or per cell'
            return
        end if
        if (int(size(state),int64) /= &
            6_int64*int(size(model%node_ids),int64) .or. &
            .not. all(ieee_is_finite(state))) then
            error = 'Shell state must have six finite DOFs per node'
            return
        end if
        if (layer < -1 .or. layer > 1) then
            error = 'Shell layer must be -1, 0, or 1'
            return
        end if
        if (present(temperature_nodes)) then
            if (size(temperature_nodes) /= size(model%node_ids) .or. &
                .not. all(ieee_is_finite(temperature_nodes))) then
                error = 'Shell nodal temperatures must be finite and nodal'
                return
            end if
        end if
        if (present(temperature_gradient_nodes)) then
            if (.not. present(temperature_nodes)) then
                error = 'Shell temperature gradient requires temperatures'
                return
            end if
            if (size(temperature_gradient_nodes) /= size(model%node_ids) .or. &
                .not. all(ieee_is_finite(temperature_gradient_nodes))) then
                error = 'Shell temperature gradients must be finite and nodal'
                return
            end if
        end if
        call create_element(cell_quadrilateral8,element,error)
        if (len(error) /= 0) return
        call create_quadrature(cell_quadrilateral8,4,rule,error)
        if (len(error) /= 0) return
        if (ncell > huge(ncell)/size(rule%weights)) then
            error = 'Shell recovery sample count exceeds integer range'
            return
        end if
        n = ncell*size(rule%weights)
        allocate(result%cell_ids(n),result%positions(3,n),result%weights(n), &
            result%stress(6,n),result%strain(6,n))
        p = 0
        do cell = 1, ncell
            first = model%offsets(cell)
            nodes = model%connectivity(first:first+7)
            x = model%coordinates(:,nodes)
            d = directors(:,nodes)
            do i = 1, 8
                local_state(6*i-5:6*i) = state(6*nodes(i)-5:6*nodes(i))
            end do
            ih = 1
            im = 1
            if (size(thickness) /= 1) ih = cell
            if (size(materials) /= 1) im = cell
            h = thickness(ih)
            young = materials(im)%young
            poisson = materials(im)%poisson
            alpha = materials(im)%expansion
            tref = materials(im)%reference_temperature
            if (.not. all(ieee_is_finite([young,poisson,alpha,tref])) .or. &
                young <= 0d0 .or. poisson <= -1d0 .or. poisson >= 0.5d0) then
                error = 'Invalid shell material constants'
                return
            end if
            c = 0d0
            c(1,1) = young/(1d0-poisson**2)
            c(2,2) = c(1,1)
            c(1,2) = poisson*c(1,1)
            c(2,1) = c(1,2)
            shear = young/(2d0*(1d0+poisson))
            c(3,3) = shear
            c(4,4) = (5d0/6d0)*shear
            c(5,5) = c(4,4)
            z = 0.5d0*h*real(layer,real64)
            do q = 1, size(rule%weights)
                call element%evaluate(rule%points(:,q),values,error)
                if (len(error) /= 0) return
                call sample( &
                    element, &
                    x, &
                    d, &
                    rule%points(:,q), &
                    z, &
                    basis, &
                    dual, &
                    cov, &
                    det, &
                    error &
                )
                if (len(error) /= 0) return
                call assumed_strain( &
                    element, &
                    x, &
                    d, &
                    rule%points(:,q), &
                    z, &
                    tensor, &
                    error &
                )
                if (len(error) /= 0) return
                normal = basis(:,3)/norm2(basis(:,3))
                e1 = basis(:,1)-dot_product(basis(:,1),normal)*normal
                if (norm2(e1) <= 64d0*epsilon(1d0)*norm2(basis(:,1))) then
                    error = 'Shell material frame is singular'
                    return
                end if
                e1 = e1/norm2(e1)
                e2 = cross(normal,e1)
                strain_tensor = 0d0
                do j = 1, 48
                    strain_tensor = strain_tensor + &
                        local_state(j)*tensor(:,:,j)
                end do
                strain = [dot_product(e1,matmul(strain_tensor,e1)), &
                    dot_product(e2,matmul(strain_tensor,e2)), &
                    2d0*dot_product(e1,matmul(strain_tensor,e2)), &
                    2d0*dot_product(e1,matmul(strain_tensor,normal)), &
                    2d0*dot_product(e2,matmul(strain_tensor,normal))]
                delta = 0d0
                if (present(temperature_nodes)) then
                    delta = dot_product(values,temperature_nodes(nodes))-tref
                    if (present(temperature_gradient_nodes)) delta = delta + &
                        z*dot_product(values,temperature_gradient_nodes(nodes))
                end if
                stress = matmul(c,strain-[alpha*delta,alpha*delta,0d0,0d0,0d0])
                normal_strain = alpha*delta-poisson/(1d0-poisson)* &
                    (strain(1)+strain(2)-2d0*alpha*delta)
                strain_tensor = strain_tensor + &
                    normal_strain*outer(normal,normal)
                stress_tensor = stress(1)*outer(e1,e1) + &
                    stress(2)*outer(e2,e2) + &
                    stress(3)*(outer(e1,e2)+outer(e2,e1)) + &
                    stress(4)*(outer(e1,normal)+outer(normal,e1)) + &
                    stress(5)*(outer(e2,normal)+outer(normal,e2))
                p = p+1
                result%cell_ids(p) = model%cell_ids(cell)
                result%positions(:,p) = matmul(x+z*d,values)
                result%weights(p) = det*rule%weights(q)
                result%stress(:,p) = [stress_tensor(1,1),stress_tensor(2,2), &
                    stress_tensor(3,3),stress_tensor(1,2), &
                    stress_tensor(2,3),stress_tensor(1,3)]
                result%strain(:,p) = [strain_tensor(1,1),strain_tensor(2,2), &
                    strain_tensor(3,3),2d0*strain_tensor(1,2), &
                    2d0*strain_tensor(2,3),2d0*strain_tensor(1,3)]
            end do
        end do
        if (.not. all(ieee_is_finite(result%positions)) .or. &
            .not. all(ieee_is_finite(result%weights)) .or. &
            any(result%weights <= 0d0) .or. &
            .not. all(ieee_is_finite(result%stress)) .or. &
            .not. all(ieee_is_finite(result%strain))) then
            error = 'Shell recovery produced nonfinite or invalid samples'
            return
        end if
        report = result
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assemble_shell_3d(model, directors, thickness, materials, &
        matrix, rhs, error, temperature_nodes, temperature_gradient_nodes)
        !! Assemble linear isotropic Q8 shell stiffness and thermal loads.
        type(mesh), intent(in) :: model
            !! Spatial mesh of eight-node quadrilaterals.
        real(real64), intent(in) :: directors(:,:)
            !! Unit nodal directors, shape (3, number of nodes).
        real(real64), intent(in) :: thickness(:)
            !! Positive shell thickness, uniform or per cell.
        type(isotropic_elastic_material), intent(in) :: materials(:)
            !! Isotropic materials, uniform or per cell.
        type(csr_matrix), intent(out) :: matrix
            !! Unconstrained stiffness matrix, empty on failure.
        real(real64), allocatable, intent(out) :: rhs(:)
            !! Unconstrained thermal load, unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), optional, intent(in) :: temperature_nodes(:)
            !! Mid-surface nodal temperatures.
        real(real64), optional, intent(in) :: temperature_gradient_nodes(:)
            !! Nodal temperature derivatives along the reference director.
        class(reference_element), allocatable :: element
        type(quadrature_rule) :: surface_rule, thickness_rule
        type(nodal_dof_map) :: map
        type(csr_assembler) :: assembler
        integer, allocatable :: dofs(:)
        real(real64) :: x(3,8), d(3,8), local(48,48), load(48)
        real(real64) :: temps(8), gradient(8), h, young, poisson, alpha, tref
        integer :: ncell, cell, first, nodes(8), im, ih

        call validate_shell_geometry(model,directors,thickness,error)
        if (len(error) /= 0) return
        ncell = size(model%cell_ids)
        if (size(materials) /= 1 .and. size(materials) /= ncell) then
            error = 'Shell materials must be uniform or per cell'
            return
        end if
        if (present(temperature_nodes)) then
            if (size(temperature_nodes) /= size(model%node_ids)) then
                error = 'Shell nodal temperature dimensions differ'
                return
            end if
            if (.not. all(ieee_is_finite(temperature_nodes))) then
                error = 'Shell nodal temperatures must be finite'
                return
            end if
        end if
        if (present(temperature_gradient_nodes)) then
            if (.not. present(temperature_nodes)) then
                error = 'Shell temperature gradient requires nodal temperatures'
                return
            end if
            if (size(temperature_gradient_nodes) /= size(model%node_ids)) then
                error = 'Shell nodal temperature gradient dimensions differ'
                return
            end if
            if (.not. all(ieee_is_finite(temperature_gradient_nodes))) then
                error = 'Shell temperature gradients must be finite'
                return
            end if
        end if
        call create_element(cell_quadrilateral8,element,error)
        if (len(error) /= 0) return
        call create_quadrature(cell_quadrilateral8,4,surface_rule,error)
        if (len(error) /= 0) return
        call create_quadrature(cell_line,4,thickness_rule,error)
        if (len(error) /= 0) return
        call map%initialize(model,6,error)
        if (len(error) /= 0) return
        call assembler%initialize(map%size(),error)
        if (len(error) /= 0) return
        do cell = 1, ncell
            first = model%offsets(cell)
            nodes = model%connectivity(first:first+7)
            x = model%coordinates(:,nodes)
            d = directors(:,nodes)
            ih = 1
            im = 1
            if (size(thickness) /= 1) ih = cell
            if (size(materials) /= 1) im = cell
            h = thickness(ih)
            young = materials(im)%young
            poisson = materials(im)%poisson
            alpha = materials(im)%expansion
            tref = materials(im)%reference_temperature
            if (.not. all(ieee_is_finite([young,poisson,alpha,tref])) .or. &
                young <= 0d0 .or. poisson <= -1d0 .or. poisson >= 0.5d0) then
                error = 'Invalid shell material constants'
                return
            end if
            temps = tref
            gradient = 0d0
            if (present(temperature_nodes)) temps = temperature_nodes(nodes)
            if (present(temperature_gradient_nodes)) &
                gradient = temperature_gradient_nodes(nodes)
            call shell_element(element,surface_rule,thickness_rule,x,d,h, &
                young,poisson,alpha,tref,temps,gradient,local,load,error)
            if (len(error) /= 0) return
            call map%cell_dofs(cell,dofs,error)
            if (len(error) /= 0) return
            call assembler%add(dofs,error,local,load)
            if (len(error) /= 0) return
        end do
        call assembler%finalize(matrix,rhs,error)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assumed_strain(element, x, d, position, z, tensor, error)
        !! Construct mixed in-layer and transverse shear strain tensors.
        class(reference_element), intent(in) :: element
            !! Quadratic quadrilateral interpolation.
        real(real64), intent(in) :: x(3,8)
            !! Nodal coordinates.
        real(real64), intent(in) :: d(3,8)
            !! Nodal unit directors.
        real(real64), intent(in) :: position(2)
            !! Reference surface coordinates.
        real(real64), intent(in) :: z
            !! Reference thickness coordinate.
        real(real64), intent(out) :: tensor(3,3,48)
            !! Cartesian strain tensor per nodal degree of freedom.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), parameter :: a = 1d0/sqrt(3d0)
        real(real64) :: positions(2,8), basis(3,3), dual(3,3), cov(5,48)
        real(real64) :: mixed(5,48), sampled(3,3,48,8), average(3,3,48)
        real(real64) :: shear_samples(3,3,48,5), scalar(48), other(48)
        real(real64) :: weights(5), bubble, det, r, s, scale
        real(real64) :: first_axis(3), second_axis(3)
        real(real64), allocatable :: values(:)
        integer :: i, j, first, second, component

        positions(:,1) = [-a,-a]
        positions(:,2) = [ a,-a]
        positions(:,3) = [ a, a]
        positions(:,4) = [-a, a]
        positions(:,5) = [0d0,-a]
        positions(:,6) = [ a,0d0]
        positions(:,7) = [0d0, a]
        positions(:,8) = [-a,0d0]
        do i = 1, 4
            call sample(element,x,d,positions(:,i),z,basis,dual,cov,det,error)
            if (len(error) /= 0) return
            call inlayer_tensor(cov,dual,sampled(:,:,:,i))
        end do
        do i = 5, 8
            call sample(element,x,d,positions(:,i),z,basis,dual,cov,det,error)
            if (len(error) /= 0) return
            select case (i)
            case (5)
                first = 1
                second = 2
            case (6)
                first = 2
                second = 3
            case (7)
                first = 3
                second = 4
            case (8)
                first = 4
                second = 1
            end select
            average = 0.5d0*(sampled(:,:,:,first)+sampled(:,:,:,second))
            mixed = cov
            scale = maxval(abs(basis(:,1:2)))
            first_axis = basis(:,1)/scale
            second_axis = basis(:,2)/scale
            if (i == 5 .or. i == 7) then
                basis(:,1) = scale*(first_axis-second_axis* &
                    (dot_product(first_axis,second_axis)/dot_product(second_axis,second_axis)))
                call reciprocal_basis(basis,dual,error)
                if (len(error) /= 0) return
                do j = 1, 48
                    mixed(1,j) = dot_product(basis(:,1),matmul(average(:,:,j),basis(:,1)))
                    mixed(3,j) = dot_product(basis(:,1),matmul(average(:,:,j),basis(:,2)))
                end do
            else
                basis(:,2) = scale*(second_axis-first_axis* &
                    (dot_product(first_axis,second_axis)/dot_product(first_axis,first_axis)))
                call reciprocal_basis(basis,dual,error)
                if (len(error) /= 0) return
                do j = 1, 48
                    mixed(2,j) = dot_product(basis(:,2),matmul(average(:,:,j),basis(:,2)))
                    mixed(3,j) = dot_product(basis(:,1),matmul(average(:,:,j),basis(:,2)))
                end do
            end if
            call inlayer_tensor(mixed,dual,sampled(:,:,:,i))
        end do
        call element%evaluate(position/a,values,error)
        if (len(error) /= 0) return
        tensor = 0d0
        do i = 1, 8
            tensor = tensor+values(i)*sampled(:,:,:,i)
        end do

        r = position(1)
        s = position(2)
        do component = 1, 2
            if (component == 1) then
                positions(:,1) = [-a,-1d0]
                positions(:,2) = [ a,-1d0]
                positions(:,3) = [ a, 1d0]
                positions(:,4) = [-a, 1d0]
                positions(:,5) = [-a,0d0]
                positions(:,6) = [ a,0d0]
                bubble = (1d0-(r/a)**2)*(1d0-s*s)
                weights(:4) = [0.25d0*(1d0-r/a)*(1d0-s), &
                    0.25d0*(1d0+r/a)*(1d0-s), &
                    0.25d0*(1d0+r/a)*(1d0+s), &
                    0.25d0*(1d0-r/a)*(1d0+s)]-0.25d0*bubble
            else
                positions(:,1) = [-1d0,-a]
                positions(:,2) = [ 1d0,-a]
                positions(:,3) = [ 1d0, a]
                positions(:,4) = [-1d0, a]
                positions(:,5) = [0d0,-a]
                positions(:,6) = [0d0, a]
                bubble = (1d0-(s/a)**2)*(1d0-r*r)
                weights(:4) = [0.25d0*(1d0-r)*(1d0-s/a), &
                    0.25d0*(1d0+r)*(1d0-s/a), &
                    0.25d0*(1d0+r)*(1d0+s/a), &
                    0.25d0*(1d0-r)*(1d0+s/a)]-0.25d0*bubble
            end if
            weights(5) = bubble
            do i = 1, 4
                call sample(element,x,d,positions(:,i),z,basis,dual,cov,det,error)
                if (len(error) /= 0) return
                call shear_tensor(cov(3+component,:),dual(:,component), &
                    dual(:,3),shear_samples(:,:,:,i))
            end do
            call sample(element,x,d,positions(:,5),z,basis,dual,cov,det,error)
            if (len(error) /= 0) return
            scalar = cov(3+component,:)
            call sample(element,x,d,positions(:,6),z,basis,dual,cov,det,error)
            if (len(error) /= 0) return
            other = cov(3+component,:)
            call sample(element,x,d,[0d0,0d0],z,basis,dual,cov,det,error)
            if (len(error) /= 0) return
            call shear_tensor(0.5d0*(scalar+other),dual(:,component), &
                dual(:,3),shear_samples(:,:,:,5))
            do i = 1, 5
                tensor = tensor+weights(i)*shear_samples(:,:,:,i)
            end do
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine inlayer_tensor(cov, dual, tensor)
        !! Construct Cartesian in-layer strain tensors from covariant values.
        real(real64), intent(in) :: cov(5,48)
            !! Covariant strain coefficients.
        real(real64), intent(in) :: dual(3,3)
            !! Contravariant geometry basis.
        real(real64), intent(out) :: tensor(3,3,48)
            !! Cartesian in-layer tensor per degree of freedom.
        integer :: i
        do i = 1, 48
            tensor(:,:,i) = cov(1,i)*outer(dual(:,1),dual(:,1))+ &
                cov(2,i)*outer(dual(:,2),dual(:,2))+ &
                cov(3,i)*(outer(dual(:,1),dual(:,2))+outer(dual(:,2),dual(:,1)))
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine shear_tensor(cov, first, third, tensor)
        !! Construct Cartesian transverse shear strain tensors.
        real(real64), intent(in) :: cov(48)
            !! Covariant transverse shear coefficients.
        real(real64), intent(in) :: first(3)
            !! Corresponding in-layer contravariant basis vector.
        real(real64), intent(in) :: third(3)
            !! Thickness contravariant basis vector.
        real(real64), intent(out) :: tensor(3,3,48)
            !! Cartesian shear tensor per degree of freedom.
        integer :: i
        do i = 1, 48
            tensor(:,:,i) = cov(i)*(outer(first,third)+outer(third,first))
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine reciprocal_basis(basis, dual, error)
        !! Compute reciprocal vectors for a previously validated geometry basis.
        real(real64), intent(in) :: basis(3,3)
            !! Nonsingular covariant geometry basis.
        real(real64), intent(out) :: dual(3,3)
            !! Reciprocal basis.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64) :: det, scale, scaled(3,3)
        error = ''
        scale = maxval(abs(basis(:,1:2)))
        if (.not. ieee_is_finite(scale) .or. scale <= 0d0) then
            error = 'Shell interpolation basis is not finite or is singular'
            return
        end if
        scaled(:,1:2) = basis(:,1:2)/scale
        scaled(:,3) = basis(:,3)
        det = dot_product(scaled(:,1),cross(scaled(:,2),scaled(:,3)))
        if (.not. ieee_is_finite(det) .or. det <= 64d0*epsilon(1d0)) then
            error = 'Shell interpolation basis is inverted or singular'
            return
        end if
        dual(:,1) = cross(scaled(:,2),scaled(:,3))/det/scale
        dual(:,2) = cross(scaled(:,3),scaled(:,1))/det/scale
        dual(:,3) = cross(scaled(:,1),scaled(:,2))/det
        if (.not. all(ieee_is_finite(dual))) &
            error = 'Shell reciprocal interpolation basis is not finite'
    end subroutine
! ------------------------------------------------------------------------------
    pure function outer(a, b) result(value)
        !! Form an outer product of two spatial vectors.
        real(real64), intent(in) :: a(3)
            !! First vector.
        real(real64), intent(in) :: b(3)
            !! Second vector.
        real(real64) :: value(3,3)
        value = spread(a,2,3)*spread(b,1,3)
    end function
! ------------------------------------------------------------------------------
    pure function cross(a, b) result(value)
        !! Form the right-handed cross product of two spatial vectors.
        real(real64), intent(in) :: a(3)
            !! First vector.
        real(real64), intent(in) :: b(3)
            !! Second vector.
        real(real64) :: value(3)
        value = [a(2)*b(3)-a(3)*b(2),a(3)*b(1)-a(1)*b(3), &
            a(1)*b(2)-a(2)*b(1)]
    end function
! ------------------------------------------------------------------------------
    subroutine shell_element(element, surface_rule, thickness_rule, x, d, h, &
        young, poisson, alpha, tref, temps, gradient, stiffness, load, error)
        !! Integrate shell strains, thermal loading and drilling stabilization.
        class(reference_element), intent(in) :: element
            !! Quadratic quadrilateral interpolation.
        type(quadrature_rule), intent(in) :: surface_rule
            !! Mid-surface integration rule.
        type(quadrature_rule), intent(in) :: thickness_rule
            !! Thickness integration rule.
        real(real64), intent(in) :: x(3,8)
            !! Nodal mid-surface coordinates.
        real(real64), intent(in) :: d(3,8)
            !! Nodal unit directors.
        real(real64), intent(in) :: h
            !! Thickness.
        real(real64), intent(in) :: young
            !! Young's modulus.
        real(real64), intent(in) :: poisson
            !! Poisson ratio.
        real(real64), intent(in) :: alpha
            !! Thermal expansion coefficient.
        real(real64), intent(in) :: tref
            !! Reference temperature.
        real(real64), intent(in) :: temps(8)
            !! Nodal mid-surface temperatures.
        real(real64), intent(in) :: gradient(8)
            !! Nodal temperature gradients through thickness.
        real(real64), intent(out) :: stiffness(48,48)
            !! Element stiffness.
        real(real64), intent(out) :: load(48)
            !! Element thermal load.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), allocatable :: values(:), deriv(:,:), grads(:,:)
        real(real64) :: tensor(3,3,48), b(5,48), c(5,5), cb(5,48)
        real(real64) :: basis(3,3), dual(3,3), cov(5,48), tangent(3,2)
        real(real64) :: normal(3), e1(3), e2(3), director(3), drill(48)
        real(real64) :: thermal(5), area, det, z, weight, delta, shear
        integer :: i, j, q, k, col

        stiffness = 0d0
        load = 0d0
        c = 0d0
        c(1,1) = young/(1d0-poisson**2)
        c(2,2) = c(1,1)
        c(1,2) = poisson*c(1,1)
        c(2,1) = c(1,2)
        shear = young/(2d0*(1d0+poisson))
        c(3,3) = shear
        c(4,4) = (5d0/6d0)*shear
        c(5,5) = c(4,4)
        if (.not. all(ieee_is_finite(c))) then
            error = 'Shell constitutive coefficients are not finite'
            return
        end if
        do q = 1, size(surface_rule%weights)
            call element%evaluate(surface_rule%points(:,q),values,error,deriv)
            if (len(error) /= 0) return
            call map_gradients_surface(x,deriv,grads,tangent,normal,area,error)
            if (len(error) /= 0) return
            drill = 0d0
            do i = 1, 8
                col = 6*(i-1)
                drill(col+1:col+3) = -0.5d0*cross(normal,grads(i,:))
                drill(col+4:col+6) = values(i)*normal
            end do
            do j = 1, 48
                stiffness(:,j) = stiffness(:,j)+ &
                    (0.01d0*shear*h*area*surface_rule%weights(q)*drill(j))*drill
            end do
            do k = 1, size(thickness_rule%weights)
                z = 0.5d0*h*thickness_rule%points(1,k)
                call sample(element,x,d,surface_rule%points(:,q),z, &
                    basis,dual,cov,det,error)
                if (len(error) /= 0) return
                call assumed_strain(element,x,d,surface_rule%points(:,q),z, &
                    tensor,error)
                if (len(error) /= 0) return
                director = basis(:,3)
                normal = director/norm2(director)
                e1 = basis(:,1)-dot_product(basis(:,1),normal)*normal
                if (norm2(e1) <= 64d0*epsilon(1d0)*norm2(basis(:,1))) then
                    error = 'Shell material frame is singular'
                    return
                end if
                e1 = e1/norm2(e1)
                e2 = cross(normal,e1)
                do j = 1, 48
                    b(1,j) = dot_product(e1,matmul(tensor(:,:,j),e1))
                    b(2,j) = dot_product(e2,matmul(tensor(:,:,j),e2))
                    b(3,j) = 2d0*dot_product(e1,matmul(tensor(:,:,j),e2))
                    b(4,j) = 2d0*dot_product(e1,matmul(tensor(:,:,j),normal))
                    b(5,j) = 2d0*dot_product(e2,matmul(tensor(:,:,j),normal))
                end do
                weight = det*0.5d0*h*surface_rule%weights(q)* &
                    thickness_rule%weights(k)
                delta = dot_product(values,temps+z*gradient)-tref
                thermal = [alpha*delta,alpha*delta,0d0,0d0,0d0]
                cb = matmul(c,b)
                stiffness = stiffness+weight*matmul(transpose(b),cb)
                load = load+weight*matmul(transpose(b),matmul(c,thermal))
            end do
        end do
        if (.not. all(ieee_is_finite(stiffness)) .or. &
            .not. all(ieee_is_finite(load))) then
            error = 'Shell element contributions are not finite'
            return
        end if
        error = ''
    end subroutine
! ------------------------------------------------------------------------------
    subroutine sample(element, x, d, position, z, basis, dual, cov, determinant, error)
        !! Evaluate compatible covariant shell strains and reference bases.
        class(reference_element), intent(in) :: element
            !! Quadratic quadrilateral interpolation.
        real(real64), intent(in) :: x(3,8)
            !! Nodal coordinates.
        real(real64), intent(in) :: d(3,8)
            !! Nodal unit directors.
        real(real64), intent(in) :: position(2)
            !! Reference surface coordinates.
        real(real64), intent(in) :: z
            !! Reference thickness coordinate.
        real(real64), intent(out) :: basis(3,3)
            !! Covariant geometry basis.
        real(real64), intent(out) :: dual(3,3)
            !! Contravariant geometry basis.
        real(real64), intent(out) :: cov(5,48)
            !! Compatible rr, ss, rs, rz and sz strain coefficients.
        real(real64), intent(out) :: determinant
            !! Positive reference volume Jacobian.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), allocatable :: values(:), deriv(:,:), grads(:,:)
        real(real64) :: tangent(3,2), normal(3), area, rot(3), axis(3)
        real(real64) :: scale, scaled(3,3), det
        integer :: i, j, col

        determinant = 0d0
        call element%evaluate(position,values,error,deriv)
        if (len(error) /= 0) return
        call map_gradients_surface(x,deriv,grads,tangent,normal,area,error)
        if (len(error) /= 0) return
        basis(:,1:2) = tangent+z*matmul(d,deriv)
        basis(:,3) = matmul(d,values)
        scale = maxval(abs(basis(:,1:2)))
        if (.not. ieee_is_finite(scale) .or. scale <= 0d0) then
            error = 'Shell volume Jacobian is not finite or is singular'
            return
        end if
        scaled(:,1:2) = basis(:,1:2)/scale
        scaled(:,3) = basis(:,3)
        det = dot_product(cross(scaled(:,1),scaled(:,2)),scaled(:,3))
        if (.not. ieee_is_finite(det) .or. det <= 64d0*epsilon(1d0)) then
            error = 'Shell volume mapping is inverted or singular'
            return
        end if
        determinant = (det*scale)*scale
        if (.not. ieee_is_finite(determinant) .or. determinant <= 0d0) then
            error = 'Shell volume Jacobian is not representable'
            return
        end if
        dual(:,1) = cross(scaled(:,2),scaled(:,3))/det/scale
        dual(:,2) = cross(scaled(:,3),scaled(:,1))/det/scale
        dual(:,3) = cross(scaled(:,1),scaled(:,2))/det
        cov = 0d0
        do i = 1, 8
            do j = 1, 3
                col = 6*(i-1)+j
                cov(1,col) = basis(j,1)*deriv(i,1)
                cov(2,col) = basis(j,2)*deriv(i,2)
                cov(3,col) = 0.5d0*(basis(j,1)*deriv(i,2)+ &
                    basis(j,2)*deriv(i,1))
                cov(4,col) = 0.5d0*basis(j,3)*deriv(i,1)
                cov(5,col) = 0.5d0*basis(j,3)*deriv(i,2)
                axis = 0d0
                axis(j) = 1d0
                rot = cross(axis,d(:,i))
                col = col+3
                cov(1,col) = z*deriv(i,1)*dot_product(basis(:,1),rot)
                cov(2,col) = z*deriv(i,2)*dot_product(basis(:,2),rot)
                cov(3,col) = 0.5d0*z*(deriv(i,2)*dot_product(basis(:,1),rot)+ &
                    deriv(i,1)*dot_product(basis(:,2),rot))
                cov(4,col) = 0.5d0*(values(i)*dot_product(basis(:,1),rot)+ &
                    z*deriv(i,1)*dot_product(basis(:,3),rot))
                cov(5,col) = 0.5d0*(values(i)*dot_product(basis(:,2),rot)+ &
                    z*deriv(i,2)*dot_product(basis(:,3),rot))
            end do
        end do
        if (.not. all(ieee_is_finite(cov)) .or. &
            .not. all(ieee_is_finite(dual))) &
            error = 'Shell strain mapping is not finite'
    end subroutine
end module
