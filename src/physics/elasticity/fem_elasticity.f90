! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_elasticity
    !! Small-strain linear elasticity on planar cells.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix
    use fem_mesh, only : mesh, cell_point, cell_line, cell_line3, &
        cell_triangle, cell_triangle6, cell_quadrilateral, &
        cell_quadrilateral8, cell_quadrilateral9
    use fem_elements, only : reference_element, create_element
    use fem_mapping, only : map_gradients_2d
    use fem_quadrature, only : quadrature_rule, create_quadrature
    use fem_assembly, only : nodal_dof_map, csr_assembler, csr_pattern
    use fem_boundary_conditions, only : neumann_condition
    use fem_elasticity_materials, only : cell_id_text, &
        isotropic_elastic_material, &
        anisotropic_elastic_material, elasticity_temperature_data, &
        elastic_coefficients, plane_elastic_coefficients
    use fem_finite_strain_material, only : finite_thermal_inverse, &
        finite_material_response, finite_plane_stress_response
    implicit none
    private
    public :: isotropic_elastic_material, plane_stress, plane_strain
    public :: anisotropic_elastic_material, elasticity_temperature_data
    public :: assemble_elasticity_2d, assemble_finite_strain_2d

    integer, parameter :: plane_stress = 1, plane_strain = 2
        !! Plane stress and plane strain formulation identifiers.

    interface assemble_elasticity_2d
        module procedure assemble_isotropic_2d, assemble_anisotropic_2d
    end interface
    interface assemble_finite_strain_2d
        module procedure finite_isotropic_2d, finite_anisotropic_2d
    end interface
contains
! ------------------------------------------------------------------------------
    subroutine finite_isotropic_2d(model, materials, formulation, thickness, &
        displacement, body_force, field_name, time, tangent, residual, error, &
        traction, volume_degree, boundary_degree, temperature_nodes, &
        temperature_function, retry, residual_only, pattern)
        !! Assemble isotropic finite-strain planar residual and tangent.
        type(mesh), intent(in) :: model
            !! Reference planar mesh.
        type(isotropic_elastic_material), intent(in), dimension(:) :: materials
            !! Uniform or cell-indexed material data.
        integer, intent(in) :: formulation
            !! plane_stress or plane_strain.
        real(real64), intent(in) :: thickness
            !! Positive reference thickness.
        real(real64), intent(in), dimension(:) :: displacement
            !! Nodal displacement vector.
        real(real64), intent(in) :: body_force(2)
            !! Dead body force per unit volume.
        real(real64), intent(in) :: time
            !! Prescribed load and temperature evaluation time.
        character(*), intent(in) :: field_name
            !! Displacement field name.
        type(csr_matrix), intent(out) :: tangent
            !! Unconstrained consistent tangent.
        real(real64), allocatable, intent(out), dimension(:) :: residual
            !! Internal minus external force, including reactions.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(neumann_condition), optional, intent(in), dimension(:) :: traction
            !! Dead traction per reference surface area.
        integer, optional, intent(in) :: volume_degree
            !! Volume quadrature degree.
        integer, optional, intent(in) :: boundary_degree
            !! Boundary quadrature degree.
        real(real64), optional, intent(in), dimension(:) :: temperature_nodes
            !! Prescribed nodal temperatures.
        class(elasticity_temperature_data), optional, intent(in) :: &
            temperature_function
            !! Prescribed reference-position temperature callback.
        logical, optional, intent(out) :: retry
            !! True when the trial deformation cannot be evaluated.
        logical, optional, intent(in) :: residual_only
            !! Skip global tangent assembly when true.
        type(csr_pattern), optional, intent(inout) :: pattern
            !! Sparsity structure to reuse between assemblies of one mesh.
        call assemble_planar(model,materials,formulation,thickness,body_force, &
            field_name,time,tangent,residual,error,traction,volume_degree, &
            boundary_degree,temperature_nodes,temperature_function, &
            displacement,retry,residual_only,pattern)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine finite_anisotropic_2d(model, materials, formulation, thickness, &
        displacement, body_force, field_name, time, tangent, residual, error, &
        traction, volume_degree, boundary_degree, temperature_nodes, &
        temperature_function, retry, residual_only, pattern)
        !! Assemble anisotropic finite-strain planar residual and tangent.
        type(mesh), intent(in) :: model
            !! Reference planar mesh.
        type(anisotropic_elastic_material), intent(in), &
            dimension(:) :: materials
            !! Uniform or cell-indexed material data.
        integer, intent(in) :: formulation
            !! plane_stress or plane_strain.
        real(real64), intent(in) :: thickness
            !! Positive reference thickness.
        real(real64), intent(in), dimension(:) :: displacement
            !! Nodal displacement vector.
        real(real64), intent(in) :: body_force(2)
            !! Dead body force per unit volume.
        real(real64), intent(in) :: time
            !! Prescribed load and temperature evaluation time.
        character(*), intent(in) :: field_name
            !! Displacement field name.
        type(csr_matrix), intent(out) :: tangent
            !! Unconstrained consistent tangent.
        real(real64), allocatable, intent(out), dimension(:) :: residual
            !! Internal minus external force, including reactions.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(neumann_condition), optional, intent(in), dimension(:) :: traction
            !! Dead traction per reference surface area.
        integer, optional, intent(in) :: volume_degree
            !! Volume quadrature degree.
        integer, optional, intent(in) :: boundary_degree
            !! Boundary quadrature degree.
        real(real64), optional, intent(in), dimension(:) :: temperature_nodes
            !! Prescribed nodal temperatures.
        class(elasticity_temperature_data), optional, intent(in) :: &
            temperature_function
            !! Prescribed reference-position temperature callback.
        logical, optional, intent(out) :: retry
            !! True when the trial deformation cannot be evaluated.
        logical, optional, intent(in) :: residual_only
            !! Skip global tangent assembly when true.
        type(csr_pattern), optional, intent(inout) :: pattern
            !! Sparsity structure to reuse between assemblies of one mesh.
        call assemble_planar(model,materials,formulation,thickness,body_force, &
            field_name,time,tangent,residual,error,traction,volume_degree, &
            boundary_degree,temperature_nodes,temperature_function, &
            displacement,retry,residual_only,pattern)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assemble_isotropic_2d(model, materials, formulation, &
        thickness, body_force, field_name, time, matrix, rhs, error, &
        traction, volume_degree, boundary_degree, temperature_nodes, &
        temperature_function, load_only)
        !! Assemble planar elasticity using isotropic material constants.
        type(mesh), intent(in) :: model
            !! Supported planar mesh.
        type(isotropic_elastic_material), intent(in), dimension(:) :: materials
            !! One uniform material or one material per mesh cell.
        integer, intent(in) :: formulation
            !! plane_stress or plane_strain.
        real(real64), intent(in) :: thickness
            !! Positive reference thickness.
        real(real64), intent(in) :: body_force(2)
            !! Dead body force per unit volume.
        real(real64), intent(in) :: time
            !! Evaluation time.
        character(*), intent(in) :: field_name
            !! Displacement field name.
        type(csr_matrix), intent(out) :: matrix
            !! Unconstrained stiffness, empty on failure.
        real(real64), allocatable, intent(out), dimension(:) :: rhs
            !! Unconstrained loads, unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(neumann_condition), optional, intent(in), dimension(:) :: traction
            !! Cartesian traction components.
        integer, optional, intent(in) :: volume_degree
            !! Volume quadrature degree.
        integer, optional, intent(in) :: boundary_degree
            !! Boundary quadrature degree.
        real(real64), optional, intent(in), dimension(:) :: temperature_nodes
            !! Prescribed nodal temperatures.
        class(elasticity_temperature_data), optional, intent(in) :: &
            temperature_function
            !! Prescribed quadrature-point temperatures.
        logical, optional, intent(in) :: load_only
            !! Skip the stiffness and leave the matrix empty when true.
        call assemble_planar(model,materials,formulation,thickness,body_force, &
            field_name,time,matrix,rhs,error,traction,volume_degree, &
            boundary_degree,temperature_nodes,temperature_function, &
            residual_only=load_only)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assemble_anisotropic_2d(model, materials, formulation, &
        thickness, body_force, field_name, time, matrix, rhs, error, &
        traction, volume_degree, boundary_degree, temperature_nodes, &
        temperature_function, load_only)
        !! Assemble planar elasticity using anisotropic material constants.
        type(mesh), intent(in) :: model
            !! Supported planar mesh.
        type(anisotropic_elastic_material), intent(in), &
            dimension(:) :: materials
            !! One uniform material or one material per mesh cell.
        integer, intent(in) :: formulation
            !! plane_stress or plane_strain.
        real(real64), intent(in) :: thickness
            !! Positive reference thickness.
        real(real64), intent(in) :: body_force(2)
            !! Dead body force per unit volume.
        real(real64), intent(in) :: time
            !! Evaluation time.
        character(*), intent(in) :: field_name
            !! Displacement field name.
        type(csr_matrix), intent(out) :: matrix
            !! Unconstrained stiffness, empty on failure.
        real(real64), allocatable, intent(out), dimension(:) :: rhs
            !! Unconstrained loads, unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(neumann_condition), optional, intent(in), dimension(:) :: traction
            !! Cartesian traction components.
        integer, optional, intent(in) :: volume_degree
            !! Volume quadrature degree.
        integer, optional, intent(in) :: boundary_degree
            !! Boundary quadrature degree.
        real(real64), optional, intent(in), dimension(:) :: temperature_nodes
            !! Prescribed nodal temperatures.
        class(elasticity_temperature_data), optional, intent(in) :: &
            temperature_function
            !! Prescribed quadrature-point temperatures.
        logical, optional, intent(in) :: load_only
            !! Skip the stiffness and leave the matrix empty when true.
        call assemble_planar(model,materials,formulation,thickness,body_force, &
            field_name,time,matrix,rhs,error,traction,volume_degree, &
            boundary_degree,temperature_nodes,temperature_function, &
            residual_only=load_only)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assemble_planar(model, materials, formulation, &
        thickness, body_force, field_name, time, matrix, rhs, error, &
        traction, volume_degree, boundary_degree, temperature_nodes, &
        temperature_function, finite_state, retry, residual_only, &
        pattern)
        !! Assemble K*u=f for plane stress or plane strain.
        !! Displacements have two DOFs per node, ordered x then y. Material
        !! arrays contain either one material or one entry per mesh cell.
        !! Body forces are per unit volume; tractions are force per unit area.
        !! Both volume and edge integrals are multiplied by thickness.
        !! Essential constraints are not applied. Outputs are empty on error.
        type(mesh), intent(in) :: model
            !! XY mesh with supported planar cells and optional boundary lines.
        class(*), intent(in), dimension(:) :: materials
            !! Uniform material, or materials in mesh cell array order.
        integer, intent(in) :: formulation
            !! Either plane_stress or plane_strain.
        real(real64), intent(in) :: thickness
            !! Positive, finite out-of-plane thickness.
        real(real64), intent(in) :: body_force(2)
            !! Constant global XY body force per unit volume.
        character(*), intent(in) :: field_name
            !! Displacement field name matched to traction conditions.
        real(real64), intent(in) :: time
            !! Finite time passed to boundary value evaluations.
        type(csr_matrix), intent(out) :: matrix
            !! Unconstrained stiffness matrix, empty on failure.
        real(real64), allocatable, intent(out), dimension(:) :: rhs
            !! Unconstrained load vector, unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(neumann_condition), optional, intent(in), dimension(:) :: traction
            !! Prescribed Cartesian traction components on exterior lines.
        integer, optional, intent(in) :: volume_degree
            !! Volume quadrature degree, 2 to 13; quadratic cells require 4.
        integer, optional, intent(in) :: boundary_degree
            !! Boundary quadrature degree, 2 to 13; quadratic lines require 4.
        real(real64), optional, intent(in), dimension(:) :: temperature_nodes
            !! Nodal prescribed temperatures, exclusive with the callback.
        class(elasticity_temperature_data), optional, intent(in) :: &
            temperature_function
            !! Prescribed temperature callback.
        real(real64), optional, intent(in), dimension(:) :: finite_state
            !! Full displacement for finite-strain residual and tangent.
        logical, optional, intent(out) :: retry
            !! True if the trial deformation cannot be evaluated.
        logical, optional, intent(in) :: residual_only
            !! Skip global matrix assembly and return only the vector.
        type(csr_pattern), optional, intent(inout) :: pattern
            !! Sparsity structure to reuse between assemblies of one mesh.
        type(nodal_dof_map) :: map
        type(csr_assembler) :: assembler
        class(reference_element), allocatable :: element, line
        type(quadrature_rule) :: rule, line_rule
        real(real64), allocatable :: shape(:), ref_grad(:,:), grad(:,:)
        real(real64), allocatable :: local_matrix(:,:), local_rhs(:), b(:,:)
        real(real64), allocatable :: assembled_rhs(:)
        real(real64), allocatable :: volume_shape(:,:), volume_grad(:,:,:)
        real(real64), allocatable :: line_shape(:,:), line_grad(:,:,:)
        integer, allocatable :: dofs(:), edge_a(:), edge_b(:), edge_mid(:)
        integer, allocatable :: edge_count(:), owner(:,:), edge_cell(:,:)
        integer, allocatable :: id_table(:)
        logical, allocatable :: used(:)
        real(real64) :: constitutive(3,3), det, weight, full_c(6,6), alpha(6)
        real(real64) :: thermal(3), reference_temperature, temperature, delta
        real(real64) :: young, poisson, factor
        real(real64) :: deformation(3,3), thermal_inverse(3,3), stress(3,3)
        real(real64) :: material_tangent(3,3,3,3), energy
        real(real64) :: position(3), tangent(2), load
        integer :: nt, nvolume, edge_size, table_size, cell, kind, nn, first
        integer :: i, j, p, a, z, mid, slot, corners, degree, edge_degree
        integer :: current_kind, material_index, k, target, edge, component
        integer :: line_kind, edge_nodes(3), nedge, stat, component_row
        character(512) :: message
        character(:), allocatable :: temperature_error
        logical :: vector_only, material_retry

        if (present(retry)) retry = .false.
        vector_only = .false.
        if (present(residual_only)) vector_only = residual_only
        call model%validate(error)
        if (len(error) /= 0) return
        nt = size(model%cell_ids)
        if (present(finite_state)) then
            if (size(model%node_ids) > huge(nt)/2) then
                error = 'Planar mesh exceeds displacement capacity'
                return
            end if
            if (size(finite_state) /= 2*size(model%node_ids)) then
                error = 'Planar displacement must have two DOFs per node'
                return
            end if
            if (.not. all(ieee_is_finite(finite_state))) then
                error = 'Planar displacement must be finite'
                return
            end if
        end if
        if (formulation /= plane_stress .and. formulation /= plane_strain) then
            error = 'Elasticity formulation must be plane stress or strain'
            return
        end if
        if (.not. ieee_is_finite(thickness) .or. thickness <= 0d0 .or. &
            .not. all(ieee_is_finite(body_force)) .or. &
            .not. ieee_is_finite(time)) then
            error = 'Elasticity thickness, body force or time is invalid'
            return
        end if
        if (len_trim(field_name) == 0) then
            error = 'Elasticity field name must be nonempty'
            return
        end if
        if (size(materials) /= 1 .and. size(materials) /= nt) then
            error = 'Materials must contain one entry or one per mesh cell'
            return
        end if
        if (present(temperature_nodes) .and. present(temperature_function)) then
            error = 'Supply either nodal temperatures or a temperature callback'
            return
        end if
        if (present(temperature_nodes)) then
            if (size(temperature_nodes) /= size(model%node_ids)) then
                error = 'Temperature requires one value per node'
                return
            end if
            if (.not. all(ieee_is_finite(temperature_nodes))) then
                error = 'Nodal temperatures must be finite'
                return
            end if
        end if
        if (.not. all(ieee_is_finite(model%coordinates)) .or. &
            any(model%coordinates(3,:) /= 0d0)) then
            error = 'Elasticity mesh must have finite XY coordinates'
            return
        end if
        degree = 2
        edge_degree = 2
        if (any(model%cell_types == cell_triangle6) .or. &
            any(model%cell_types == cell_quadrilateral8) .or. &
            any(model%cell_types == cell_quadrilateral9)) then
            degree = 4
            edge_degree = 4
        end if
        if (present(volume_degree)) degree = volume_degree
        if (present(boundary_degree)) edge_degree = boundary_degree
        if (degree < 2 .or. degree > 13 .or. edge_degree < 2 .or. &
            edge_degree > 13) then
            error = 'Elasticity quadrature degrees must be between 2 and 13'
            return
        end if
        if ((any(model%cell_types == cell_triangle6) .or. &
            any(model%cell_types == cell_quadrilateral8) .or. &
            any(model%cell_types == cell_quadrilateral9)) .and. &
            degree < 4) then
            error = 'Quadratic cells require volume degree 4 to 13'
            return
        end if
        nvolume = count(model%cell_types == cell_triangle .or. &
            model%cell_types == cell_triangle6 .or. &
            model%cell_types == cell_quadrilateral .or. &
            model%cell_types == cell_quadrilateral8 .or. &
            model%cell_types == cell_quadrilateral9)
        if (nvolume == 0 .or. size(model%node_ids) == 0) then
            error = 'Elasticity mesh must contain planar cells and nodes'
            return
        end if
        if (nvolume > (huge(nvolume)-1)/8 .or. nt > (huge(nt)-1)/2) then
            error = 'Elasticity mesh exceeds lookup capacity'
            return
        end if
        edge_size = 8*nvolume+1
        table_size = 2*nt+1
        allocate(used(size(model%node_ids)),id_table(table_size), &
            edge_a(edge_size),edge_b(edge_size),edge_mid(edge_size), &
            edge_count(edge_size),owner(2,edge_size), &
            edge_cell(2,edge_size),stat=stat,errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate elasticity workspace: '//trim(message)
            return
        end if
        used = .false.
        id_table = 0
        edge_a = 0
        edge_b = 0
        edge_mid = 0
        edge_count = 0
        owner = 0
        edge_cell = 0
        do cell = 1, nt
            slot = int(modulo(model%cell_ids(cell),int(table_size,int64)))+1
            do while (id_table(slot) /= 0)
                if (model%cell_ids(abs(id_table(slot))) == &
                    model%cell_ids(cell)) exit
                slot = mod(slot,table_size)+1
            end do
            if (id_table(slot) == 0) then
                id_table(slot) = cell
            else
                id_table(slot) = -abs(id_table(slot))
            end if
            kind = model%cell_types(cell)
            select case (kind)
            case (cell_point,cell_line,cell_line3)
                cycle
            case (cell_triangle,cell_triangle6,cell_quadrilateral, &
                cell_quadrilateral8,cell_quadrilateral9)
                first = model%offsets(cell)
                nn = model%offsets(cell+1)-first
                used(model%connectivity(first:first+nn-1)) = .true.
                corners = 3
                if (kind == cell_quadrilateral .or. &
                    kind == cell_quadrilateral8 .or. &
                    kind == cell_quadrilateral9) corners = 4
                do i = 1, corners
                    a = model%connectivity(first+i-1)
                    z = model%connectivity(first+mod(i,corners))
                    slot = edge_slot(min(a,z),max(a,z))
                    mid = 0
                    if (nn >= 2*corners) &
                        mid = model%connectivity(first+corners+i-1)
                    if (edge_count(slot) > 0) then
                        if (edge_mid(slot) /= mid) then
                            error = 'Elasticity cells have nonconforming edges'
                            return
                        end if
                    end if
                    edge_a(slot) = min(a,z)
                    edge_b(slot) = max(a,z)
                    edge_mid(slot) = mid
                    edge_count(slot) = edge_count(slot)+1
                end do
            case default
                error = 'Unsupported cell in planar elasticity mesh'
                return
            end select
        end do
        if (.not. all(used)) then
            error = 'Every elasticity node must belong to a volume cell'
            return
        end if
        call map%initialize(model,2,error)
        if (len(error) /= 0) return
        if (vector_only) then
            allocate(assembled_rhs(map%size()))
            assembled_rhs = 0d0
        else
            if (present(pattern)) then
                call map%update_pattern(model,2,pattern,error)
                if (len(error) /= 0) return
                call assembler%initialize_with_pattern(pattern,error)
            else
                call assembler%initialize(map%size(),error)
            end if
            if (len(error) /= 0) return
        end if
        current_kind = 0
        do cell = 1, nt
            kind = model%cell_types(cell)
            if (kind == cell_point .or. kind == cell_line .or. &
                kind == cell_line3) cycle
            material_index = 1
            if (size(materials) /= 1) material_index = cell
            if (present(finite_state)) then
                call elastic_coefficients(materials,material_index,full_c, &
                    alpha,reference_temperature,error)
                if (len(error) /= 0) then
                    error = 'Material on cell '// &
                        trim(cell_id_text(model%cell_ids(cell)))//': '//error
                    return
                end if
            else
                select type (materials)
                type is (isotropic_elastic_material)
                    if (formulation == plane_stress) then
                        young = materials(material_index)%young
                        poisson = materials(material_index)%poisson
                        reference_temperature = &
                            materials(material_index)%reference_temperature
                        factor = materials(material_index)%expansion
                        if (.not. ieee_is_finite(young) .or. &
                            .not. ieee_is_finite(poisson) .or. &
                            .not. ieee_is_finite(reference_temperature) .or. &
                            .not. ieee_is_finite(factor) .or. &
                            young <= 0d0 .or. poisson <= -1d0 .or. &
                            poisson >= 0.5d0) then
                            error = 'Invalid material on cell '// &
                                trim(cell_id_text(model%cell_ids(cell)))
                            return
                        end if
                        constitutive = 0d0
                        constitutive(1,1) = young/(1d0-poisson*poisson)
                        constitutive(2,2) = constitutive(1,1)
                        constitutive(1,2) = poisson*constitutive(1,1)
                        constitutive(2,1) = constitutive(1,2)
                        constitutive(3,3) = (young/(1d0+poisson))/2d0
                        thermal = matmul(constitutive,[factor,factor,0d0])
                    else
                        call reduce_material()
                        if (len(error) /= 0) return
                    end if
                class default
                    call reduce_material()
                    if (len(error) /= 0) return
                end select
                if (.not. all(ieee_is_finite(constitutive)) .or. &
                    .not. all(ieee_is_finite(thermal))) then
                    error = 'Invalid material matrix on cell '// &
                        trim(cell_id_text(model%cell_ids(cell)))
                    return
                end if
            end if
            if (kind /= current_kind) then
                call create_element(kind,element,error)
                if (len(error) /= 0) return
                call create_quadrature(kind,degree,rule,error)
                if (len(error) /= 0) return
                if (allocated(volume_shape)) &
                    deallocate(volume_shape,volume_grad)
                allocate(volume_shape(element%node_count(), &
                    size(rule%weights)),volume_grad(element%node_count(), &
                    2,size(rule%weights)))
                do p = 1, size(rule%weights)
                    call element%evaluate(rule%points(:,p),shape,error, &
                        ref_grad)
                    if (len(error) /= 0) return
                    volume_shape(:,p) = shape
                    volume_grad(:,:,p) = ref_grad
                end do
                current_kind = kind
            end if
            call map%cell_dofs(cell,dofs,error)
            if (len(error) /= 0) return
            first = model%offsets(cell)
            nn = model%offsets(cell+1)-first
            if (allocated(local_matrix)) deallocate(local_matrix,local_rhs,b)
            allocate(local_matrix(2*nn,2*nn),local_rhs(2*nn),b(3,2*nn))
            local_matrix = 0d0
            local_rhs = 0d0
            do p = 1, size(rule%weights)
                call map_gradients_2d(model%coordinates(1:2, &
                    model%connectivity(first:first+nn-1)),volume_grad(:,:,p), &
                    grad,det,error)
                if (len(error) /= 0) then
                    error = 'Elasticity cell '// &
                        trim(cell_id_text(model%cell_ids(cell)))//': '//error
                    return
                end if
                weight = (det*rule%weights(p))*thickness
                if (.not. ieee_is_finite(weight) .or. weight <= 0d0) then
                    error = 'Elasticity integration weight is not representable'
                    return
                end if
                b = 0d0
                ! The third row is engineering shear strain, not tensor shear.
                do i = 1, nn
                    b(1,2*i-1) = grad(i,1)
                    b(2,2*i) = grad(i,2)
                    b(3,2*i-1) = grad(i,2)
                    b(3,2*i) = grad(i,1)
                    local_rhs(2*i-1:2*i) = local_rhs(2*i-1:2*i) + &
                        (weight*volume_shape(i,p))*body_force
                end do
                delta = 0d0
                if (present(temperature_nodes)) then
                    temperature = dot_product(volume_shape(:,p), &
                        temperature_nodes(model%connectivity( &
                        first:first+nn-1)))
                    delta = temperature-reference_temperature
                else if (present(temperature_function)) then
                    position = matmul(model%coordinates(:,model%connectivity( &
                        first:first+nn-1)),volume_shape(:,p))
                    if (.not. all(ieee_is_finite(position))) then
                        error = 'Temperature quadrature position is not finite'
                        return
                    end if
                    call temperature_function%evaluate(position,time,cell, &
                        model%cell_ids(cell),temperature,temperature_error)
                    if (.not. allocated(temperature_error)) then
                        error = 'Temperature callback did not return status'
                        return
                    else if (len(temperature_error) /= 0) then
                        error = 'Temperature callback: '//temperature_error
                        return
                    end if
                    delta = temperature-reference_temperature
                end if
                if (.not. ieee_is_finite(delta)) then
                    error = 'Temperature change must be finite'
                    return
                end if
                if (present(finite_state)) then
                    call finite_thermal_inverse(alpha,delta,thermal_inverse, &
                        error)
                    if (len(error) /= 0) return
                    deformation = 0d0
                    do component_row = 1, 3
                        deformation(component_row,component_row) = 1d0
                    end do
                    do i = 1, nn
                        a = model%connectivity(first+i-1)
                        do component_row = 1, 2
                            deformation(component_row,:2) = &
                                deformation(component_row,:2) + &
                                finite_state(2*a-2+component_row)*grad(i,:)
                        end do
                    end do
                    if (formulation == plane_stress) then
                        call finite_plane_stress_response(deformation, &
                            thermal_inverse,full_c,stress,material_tangent, &
                            energy,error,.not.vector_only,material_retry)
                    else
                        call finite_material_response(deformation, &
                            thermal_inverse,full_c,stress,material_tangent, &
                            energy,error,.not.vector_only,material_retry)
                    end if
                    if (len(error) /= 0) then
                        if (present(retry)) retry = material_retry
                        error = 'Elasticity cell '// &
                            trim(cell_id_text(model%cell_ids(cell)))// &
                            ': '//error
                        return
                    end if
                    do i = 1, nn
                        do component_row = 1, 2
                            local_rhs(2*i-2+component_row) = &
                                local_rhs(2*i-2+component_row) - weight* &
                                dot_product(stress(component_row,:2),grad(i,:))
                            if (vector_only) cycle
                            do j = 1, nn
                                do z = 1, 2
                                    local_matrix(2*i-2+component_row, &
                                        2*j-2+z) = &
                                        local_matrix(2*i-2+component_row, &
                                        2*j-2+z) + weight*dot_product( &
                                        grad(i,:),matmul(material_tangent( &
                                        component_row,:2,z,:2),grad(j,:)))
                                end do
                            end do
                        end do
                    end do
                else
                    local_rhs = local_rhs+weight*delta* &
                        matmul(transpose(b),thermal)
                    if (.not. vector_only) local_matrix = local_matrix + &
                        weight*matmul(transpose(b),matmul(constitutive,b))
                end if
            end do
            if (.not. all(ieee_is_finite(local_matrix)) .or. &
                .not. all(ieee_is_finite(local_rhs))) then
                error = 'Elasticity volume contributions are not finite'
                return
            end if
            if (vector_only) then
                do i = 1, size(dofs)
                    assembled_rhs(dofs(i)) = assembled_rhs(dofs(i))+local_rhs(i)
                end do
            else
                call assembler%add(dofs,error,local_matrix,local_rhs)
                if (len(error) /= 0) return
            end if
        end do
        if (present(traction)) then
            current_kind = 0
            do k = 1, size(traction)
                call traction(k)%validate(error)
                if (len(error) /= 0) return
                component = traction(k)%component
                if (trim(traction(k)%field_name) /= trim(field_name) .or. &
                    component < 1 .or. component > 2) then
                    error = 'Traction must match the displacement field'
                    return
                end if
                do target = 1, size(traction(k)%target_ids)
                    slot = int(modulo(traction(k)%target_ids(target), &
                        int(table_size,int64)))+1
                    do while (id_table(slot) /= 0)
                        edge = abs(id_table(slot))
                        if (model%cell_ids(edge) == &
                            traction(k)%target_ids(target)) exit
                        slot = mod(slot,table_size)+1
                    end do
                    if (id_table(slot) <= 0) then
                        error = 'Traction cell ID is missing or ambiguous'
                        return
                    end if
                    edge = id_table(slot)
                    line_kind = model%cell_types(edge)
                    if (line_kind /= cell_line .and. &
                        line_kind /= cell_line3) then
                        error = 'Traction target must be a line cell'
                        return
                    end if
                    nedge = 2
                    if (line_kind == cell_line3) nedge = 3
                    if (nedge == 3 .and. edge_degree < 4) then
                        error = 'Quadratic lines need boundary degree 4 to 13'
                        return
                    end if
                    first = model%offsets(edge)
                    edge_nodes(:nedge) = &
                        model%connectivity(first:first+nedge-1)
                    slot = edge_slot(minval(edge_nodes(:2)), &
                        maxval(edge_nodes(:2)))
                    mid = 0
                    if (nedge == 3) mid = edge_nodes(3)
                    if (edge_count(slot) /= 1 .or. edge_mid(slot) /= mid) then
                        error = 'Traction target must match an exterior edge'
                        return
                    end if
                    if (owner(component,slot) /= 0) then
                        if (owner(component,slot) == k .and. &
                            edge_cell(component,slot) == edge) cycle
                        error = 'Traction descriptions overlap on an edge'
                        return
                    end if
                    owner(component,slot) = k
                    edge_cell(component,slot) = edge
                    if (line_kind /= current_kind) then
                        call create_element(line_kind,line,error)
                        if (len(error) /= 0) return
                        call create_quadrature(line_kind,edge_degree, &
                            line_rule,error)
                        if (len(error) /= 0) return
                        if (allocated(line_shape)) &
                            deallocate(line_shape,line_grad)
                        allocate(line_shape(nedge,size(line_rule%weights)), &
                            line_grad(nedge,1,size(line_rule%weights)))
                        do p = 1, size(line_rule%weights)
                            call line%evaluate(line_rule%points(:,p),shape, &
                                error,ref_grad)
                            if (len(error) /= 0) return
                            line_shape(:,p) = shape
                            line_grad(:,:,p) = ref_grad
                        end do
                        current_kind = line_kind
                    end if
                    if (allocated(local_rhs)) deallocate(local_rhs)
                    allocate(local_rhs(2*nedge))
                    local_rhs = 0d0
                    do p = 1, size(line_rule%weights)
                        position = matmul(model%coordinates(:, &
                            edge_nodes(:nedge)),line_shape(:,p))
                        tangent = 0d0
                        do i = 2, nedge
                            tangent = tangent + &
                                (model%coordinates(1:2,edge_nodes(i))- &
                                model%coordinates(1:2,edge_nodes(1)))* &
                                line_grad(i,1,p)
                        end do
                        weight = (norm2(tangent)*line_rule%weights(p))* &
                            thickness
                        if (.not. all(ieee_is_finite(position)) .or. &
                            .not. ieee_is_finite(weight) .or. &
                            weight <= 0d0) then
                            error = 'Traction boundary mapping is invalid'
                            return
                        end if
                        load = traction(k)%flux%evaluate(position,time)
                        if (.not. ieee_is_finite(load)) then
                            error = 'Traction value must be finite'
                            return
                        end if
                        do i = 1, nedge
                            j = 2*i-2+component
                            local_rhs(j) = local_rhs(j)+ &
                                weight*line_shape(i,p)*load
                        end do
                    end do
                    if (.not. all(ieee_is_finite(local_rhs))) then
                        error = 'Traction contribution is not finite'
                        return
                    end if
                    call map%cell_dofs(edge,dofs,error)
                    if (len(error) /= 0) return
                    if (vector_only) then
                        do i = 1, size(dofs)
                            assembled_rhs(dofs(i)) = &
                                assembled_rhs(dofs(i))+local_rhs(i)
                        end do
                    else
                        call assembler%add(dofs,error,vector=local_rhs)
                        if (len(error) /= 0) return
                    end if
                end do
            end do
        end if
        if (vector_only) then
            if (.not. all(ieee_is_finite(assembled_rhs))) then
                error = 'Planar residual accumulation is not finite'
                return
            end if
            call move_alloc(assembled_rhs,rhs)
        else
            call assembler%finalize(matrix,rhs,error)
        end if
        if (len(error) == 0 .and. present(finite_state)) rhs = -rhs
    contains
! ------------------------------------------------------------------------------
        subroutine reduce_material()
            !! Reduce a validated three-dimensional material to the XY plane.
            call elastic_coefficients(materials,material_index,full_c,alpha, &
                reference_temperature,error)
            if (len(error) == 0) call plane_elastic_coefficients(full_c, &
                alpha,formulation == plane_stress,constitutive,thermal,error)
            if (len(error) /= 0) &
                error = 'Material on cell '// &
                    trim(cell_id_text(model%cell_ids(cell)))//': '//error
        end subroutine
! ------------------------------------------------------------------------------
        integer function edge_slot(first_node, second_node) result(index)
            !! Find the hash slot for an ordered pair of node positions.
            integer, intent(in) :: first_node
                !! Smaller endpoint index.
            integer, intent(in) :: second_node
                !! Larger endpoint index.
            index = int(modulo(int(first_node,int64)*2147483647_int64+ &
                int(second_node,int64),int(edge_size,int64)))+1
            do while (edge_a(index) /= 0)
                if (edge_a(index) == first_node .and. &
                    edge_b(index) == second_node) exit
                index = mod(index,edge_size)+1
            end do
        end function
    end subroutine
end module
