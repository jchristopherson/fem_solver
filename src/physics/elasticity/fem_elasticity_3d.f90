! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_elasticity_3d
    !! Small-strain linear elasticity on three-dimensional solid cells.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix
    use fem_mesh, only : mesh, cell_point, cell_line, cell_line3, &
        cell_triangle, cell_triangle6, cell_quadrilateral, &
        cell_quadrilateral8, cell_tetrahedron, cell_tetrahedron10, &
        cell_hexahedron, cell_hexahedron20
    use fem_elements, only : reference_element, create_element
    use fem_mapping, only : map_gradients_3d
    use fem_quadrature, only : quadrature_rule, create_quadrature
    use fem_assembly, only : nodal_dof_map, csr_assembler, csr_pattern
    use fem_boundary_conditions, only : neumann_condition
    use fem_elasticity_materials, only : cell_id_text, &
        isotropic_elastic_material, &
        anisotropic_elastic_material, elasticity_temperature_data, &
        elastic_coefficients
    use fem_finite_strain_material, only : finite_thermal_inverse, &
        finite_material_response
    implicit none
    private
    public :: assemble_elasticity_3d, assemble_finite_strain_3d
    interface assemble_elasticity_3d
        module procedure assemble_isotropic_3d, assemble_anisotropic_3d
    end interface
    interface assemble_finite_strain_3d
        module procedure finite_isotropic_3d, finite_anisotropic_3d
    end interface
contains
! ------------------------------------------------------------------------------
    subroutine finite_isotropic_3d(model, materials, displacement, body_force, &
        field_name, time, tangent, residual, error, traction, volume_degree, &
        boundary_degree, temperature_nodes, temperature_function, retry, &
        residual_only, pattern)
        !! Assemble a total-Lagrangian isotropic solid residual and tangent.
        type(mesh), intent(in) :: model
            !! Reference solid mesh.
        type(isotropic_elastic_material), intent(in), dimension(:) :: materials
            !! Uniform or cell-indexed material data.
        real(real64), intent(in), dimension(:) :: displacement
            !! Nodal displacement vector.
        real(real64), intent(in) :: body_force(3)
            !! Dead body force per unit volume.
        real(real64), intent(in) :: time
            !! Evaluation time.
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
            !! True for an orientation-reversing displacement trial.
        logical, optional, intent(in) :: residual_only
            !! Skip global tangent assembly when true.
        type(csr_pattern), optional, intent(inout) :: pattern
            !! Sparsity structure to reuse between assemblies of one mesh.
        call assemble_solid(model,materials,body_force,field_name,time, &
            tangent,residual,error,traction,volume_degree,boundary_degree, &
            temperature_nodes,temperature_function,displacement,retry, &
            residual_only,pattern)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine finite_anisotropic_3d(model, materials, displacement, &
        body_force, field_name, time, tangent, residual, error, traction, &
        volume_degree, boundary_degree, temperature_nodes, &
        temperature_function, retry, residual_only, pattern)
        !! Assemble a total-Lagrangian anisotropic solid residual and tangent.
        type(mesh), intent(in) :: model
            !! Reference solid mesh.
        type(anisotropic_elastic_material), intent(in), &
            dimension(:) :: materials
            !! Uniform or cell-indexed material data.
        real(real64), intent(in), dimension(:) :: displacement
            !! Nodal displacement vector.
        real(real64), intent(in) :: body_force(3)
            !! Dead body force per unit volume.
        real(real64), intent(in) :: time
            !! Evaluation time.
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
            !! True for an orientation-reversing displacement trial.
        logical, optional, intent(in) :: residual_only
            !! Skip global tangent assembly when true.
        type(csr_pattern), optional, intent(inout) :: pattern
            !! Sparsity structure to reuse between assemblies of one mesh.
        call assemble_solid(model,materials,body_force,field_name,time, &
            tangent,residual,error,traction,volume_degree,boundary_degree, &
            temperature_nodes,temperature_function,displacement,retry, &
            residual_only,pattern)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assemble_isotropic_3d(model, materials, body_force, field_name, &
        time, matrix, rhs, error, traction, volume_degree, boundary_degree, &
        temperature_nodes, temperature_function, load_only)
        !! Assemble a solid using isotropic material constants.
        type(mesh), intent(in) :: model
            !! Supported three-dimensional solid mesh.
        type(isotropic_elastic_material), intent(in), dimension(:) :: materials
            !! One uniform material or one material per mesh cell.
        real(real64), intent(in) :: body_force(3)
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
            !! Cartesian traction components on exterior faces.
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
        call assemble_solid(model,materials,body_force,field_name,time,matrix, &
            rhs,error,traction,volume_degree,boundary_degree, &
            temperature_nodes,temperature_function, &
            residual_only=load_only)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assemble_anisotropic_3d(model, materials, body_force, &
        field_name, time, matrix, rhs, error, traction, volume_degree, &
        boundary_degree, &
        temperature_nodes, temperature_function, load_only)
        !! Assemble a solid using anisotropic material constants.
        type(mesh), intent(in) :: model
            !! Supported three-dimensional solid mesh.
        type(anisotropic_elastic_material), intent(in), &
            dimension(:) :: materials
            !! One uniform material or one material per mesh cell.
        real(real64), intent(in) :: body_force(3)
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
            !! Cartesian traction components on exterior faces.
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
        call assemble_solid(model,materials,body_force,field_name,time,matrix, &
            rhs,error,traction,volume_degree,boundary_degree, &
            temperature_nodes,temperature_function, &
            residual_only=load_only)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assemble_solid(model, materials, body_force, field_name, time, &
        matrix, rhs, error, traction, volume_degree, boundary_degree, &
        temperature_nodes, temperature_function, finite_state, retry, &
        residual_only, pattern)
        !! Assemble solid stiffness, body force, thermal load and traction.
        type(mesh), intent(in) :: model
            !! Supported solid mesh.
        class(*), intent(in), dimension(:) :: materials
            !! Uniform or cell-indexed supported material array.
        real(real64), intent(in) :: body_force(3)
            !! Dead body force per unit volume.
        real(real64), intent(in) :: time
            !! Evaluation time.
        character(*), intent(in) :: field_name
            !! Displacement field name.
        type(csr_matrix), intent(out) :: matrix
            !! Unconstrained stiffness, empty on failure.
        real(real64), allocatable, intent(out), dimension(:) :: rhs
            !! Unconstrained load vector, unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(neumann_condition), optional, intent(in), dimension(:) :: traction
            !! Cartesian traction descriptions.
        integer, optional, intent(in) :: volume_degree
            !! Volume quadrature degree.
        integer, optional, intent(in) :: boundary_degree
            !! Boundary quadrature degree.
        real(real64), optional, intent(in), dimension(:) :: temperature_nodes
            !! Nodal prescribed temperatures.
        class(elasticity_temperature_data), optional, intent(in) :: &
            temperature_function
            !! Temperature callback, exclusive with nodal temperatures.
        real(real64), optional, intent(in), dimension(:) :: finite_state
            !! Full displacement for finite-strain residual and tangent.
        logical, optional, intent(out) :: retry
            !! True if the trial deformation reverses orientation.
        logical, optional, intent(in) :: residual_only
            !! Skip global matrix assembly and return only the vector.
        type(csr_pattern), optional, intent(inout) :: pattern
            !! Sparsity structure to reuse between assemblies of one mesh.
        integer, parameter :: tetra_faces(6,4) = reshape([ &
            1,2,3,5,6,7, 1,2,4,5,9,8, &
            1,3,4,7,10,8, 2,3,4,6,10,9],[6,4])
        integer, parameter :: hex_faces(8,6) = reshape([ &
            1,2,3,4,9,10,11,12, 5,6,7,8,13,14,15,16, &
            1,2,6,5,9,18,13,17, 2,3,7,6,10,19,14,18, &
            3,4,8,7,11,20,15,19, 4,1,5,8,12,17,16,20],[8,6])
        type(nodal_dof_map) :: map
        type(csr_assembler) :: assembler
        class(reference_element), allocatable :: element, face
        type(quadrature_rule) :: rule, face_rule
        integer, allocatable :: dofs(:), id_table(:), keys(:,:), edges(:,:,:)
        integer, allocatable :: counts(:), owner(:,:), owner_cell(:,:)
        logical, allocatable :: used(:)
        real(real64), allocatable :: shape(:), ref_grad(:,:), grad(:,:), b(:,:)
        real(real64), allocatable :: local_matrix(:,:), local_rhs(:)
        real(real64), allocatable :: assembled_rhs(:)
        real(real64), allocatable :: volume_shape(:,:), volume_grad(:,:,:)
        real(real64), allocatable :: face_shape(:,:), face_grad(:,:,:)
        real(real64) :: c(6,6), alpha(6), thermal(6), reference_temperature
        real(real64) :: position(3), tangent(3,2), normal(3), weight, det
        real(real64) :: value, delta, load, scale
        real(real64) :: deformation(3,3), thermal_inverse(3,3), stress(3,3)
        real(real64) :: material_tangent(3,3,3,3), energy
        integer :: nt, nvolume, table_size, face_size, cell, kind, nn, first
        integer :: degree, face_degree, current_kind, i, j, p, k, target, slot
        integer :: nf, corners, nface, nodes(20), face_nodes(8), key(4)
        integer :: signature(3,4), material_index, index, component, fkind
        integer :: stat, a, z
        character(512) :: message
        character(:), allocatable :: data_error
        logical :: vector_only, material_retry, finite

        if (present(retry)) retry = .false.
        vector_only = .false.
        if (present(residual_only)) vector_only = residual_only
        call model%validate(error)
        if (len(error) /= 0) return
        nt = size(model%cell_ids)
        if (present(finite_state)) then
            if (size(model%node_ids) > huge(nt)/3) then
                error = 'Solid mesh exceeds displacement capacity'
                return
            end if
            if (size(finite_state) /= 3*size(model%node_ids)) then
                error = 'Solid displacement must have three DOFs per node'
                return
            end if
            if (.not. all(ieee_is_finite(finite_state))) then
                error = 'Solid displacement must be finite'
                return
            end if
        end if
        if (.not. all(ieee_is_finite(model%coordinates)) .or. &
            .not. all(ieee_is_finite(body_force)) .or. &
            .not. ieee_is_finite(time) .or. len_trim(field_name) == 0) then
            error = 'Solid mesh, loads, field name or time is invalid'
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
        nvolume = count(model%cell_types == cell_tetrahedron .or. &
            model%cell_types == cell_tetrahedron10 .or. &
            model%cell_types == cell_hexahedron .or. &
            model%cell_types == cell_hexahedron20)
        if (nvolume == 0 .or. size(model%node_ids) == 0) then
            error = 'Elasticity mesh must contain solid cells and nodes'
            return
        end if
        degree = 2
        face_degree = 2
        if (any(model%cell_types == cell_tetrahedron10) .or. &
            any(model%cell_types == cell_hexahedron20)) then
            degree = 4
            face_degree = 4
        end if
        if (present(volume_degree)) degree = volume_degree
        if (present(boundary_degree)) face_degree = boundary_degree
        if (degree < 2 .or. degree > 13 .or. face_degree < 2 .or. &
            face_degree > 13) then
            error = 'Solid quadrature degrees must be between 2 and 13'
            return
        end if
        if ((any(model%cell_types == cell_tetrahedron10) .or. &
            any(model%cell_types == cell_hexahedron20)) .and. degree < 4) then
            error = 'Quadratic solids require volume degree 4 to 13'
            return
        end if
        if (nvolume > (huge(nvolume)-1)/12 .or. nt > (huge(nt)-1)/2) then
            error = 'Solid mesh exceeds lookup capacity'
            return
        end if
        table_size = 2*nt+1
        face_size = 12*nvolume+1
        allocate(used(size(model%node_ids)),id_table(table_size), &
            keys(4,face_size),edges(3,4,face_size),counts(face_size), &
            owner(3,face_size),owner_cell(3,face_size),stat=stat,errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate solid workspace: '//trim(message)
            return
        end if
        used = .false.
        id_table = 0
        keys = 0
        edges = 0
        counts = 0
        owner = 0
        owner_cell = 0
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
            case (cell_point,cell_line,cell_line3,cell_triangle, &
                cell_triangle6,cell_quadrilateral,cell_quadrilateral8)
                cycle
            case (cell_tetrahedron,cell_tetrahedron10,cell_hexahedron, &
                cell_hexahedron20)
                first = model%offsets(cell)
                nn = model%offsets(cell+1)-first
                nodes(:nn) = model%connectivity(first:first+nn-1)
                used(nodes(:nn)) = .true.
                corners = 3
                nf = 4
                if (kind == cell_hexahedron .or. &
                    kind == cell_hexahedron20) then
                    corners = 4
                    nf = 6
                end if
                nface = corners
                if (kind == cell_tetrahedron10 .or. &
                    kind == cell_hexahedron20) nface = 2*corners
                do i = 1, nf
                    if (corners == 3) then
                        face_nodes(:nface) = nodes(tetra_faces(:nface,i))
                    else
                        face_nodes(:nface) = nodes(hex_faces(:nface,i))
                    end if
                    call face_signature(face_nodes(:nface),corners,key, &
                        signature)
                    slot = face_slot(key)
                    if (counts(slot) > 0) then
                        if (any(edges(:,:,slot) /= signature)) then
                            error = 'Solid cells have nonconforming faces'
                            return
                        end if
                    end if
                    keys(:,slot) = key
                    edges(:,:,slot) = signature
                    counts(slot) = counts(slot)+1
                end do
            case default
                error = 'Unsupported cell in solid elasticity mesh'
                return
            end select
        end do
        if (.not. all(used)) then
            error = 'Every solid node must belong to a volume cell'
            return
        end if
        call map%initialize(model,3,error)
        if (len(error) /= 0) return
        if (vector_only) then
            allocate(assembled_rhs(map%size()))
            assembled_rhs = 0d0
        else
            if (present(pattern)) then
                call map%update_pattern(model,3,pattern,error)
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
            if (kind /= cell_tetrahedron .and. &
                kind /= cell_tetrahedron10 .and. kind /= cell_hexahedron &
                .and. kind /= cell_hexahedron20) cycle
            material_index = 1
            if (size(materials) /= 1) material_index = cell
            call elastic_coefficients(materials,material_index,c,alpha, &
                reference_temperature,error)
            if (len(error) /= 0) then
                error = 'Material on cell '// &
                    trim(cell_id_text(model%cell_ids(cell)))//': '//error
                return
            end if
            thermal = matmul(c,alpha)
            if (.not. all(ieee_is_finite(thermal))) then
                error = 'Thermal coefficients are not finite'
                return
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
                    3,size(rule%weights)))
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
            nodes(:nn) = model%connectivity(first:first+nn-1)
            if (allocated(local_rhs)) deallocate(local_rhs,b)
            allocate(local_rhs(3*nn),b(6,3*nn))
            if (.not. vector_only) then
                if (allocated(local_matrix)) deallocate(local_matrix)
                allocate(local_matrix(3*nn,3*nn),source=0d0)
            end if
            local_rhs = 0d0
            do p = 1, size(rule%weights)
                call map_gradients_3d(model%coordinates(:,nodes(:nn)), &
                    volume_grad(:,:,p),grad,det,error)
                if (len(error) /= 0) then
                    error = 'Elasticity cell '// &
                        trim(cell_id_text(model%cell_ids(cell)))//': '//error
                    return
                end if
                weight = det*rule%weights(p)
                if (.not. ieee_is_finite(weight) .or. weight <= 0d0) then
                    error = 'Solid integration weight is not representable'
                    return
                end if
                b = 0d0
                do i = 1, nn
                    j = 3*i-2
                    b(1,j) = grad(i,1)
                    b(2,j+1) = grad(i,2)
                    b(3,j+2) = grad(i,3)
                    b(4,j) = grad(i,2)
                    b(4,j+1) = grad(i,1)
                    b(5,j+1) = grad(i,3)
                    b(5,j+2) = grad(i,2)
                    b(6,j) = grad(i,3)
                    b(6,j+2) = grad(i,1)
                    local_rhs(j:j+2) = local_rhs(j:j+2) + &
                        (weight*volume_shape(i,p))*body_force
                end do
                delta = 0d0
                if (present(temperature_nodes)) then
                    value = dot_product(volume_shape(:,p), &
                        temperature_nodes(nodes(:nn)))
                    delta = value-reference_temperature
                else if (present(temperature_function)) then
                    position = matmul(model%coordinates(:,nodes(:nn)), &
                        volume_shape(:,p))
                    if (.not. all(ieee_is_finite(position))) then
                        error = 'Temperature quadrature position is not finite'
                        return
                    end if
                    call temperature_function%evaluate(position,time,cell, &
                        model%cell_ids(cell),value,data_error)
                    if (.not. allocated(data_error)) then
                        error = 'Temperature callback did not return status'
                        return
                    else if (len(data_error) /= 0) then
                        error = 'Temperature callback: '//data_error
                        return
                    end if
                    delta = value-reference_temperature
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
                    do a = 1, 3
                        deformation(a,a) = 1d0
                    end do
                    do i = 1, nn
                        do a = 1, 3
                            deformation(a,:) = deformation(a,:) + &
                                finite_state(3*nodes(i)-3+a)*grad(i,:)
                        end do
                    end do
                    call finite_material_response(deformation,thermal_inverse, &
                        c,stress,material_tangent,energy,error, &
                        .not.vector_only,material_retry)
                    if (len(error) /= 0) then
                        if (present(retry)) retry = material_retry
                        error = 'Elasticity cell '// &
                            trim(cell_id_text(model%cell_ids(cell)))// &
                            ': '//error
                        return
                    end if
                    do i = 1, nn
                        do a = 1, 3
                            local_rhs(3*i-3+a) = local_rhs(3*i-3+a) - &
                                weight*dot_product(stress(a,:),grad(i,:))
                            if (vector_only) cycle
                            do j = 1, nn
                                do z = 1, 3
                                    local_matrix(3*i-3+a,3*j-3+z) = &
                                        local_matrix(3*i-3+a,3*j-3+z) + &
                                        weight*dot_product(grad(i,:),matmul( &
                                        material_tangent(a,:,z,:),grad(j,:)))
                                end do
                            end do
                        end do
                    end do
                else
                    local_rhs = local_rhs+ &
                        weight*delta*matmul(transpose(b),thermal)
                    if (.not. vector_only) local_matrix = local_matrix+ &
                        weight*matmul(transpose(b),matmul(c,b))
                end if
            end do
            finite = all(ieee_is_finite(local_rhs))
            if (.not. vector_only) &
                finite = finite .and. all(ieee_is_finite(local_matrix))
            if (.not. finite) then
                error = 'Solid volume contributions are not finite'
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
                    component < 1 .or. component > 3) then
                    error = 'Traction must match the displacement field'
                    return
                end if
                do target = 1, size(traction(k)%target_ids)
                    slot = int(modulo(traction(k)%target_ids(target), &
                        int(table_size,int64)))+1
                    do while (id_table(slot) /= 0)
                        index = abs(id_table(slot))
                        if (model%cell_ids(index) == &
                            traction(k)%target_ids(target)) exit
                        slot = mod(slot,table_size)+1
                    end do
                    if (id_table(slot) <= 0) then
                        error = 'Traction face ID is missing or ambiguous'
                        return
                    end if
                    index = id_table(slot)
                    fkind = model%cell_types(index)
                    corners = 3
                    nface = 3
                    select case (fkind)
                    case (cell_triangle6)
                        nface = 6
                    case (cell_quadrilateral)
                        corners = 4
                        nface = 4
                    case (cell_quadrilateral8)
                        corners = 4
                        nface = 8
                    case (cell_triangle)
                    case default
                        error = 'Traction target must be a supported face'
                        return
                    end select
                    if (nface > corners .and. face_degree < 4) then
                        error = 'Quadratic faces need boundary degree 4 to 13'
                        return
                    end if
                    first = model%offsets(index)
                    face_nodes(:nface) = &
                        model%connectivity(first:first+nface-1)
                    call face_signature(face_nodes(:nface),corners,key, &
                        signature)
                    slot = face_slot(key)
                    if (counts(slot) /= 1 .or. &
                        any(edges(:,:,slot) /= signature)) then
                        error = 'Traction target must match an exterior face'
                        return
                    end if
                    if (owner(component,slot) /= 0) then
                        if (owner(component,slot) == k .and. &
                            owner_cell(component,slot) == index) cycle
                        error = 'Traction descriptions overlap on a face'
                        return
                    end if
                    owner(component,slot) = k
                    owner_cell(component,slot) = index
                    if (fkind /= current_kind) then
                        call create_element(fkind,face,error)
                        if (len(error) /= 0) return
                        call create_quadrature(fkind,face_degree,face_rule, &
                            error)
                        if (len(error) /= 0) return
                        if (allocated(face_shape)) &
                            deallocate(face_shape,face_grad)
                        allocate(face_shape(nface,size(face_rule%weights)), &
                            face_grad(nface,2,size(face_rule%weights)))
                        do p = 1, size(face_rule%weights)
                            call face%evaluate(face_rule%points(:,p),shape, &
                                error,ref_grad)
                            if (len(error) /= 0) return
                            face_shape(:,p) = shape
                            face_grad(:,:,p) = ref_grad
                        end do
                        current_kind = fkind
                    end if
                    if (allocated(local_rhs)) deallocate(local_rhs)
                    allocate(local_rhs(3*nface))
                    local_rhs = 0d0
                    do p = 1, size(face_rule%weights)
                        position = matmul(model%coordinates(:, &
                            face_nodes(:nface)),face_shape(:,p))
                        tangent = 0d0
                        do i = 2, nface
                            do j = 1, 2
                                tangent(:,j) = tangent(:,j) + &
                                    (model%coordinates(:,face_nodes(i))- &
                                    model%coordinates(:,face_nodes(1)))* &
                                    face_grad(i,j,p)
                            end do
                        end do
                        if (.not. all(ieee_is_finite(tangent))) then
                            error = 'Traction face tangents are not finite'
                            return
                        end if
                        scale = maxval(abs(tangent))
                        if (scale <= 0d0) then
                            error = 'Traction face is degenerate'
                            return
                        end if
                        tangent = tangent/scale
                        normal = [tangent(2,1)*tangent(3,2)- &
                            tangent(3,1)*tangent(2,2), &
                            tangent(3,1)*tangent(1,2)- &
                            tangent(1,1)*tangent(3,2), &
                            tangent(1,1)*tangent(2,2)- &
                            tangent(2,1)*tangent(1,2)]
                        weight = ((norm2(normal)*scale)*scale)* &
                            face_rule%weights(p)
                        if (.not. all(ieee_is_finite(position)) .or. &
                            .not. ieee_is_finite(weight) .or. &
                            weight <= 0d0) then
                            error = 'Traction face mapping is invalid'
                            return
                        end if
                        load = traction(k)%flux%evaluate(position,time)
                        if (.not. ieee_is_finite(load)) then
                            error = 'Traction value must be finite'
                            return
                        end if
                        do i = 1, nface
                            j = 3*i-3+component
                            local_rhs(j) = local_rhs(j)+ &
                                weight*face_shape(i,p)*load
                        end do
                    end do
                    if (.not. all(ieee_is_finite(local_rhs))) then
                        error = 'Traction contribution is not finite'
                        return
                    end if
                    call map%cell_dofs(index,dofs,error)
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
                error = 'Solid residual accumulation is not finite'
                return
            end if
            call move_alloc(assembled_rhs,rhs)
        else
            call assembler%finalize(matrix,rhs,error)
        end if
        if (len(error) == 0 .and. present(finite_state)) rhs = -rhs
    contains
! ------------------------------------------------------------------------------
        subroutine face_signature(face_nodes, corner_count, face_key, result)
            !! Canonicalize corners and edge midpoint relationships.
            integer, intent(in), dimension(:) :: face_nodes
                !! Face nodes in connectivity order.
            integer, intent(in) :: corner_count
                !! Number of face corner nodes.
            integer, intent(out) :: face_key(4)
                !! Sorted face corner indices.
            integer, intent(out) :: result(3,4)
                !! Endpoint and midpoint triples for the face.
            integer :: x, y, next, temp, swap(3)
            face_key = 0
            result = 0
            face_key(:corner_count) = face_nodes(:corner_count)
            do x = 1, corner_count
                next = mod(x,corner_count)+1
                result(1,x) = min(face_nodes(x),face_nodes(next))
                result(2,x) = max(face_nodes(x),face_nodes(next))
                if (size(face_nodes) == 2*corner_count) &
                    result(3,x) = face_nodes(corner_count+x)
            end do
            do x = 1, corner_count-1
                do y = x+1, corner_count
                    if (face_key(x) > face_key(y)) then
                        temp = face_key(x)
                        face_key(x) = face_key(y)
                        face_key(y) = temp
                    end if
                    if (result(1,x) > result(1,y) .or. &
                        (result(1,x) == result(1,y) .and. &
                        result(2,x) > result(2,y))) then
                        swap = result(:,x)
                        result(:,x) = result(:,y)
                        result(:,y) = swap
                    end if
                end do
            end do
        end subroutine
! ------------------------------------------------------------------------------
        integer function face_slot(face_key) result(result)
            !! Find the hash slot of a canonicalized solid face.
            integer, intent(in) :: face_key(4)
                !! Sorted corner indices.
            integer(int64) :: hash
            integer :: n
            hash = modulo(int(face_key(1),int64)*2147483647_int64+ &
                face_key(2),int(face_size,int64))
            do n = 3, 4
                hash = modulo(hash*2147483647_int64+face_key(n), &
                    int(face_size,int64))
            end do
            result = int(hash)+1
            do while (keys(1,result) /= 0)
                if (all(keys(:,result) == face_key)) exit
                result = mod(result,face_size)+1
            end do
        end function
    end subroutine
end module
