! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_beam
    !! Small-displacement, small-rotation spatial beam assembly.
    use iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix
    use fem_mesh, only : mesh, cell_line, cell_point
    use fem_assembly, only : nodal_dof_map, csr_assembler
    implicit none
    private
    public :: beam_section, beam_timoshenko, beam_euler_bernoulli
    public :: assemble_beam_3d, assemble_beam_mass_3d
    public :: beam_end_report
    public :: recover_beam_end_results

    integer, parameter :: beam_timoshenko = 1
        !! Shear-deformable Timoshenko beam.
    integer, parameter :: beam_euler_bernoulli = 2
        !! Shear-rigid Euler--Bernoulli beam.

    type :: beam_section
        !! Uncoupled isotropic section properties in local principal axes.
        real(real64) :: young = 0d0
            !! Positive Young's modulus.
        real(real64) :: shear = 0d0
            !! Positive shear modulus.
        real(real64) :: area = 0d0
            !! Positive cross-sectional area.
        real(real64) :: iy = 0d0
            !! Positive second moment about local y.
        real(real64) :: iz = 0d0
            !! Positive second moment about local z.
        real(real64) :: torsion_constant = 0d0
            !! Positive Saint-Venant torsion constant.
        real(real64) :: shear_area_y = 0d0
            !! Effective local-y shear area, required for Timoshenko beams.
        real(real64) :: shear_area_z = 0d0
            !! Effective local-z shear area, required for Timoshenko beams.
        real(real64) :: orientation(3) = 0d0
            !! Global reference vector whose transverse projection defines y.
        real(real64) :: expansion = 0d0
            !! Isotropic thermal expansion coefficient.
        real(real64) :: reference_temperature = 0d0
            !! Stress-free reference temperature.
    end type

    type :: beam_end_report
        !! Element-local section actions and kinematic strains at beam ends.
        real(real64), allocatable, dimension(:,:,:) :: actions
            !! [N, Vy, Vz, T, My, Mz] by end and mesh cell.
        real(real64), allocatable, dimension(:,:,:) :: strains
            !! [axial, shear-y, shear-z, twist, curvature-y, curvature-z].
        real(real64), allocatable, dimension(:,:,:) :: axes
            !! Global-to-local rotation, shape (3,3,number of cells).
        logical, allocatable, dimension(:) :: valid
            !! True for two-node beam cells; false for point cells.
    end type
contains
! ------------------------------------------------------------------------------
    subroutine assemble_beam_3d(model, sections, formulation, matrix, rhs, &
        error, thermal_resultants, temperature_nodes, temperature_gradients)
        !! Assemble straight two-node beam stiffness and thermal loads.
        type(mesh), intent(in) :: model
            !! Spatial mesh of two-node lines and optional point cells.
        type(beam_section), intent(in) :: sections(:)
            !! One uniform section or one section per mesh cell position.
        integer, intent(in) :: formulation
            !! beam_timoshenko or beam_euler_bernoulli.
        type(csr_matrix), intent(out) :: matrix
            !! Unconstrained stiffness matrix, empty on failure.
        real(real64), allocatable, intent(out) :: rhs(:)
            !! Thermal load vector, unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), optional, intent(in) :: thermal_resultants(:,:)
            !! Local [axial force, torque, y moment, z moment], constant
            !! per line: shape (4,1) or (4,number of mesh cells).
        real(real64), optional, intent(in) :: temperature_nodes(:)
            !! Nodal beam-axis temperatures.
        real(real64), optional, intent(in) :: temperature_gradients(:,:)
            !! Cartesian nodal temperature gradients, shape (3, node count).

        call assemble_beam_system(model,sections,formulation,matrix,rhs, &
            error,thermal_resultants,temperature_nodes=temperature_nodes, &
            temperature_gradients=temperature_gradients)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine recover_beam_end_results(model, sections, formulation, state, &
        report, error, thermal_resultants, temperature_nodes, &
        temperature_gradients)
        !! Recover element-local end actions and kinematic generalized strains.
        !! Actions are element-equivalent section actions, including thermal
        !! loads, and need not equal pointwise stresses for varying temperature.
        !! On failure report arrays are unallocated and error is nonempty.
        type(mesh), intent(in) :: model
            !! Spatial mesh of two-node beams and optional point cells.
        type(beam_section), intent(in), dimension(:) :: sections
            !! One section or one per mesh cell.
        integer, intent(in) :: formulation
            !! beam_timoshenko or beam_euler_bernoulli.
        real(real64), intent(in), dimension(:) :: state
            !! Six interleaved translations and rotations per mesh node.
        type(beam_end_report), intent(out) :: report
            !! Local end quantities and axes in mesh cell order.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), optional, intent(in), dimension(:,:) :: thermal_resultants
            !! Local thermal section resultants, uniform or per cell.
        real(real64), optional, intent(in), dimension(:) :: temperature_nodes
            !! Nodal beam-axis temperatures.
        real(real64), optional, intent(in), dimension(:,:) :: &
            temperature_gradients
            !! Cartesian nodal temperature gradients.
        type(csr_matrix) :: matrix
        real(real64), allocatable, dimension(:) :: rhs

        call assemble_beam_system( &
            model, &
            sections, &
            formulation, &
            matrix, &
            rhs, &
            error, &
            thermal_resultants=thermal_resultants, &
            temperature_nodes=temperature_nodes, &
            temperature_gradients=temperature_gradients, &
            state=state, &
            recovery=report &
        )
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assemble_beam_mass_3d(model, sections, formulation, density, &
        matrix, error)
        !! Assemble reference translational and rotary consistent beam mass.
        type(mesh), intent(in) :: model
            !! Spatial mesh of two-node lines and optional point cells.
        type(beam_section), intent(in) :: sections(:)
            !! One uniform section or one section per mesh cell position.
        integer, intent(in) :: formulation
            !! beam_timoshenko or beam_euler_bernoulli.
        real(real64), intent(in) :: density(:)
            !! Positive mass density per volume, uniform or per mesh cell.
        type(csr_matrix), intent(out) :: matrix
            !! Unconstrained consistent mass matrix, empty on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), allocatable :: unused(:)

        call assemble_beam_system(model,sections,formulation,matrix,unused, &
            error,density=density)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assemble_beam_system(model, sections, formulation, matrix, rhs, &
        error, thermal_resultants, density, temperature_nodes, &
        temperature_gradients, state, recovery)
        !! Assemble stiffness or consistent mass through common beam geometry.
        type(mesh), intent(in) :: model
            !! Spatial mesh of two-node lines and optional point cells.
        type(beam_section), intent(in) :: sections(:)
            !! One uniform section or one section per mesh cell position.
        integer, intent(in) :: formulation
            !! beam_timoshenko or beam_euler_bernoulli.
        type(csr_matrix), intent(out) :: matrix
            !! Unconstrained assembled matrix, empty on failure.
        real(real64), allocatable, intent(out) :: rhs(:)
            !! Thermal or zero load vector, unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), optional, intent(in) :: thermal_resultants(:,:)
            !! Constant local thermal resultants, uniform or per cell.
        real(real64), optional, intent(in) :: density(:)
            !! If present, assemble mass using this uniform or per-cell density.
        real(real64), optional, intent(in) :: temperature_nodes(:)
            !! Nodal beam-axis temperatures.
        real(real64), optional, intent(in) :: temperature_gradients(:,:)
            !! Cartesian nodal temperature gradients.
        real(real64), optional, intent(in), dimension(:) :: state
            !! Full beam state for end-result recovery.
        type(beam_end_report), optional, intent(out) :: recovery
            !! Element-local end quantities, unallocated on failure.
        type(nodal_dof_map) :: map
        type(csr_assembler) :: assembler
        integer, allocatable :: dofs(:)
        logical, allocatable :: used(:)
        real(real64) :: rotation(3,3), transform(12,12), stiffness(12,12)
        real(real64) :: global_matrix(12,12), local_rhs(12), global_rhs(12)
        real(real64) :: direction(3), transverse(3), length, magnitude
        real(real64) :: ea, gj, eiy, eiz, factor_y, factor_z, thermal(4)
        real(real64) :: local_state(12), end_forces(12)
        integer :: i, cell, section_index, thermal_index, ncell, first, nodes(2)
        integer :: nbeam, stat, density_index
        character(512) :: message
        type(beam_end_report) :: recovered

        error = ''
        call model%validate(error)
        if (len(error) /= 0) return
        ncell = size(model%cell_ids)
        if (present(state) .neqv. present(recovery)) then
            error = 'Beam recovery requires both state and report'
            return
        end if
        if (present(state)) then
            if (size(model%node_ids) > huge(ncell)/6) then
                error = 'Beam mesh exceeds displacement capacity'
                return
            end if
            if (size(state) /= 6*size(model%node_ids) .or. &
                .not. all(ieee_is_finite(state))) then
                error = 'Beam state must contain six finite DOFs per node'
                return
            end if
            allocate(recovered%actions(6,2,ncell), &
                recovered%strains(6,2,ncell), recovered%axes(3,3,ncell), &
                recovered%valid(ncell))
            recovered%actions = 0d0
            recovered%strains = 0d0
            recovered%axes = 0d0
            recovered%valid = .false.
        end if
        if (size(sections) /= 1 .and. size(sections) /= ncell) then
            error = 'Beam sections must contain one entry or one per mesh cell'
            return
        end if
        if (formulation /= beam_timoshenko .and. &
            formulation /= beam_euler_bernoulli) then
            error = 'Unknown beam formulation'
            return
        end if
        if (.not. all(ieee_is_finite(model%coordinates))) then
            error = 'Beam coordinates must be finite'
            return
        end if
        if (present(thermal_resultants)) then
            if (size(thermal_resultants,1) /= 4 .or. &
                (size(thermal_resultants,2) /= 1 .and. &
                size(thermal_resultants,2) /= ncell)) then
                error = 'Beam thermal resultants must have shape (4,1) or (4,ncell)'
                return
            end if
            if (present(density)) then
                if (size(density) /= 1 .and. size(density) /= ncell) then
                    error = 'Beam density must contain one entry or one per mesh cell'
                    return
                end if
            end if
        end if
        if (present(temperature_nodes)) then
            if (present(thermal_resultants)) then
                error = 'Specify beam temperatures or thermal resultants, not both'
                return
            end if
            if (size(temperature_nodes) /= size(model%node_ids)) then
                error = 'Beam nodal temperature dimensions differ'
                return
            end if
            if (.not. all(ieee_is_finite(temperature_nodes))) then
                error = 'Beam nodal temperatures must be finite'
                return
            end if
        end if
        if (present(temperature_gradients)) then
            if (.not. present(temperature_nodes)) then
                error = 'Beam temperature gradients require nodal temperatures'
                return
            end if
            if (size(temperature_gradients,1) /= 3 .or. &
                size(temperature_gradients,2) /= size(model%node_ids)) then
                error = 'Beam temperature gradients must have shape (3, node count)'
                return
            end if
            if (.not. all(ieee_is_finite(temperature_gradients))) then
                error = 'Beam temperature gradients must be finite'
                return
            end if
        end if
        allocate(used(size(model%node_ids)),stat=stat,errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate beam node workspace: '//trim(message)
            return
        end if
        used = .false.
        nbeam = 0
        do cell = 1, ncell
            select case (model%cell_types(cell))
            case (cell_line)
                nbeam = nbeam+1
                first = model%offsets(cell)
                used(model%connectivity(first:first+1)) = .true.
            case (cell_point)
                cycle
            case default
                error = 'Beam meshes support only two-node lines and points'
                return
            end select
        end do
        if (nbeam == 0 .or. .not. all(used)) then
            error = 'Every beam node must belong to a two-node beam'
            return
        end if
        call map%initialize(model,6,error)
        if (len(error) /= 0) return
        call assembler%initialize(map%size(),error)
        if (len(error) /= 0) return
        do cell = 1, ncell
            if (model%cell_types(cell) /= cell_line) cycle
            section_index = 1
            if (size(sections) /= 1) section_index = cell
            associate(section => sections(section_index))
                call validate_section(section,formulation,error)
                if (len(error) /= 0) return
                first = model%offsets(cell)
                nodes = model%connectivity(first:first+1)
                direction = model%coordinates(:,nodes(2))- &
                    model%coordinates(:,nodes(1))
                length = norm2(direction)
                if (.not. ieee_is_finite(length) .or. length <= tiny(1d0)) then
                    error = 'Beam length must be finite and positive'
                    return
                end if
                rotation(1,:) = direction/length
                magnitude = norm2(section%orientation)
                if (.not. ieee_is_finite(magnitude) .or. &
                    magnitude <= tiny(1d0)) then
                    error = 'Beam orientation vector must be finite and nonzero'
                    return
                end if
                transverse = section%orientation/magnitude
                transverse = transverse- &
                    dot_product(transverse,rotation(1,:))*rotation(1,:)
                magnitude = norm2(transverse)
                if (.not. ieee_is_finite(magnitude) .or. &
                    magnitude <= 128d0*epsilon(1d0)) then
                    error = 'Beam orientation vector is parallel to its axis'
                    return
                end if
                rotation(2,:) = transverse/magnitude
                rotation(3,:) = cross_product(rotation(1,:),rotation(2,:))
                ea = section%young*section%area
                gj = section%shear*section%torsion_constant
                eiy = section%young*section%iy
                eiz = section%young*section%iz
                factor_y = 1d0
                factor_z = 1d0
                if (formulation == beam_timoshenko) then
                    factor_y = 1d0/(1d0+ &
                        12d0*(eiz/length)/length/ &
                        (section%shear*section%shear_area_y))
                    factor_z = 1d0/(1d0+ &
                        12d0*(eiy/length)/length/ &
                        (section%shear*section%shear_area_z))
                end if
                if (.not. all(ieee_is_finite([ea,gj,eiy,eiz, &
                    factor_y,factor_z])) .or. &
                    min(ea,gj,eiy,eiz,factor_y,factor_z) <= 0d0) then
                    error = 'Beam stiffness is not representable'
                    return
                end if
                stiffness = 0d0
                call add_axial(stiffness,1,7,ea/length)
                call add_axial(stiffness,4,10,gj/length)
                call add_bending(stiffness,[2,6,8,12],eiz,length, &
                    factor_y,1d0)
                call add_bending(stiffness,[3,5,9,11],eiy,length, &
                    factor_z,-1d0)
                if (present(density)) then
                    density_index = 1
                    if (size(density) /= 1) density_index = cell
                    if (.not. ieee_is_finite(density(density_index)) .or. &
                        density(density_index) <= 0d0) then
                        error = 'Beam density must be finite and positive'
                        return
                    end if
                    call element_mass(section,length,factor_y,factor_z, &
                        density(density_index),stiffness,error)
                    if (len(error) /= 0) return
                end if
                thermal = 0d0
                if (present(thermal_resultants)) then
                    thermal_index = 1
                    if (size(thermal_resultants,2) /= 1) thermal_index = cell
                    thermal = thermal_resultants(:,thermal_index)
                    if (.not. all(ieee_is_finite(thermal))) then
                        error = 'Beam thermal resultants must be finite'
                        return
                    end if
                end if
                local_rhs = 0d0
                local_rhs([1,4,5,6]) = -thermal
                local_rhs([7,10,11,12]) = thermal
                if (present(temperature_nodes)) then
                    if (.not. all(ieee_is_finite([section%expansion, &
                        section%reference_temperature]))) then
                        error = 'Beam thermal material properties must be finite'
                        return
                    end if
                    if (present(temperature_gradients)) then
                        call beam_temperature_load(section,length,factor_y,factor_z, &
                            rotation,temperature_nodes(nodes), &
                            temperature_gradients(:,nodes),local_rhs)
                    else
                        call beam_temperature_load(section,length,factor_y,factor_z, &
                            rotation,temperature_nodes(nodes), &
                            spread([0d0,0d0,0d0],2,2),local_rhs)
                    end if
                end if
                transform = 0d0
                do i = 0, 3
                    transform(3*i+1:3*i+3,3*i+1:3*i+3) = rotation
                end do
                global_matrix = matmul(transpose(transform), &
                    matmul(stiffness,transform))
                global_rhs = matmul(transpose(transform),local_rhs)
                if (.not. all(ieee_is_finite(global_matrix)) .or. &
                    .not. all(ieee_is_finite(global_rhs))) then
                    error = 'Beam element contributions are not finite'
                    return
                end if
                call map%cell_dofs(cell,dofs,error)
                if (len(error) /= 0) return
                if (present(state)) then
                    local_state = matmul(transform,state(dofs))
                    end_forces = matmul(stiffness,local_state)-local_rhs
                    recovered%actions(:,1,cell) = -end_forces(:6)
                    recovered%actions(:,2,cell) = end_forces(7:12)
                    recovered%axes(:,:,cell) = rotation
                    call beam_end_strains( &
                        local_state, &
                        length, &
                        factor_y, &
                        factor_z, &
                        recovered%strains(:,:,cell) &
                    )
                    if (.not. all(ieee_is_finite( &
                        recovered%actions(:,:,cell))) .or. &
                        .not. all(ieee_is_finite( &
                        recovered%strains(:,:,cell)))) then
                        error = 'Beam recovered end data is not finite'
                        return
                    end if
                    recovered%valid(cell) = .true.
                end if
                call assembler%add(dofs,error,global_matrix,global_rhs)
                if (len(error) /= 0) return
            end associate
        end do
        call assembler%finalize(matrix,rhs,error)
        if (len(error) /= 0) return
        if (present(recovery)) recovery = recovered
    end subroutine
! ------------------------------------------------------------------------------
    subroutine beam_end_strains(state, length, factor_y, factor_z, strains)
        !! Evaluate the beam interpolation's kinematic strains at its ends.
        real(real64), intent(in) :: state(12)
            !! Element DOFs in local order.
        real(real64), intent(in) :: length
            !! Positive beam length.
        real(real64), intent(in) :: factor_y
            !! Local-y Timoshenko interpolation factor.
        real(real64), intent(in) :: factor_z
            !! Local-z Timoshenko interpolation factor.
        real(real64), intent(out) :: strains(6,2)
            !! Axial, shear, twist, and curvature at both ends.
        real(real64) :: q, y(4), z(4), derivative(4), angular(4), drot(4)
        integer :: i

        y = state([2,6,8,12])
        z = state([3,5,9,11])*[1d0,-1d0,1d0,-1d0]
        do i = 1, 2
            q = real(i-1,real64)
            strains(1,i) = (state(7)-state(1))/length
            strains(4,i) = (state(10)-state(4))/length
            call bending_derivatives(q,length,factor_y,derivative,angular,drot)
            strains(2,i) = dot_product(derivative-angular,y)
            strains(6,i) = dot_product(drot,y)
            call bending_derivatives(q,length,factor_z,derivative,angular,drot)
            strains(3,i) = dot_product(derivative-angular,z)
            strains(5,i) = -dot_product(drot,z)
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine bending_derivatives(q, length, factor, derivative, angular, &
        angular_derivative)
        !! Evaluate displacement slope and rotation and its spatial derivative.
        real(real64), intent(in) :: q
            !! Normalized axial coordinate.
        real(real64), intent(in) :: length
            !! Positive beam length.
        real(real64), intent(in) :: factor
            !! Bending interpolation factor.
        real(real64), intent(out) :: derivative(4)
            !! Derivative of displacement interpolation with respect to x.
        real(real64), intent(out) :: angular(4)
            !! Rotation interpolation.
        real(real64), intent(out) :: angular_derivative(4)
            !! Derivative of rotation interpolation with respect to x.
        real(real64) :: shape(4), linear

        linear = 1d0-factor
        call bending_shapes(q,length,factor,shape,angular)
        derivative(1) = (-6d0*factor*q*(1d0-q)-linear)/length
        derivative(3) = -derivative(1)
        derivative(2) = factor*(1d0-4d0*q+3d0*q*q) + &
            linear*(1d0-2d0*q)/2d0
        derivative(4) = factor*(-2d0*q+3d0*q*q) - &
            linear*(1d0-2d0*q)/2d0
        angular_derivative(1) = 6d0*factor*(2d0*q-1d0)/(length*length)
        angular_derivative(3) = -angular_derivative(1)
        angular_derivative(2) = &
            (factor*(-4d0+6d0*q)-linear)/length
        angular_derivative(4) = &
            (factor*(-2d0+6d0*q)+linear)/length
    end subroutine
! ------------------------------------------------------------------------------
    subroutine beam_temperature_load(section, length, factor_y, factor_z, &
        rotation, temperature, gradient, load)
        !! Integrate thermal axial and bending strains along a straight beam.
        type(beam_section), intent(in) :: section
            !! Section and thermal material properties.
        real(real64), intent(in) :: length
            !! Beam length.
        real(real64), intent(in) :: factor_y
            !! Timoshenko factor for local-y displacement.
        real(real64), intent(in) :: factor_z
            !! Timoshenko factor for local-z displacement.
        real(real64), intent(in) :: rotation(3,3)
            !! Global-to-local rotation.
        real(real64), intent(in) :: temperature(2)
            !! Beam-axis nodal temperatures.
        real(real64), intent(in) :: gradient(3,2)
            !! Cartesian nodal temperature gradients.
        real(real64), intent(out) :: load(12)
            !! Local equivalent nodal forces and moments.
        real(real64) :: points(2), n(2), local_gradient(3), axial, my, mz, q
        real(real64) :: curvature(4)
        integer :: i

        points = [0.5d0-0.5d0/sqrt(3d0),0.5d0+0.5d0/sqrt(3d0)]
        load = 0d0
        do i = 1, 2
            q = points(i)
            n = [1d0-q,q]
            local_gradient = matmul(rotation,matmul(gradient,n))
            axial = section%young*section%area*section%expansion* &
                (dot_product(n,temperature)-section%reference_temperature)
            my = section%young*section%iy*section%expansion*local_gradient(3)
            mz = -section%young*section%iz*section%expansion*local_gradient(2)
            load([1,7]) = load([1,7])+0.5d0*axial*[-1d0,1d0]
            curvature = [6d0*factor_y*(2d0*q-1d0)/length, &
                factor_y*(-4d0+6d0*q)-(1d0-factor_y), &
                -6d0*factor_y*(2d0*q-1d0)/length, &
                factor_y*(-2d0+6d0*q)+(1d0-factor_y)]
            load([2,6,8,12]) = load([2,6,8,12])+0.5d0*mz*curvature
            curvature = [6d0*factor_z*(2d0*q-1d0)/length, &
                factor_z*(-4d0+6d0*q)-(1d0-factor_z), &
                -6d0*factor_z*(2d0*q-1d0)/length, &
                factor_z*(-2d0+6d0*q)+(1d0-factor_z)]
            load([3,5,9,11]) = load([3,5,9,11])+ &
                0.5d0*my*curvature*[-1d0,1d0,-1d0,1d0]
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine element_mass(section, length, factor_y, factor_z, density, &
        mass, error)
        !! Integrate translational and rotary kinetic energy over a straight beam.
        type(beam_section), intent(in) :: section
            !! Section geometry and material properties.
        real(real64), intent(in) :: length
            !! Positive beam length.
        real(real64), intent(in) :: factor_y
            !! Timoshenko interpolation factor for local-y displacement.
        real(real64), intent(in) :: factor_z
            !! Timoshenko interpolation factor for local-z displacement.
        real(real64), intent(in) :: density
            !! Positive mass density per reference volume.
        real(real64), intent(out) :: mass(12,12)
            !! Local consistent mass matrix.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), parameter :: points(4) = [ &
            0.0694318442029737124d0, 0.330009478207571868d0, &
            0.669990521792428132d0, 0.930568155797026288d0]
        real(real64), parameter :: weights(4) = [ &
            0.173927422568726929d0, 0.326072577431273071d0, &
            0.326072577431273071d0, 0.173927422568726929d0]
        real(real64) :: trans(3,12), angular(3,12), shape(4), rot(4)
        real(real64) :: linear(2), weight, mass_per_length, inertia(3)
        integer :: q

        error = ''
        mass = 0d0
        mass_per_length = density*section%area
        inertia = density*[section%iy+section%iz,section%iy,section%iz]
        if (.not. ieee_is_finite(mass_per_length) .or. &
            .not. all(ieee_is_finite(inertia)) .or. &
            mass_per_length <= 0d0 .or. any(inertia <= 0d0)) then
            error = 'Beam mass properties are not representable'
            return
        end if
        do q = 1, 4
            trans = 0d0
            angular = 0d0
            linear = [1d0-points(q),points(q)]
            trans(1,[1,7]) = linear
            angular(1,[4,10]) = linear
            call bending_shapes(points(q),length,factor_y,shape,rot)
            trans(2,[2,6,8,12]) = shape
            angular(3,[2,6,8,12]) = rot
            call bending_shapes(points(q),length,factor_z,shape,rot)
            trans(3,[3,5,9,11]) = shape*[1d0,-1d0,1d0,-1d0]
            angular(2,[3,5,9,11]) = rot*[-1d0,1d0,-1d0,1d0]
            weight = weights(q)*length
            mass = mass + weight*(mass_per_length* &
                matmul(transpose(trans),trans) + &
                matmul(transpose(angular),spread(inertia,2,12)*angular))
        end do
        if (.not. all(ieee_is_finite(mass))) &
            error = 'Beam mass matrix is not finite'
    end subroutine
! ------------------------------------------------------------------------------
    subroutine bending_shapes(x, length, factor, shape, rotation)
        !! Evaluate exact static beam displacement and rotation interpolation.
        real(real64), intent(in) :: x
            !! Normalized axial coordinate between zero and one.
        real(real64), intent(in) :: length
            !! Positive beam length.
        real(real64), intent(in) :: factor
            !! Shear interpolation factor, one for Euler--Bernoulli.
        real(real64), intent(out) :: shape(4)
            !! Transverse displacement interpolation.
        real(real64), intent(out) :: rotation(4)
            !! Cross-section rotation interpolation.
        real(real64) :: linear, h

        linear = 1d0-factor
        h = x*x*(3d0-2d0*x)
        shape(1) = factor*(1d0-h)+linear*(1d0-x)
        shape(3) = factor*h+linear*x
        shape(2) = length*(factor*x*(1d0-x)**2 + &
            linear*x*(1d0-x)/2d0)
        shape(4) = length*(-factor*x*x*(1d0-x) - &
            linear*x*(1d0-x)/2d0)
        rotation(1) = factor*6d0*x*(x-1d0)/length
        rotation(3) = -rotation(1)
        rotation(2) = factor*(1d0-4d0*x+3d0*x*x)+linear*(1d0-x)
        rotation(4) = factor*(-2d0*x+3d0*x*x)+linear*x
    end subroutine
! ------------------------------------------------------------------------------
    subroutine validate_section(section, formulation, error)
        !! Check positive finite section properties.
        type(beam_section), intent(in) :: section
            !! Section to validate.
        integer, intent(in) :: formulation
            !! Requested beam theory.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64) :: values(6)

        error = ''
        values = [section%young,section%shear,section%area, &
            section%iy,section%iz,section%torsion_constant]
        if (.not. all(ieee_is_finite(values)) .or. any(values <= 0d0) .or. &
            .not. all(ieee_is_finite(section%orientation))) then
            error = 'Beam section properties must be finite and positive'
            return
        end if
        if (formulation == beam_timoshenko) then
            if (.not. all(ieee_is_finite([section%shear_area_y, &
                section%shear_area_z])) .or. &
                min(section%shear_area_y,section%shear_area_z) <= 0d0) &
                error = 'Timoshenko beam effective shear areas must be positive'
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine add_axial(stiffness, first, second, coefficient)
        !! Add a two-node extension or torsion contribution.
        real(real64), intent(inout) :: stiffness(12,12)
            !! Local beam stiffness matrix.
        integer, intent(in) :: first
            !! First local DOF.
        integer, intent(in) :: second
            !! Second local DOF.
        real(real64), intent(in) :: coefficient
            !! Positive stiffness per unit length.

        stiffness(first,first) = coefficient
        stiffness(second,second) = coefficient
        stiffness(first,second) = -coefficient
        stiffness(second,first) = -coefficient
    end subroutine
! ------------------------------------------------------------------------------
    subroutine add_bending(stiffness, indices, rigidity, length, factor, sign)
        !! Add the exact static prismatic beam bending stiffness.
        real(real64), intent(inout) :: stiffness(12,12)
            !! Local beam stiffness matrix.
        integer, intent(in) :: indices(4)
            !! Transverse and rotational DOFs at each endpoint.
        real(real64), intent(in) :: rigidity
            !! E times second moment about the bending axis.
        real(real64), intent(in) :: length
            !! Positive beam length.
        real(real64), intent(in) :: factor
            !! 1/(1+12*EI/(G*As*L**2)); one for Euler--Bernoulli.
        real(real64), intent(in) :: sign
            !! Sign relating section rotation to transverse slope.
        real(real64) :: a, b, c, d, block(4,4)

        a = 12d0*((rigidity/length)/length)/length*factor
        b = sign*6d0*(rigidity/length)/length*factor
        c = (rigidity/length)*(1d0+3d0*factor)
        d = (rigidity/length)*(-1d0+3d0*factor)
        block = reshape([a,b,-a,b, b,c,-b,d, &
            -a,-b,a,-b, b,d,-b,c],[4,4])
        stiffness(indices,indices) = block
    end subroutine
! ------------------------------------------------------------------------------
    function cross_product(a, b) result(c)
        !! Return the three-dimensional vector cross product.
        real(real64), intent(in) :: a(3)
            !! First vector.
        real(real64), intent(in) :: b(3)
            !! Second vector.
        real(real64) :: c(3)
            !! Cross product a cross b.

        c = [a(2)*b(3)-a(3)*b(2),a(3)*b(1)-a(1)*b(3), &
            a(1)*b(2)-a(2)*b(1)]
    end function
end module
