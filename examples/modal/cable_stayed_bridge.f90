! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program cable_stayed_bridge
    !! Find the low-frequency modes of an idealized two-tower bridge.
    !! X runs along the bridge, Y across the deck, and Z points upward.
    !! All structural inputs are in metres, kilograms, seconds and pascals.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use fem_kernel, only : mesh, cell_line, cell_quadrilateral8, &
        constraint_manager, modal_options, modal_info, nodal_vector_field, &
        cell_field, vtu_scalar_metadata, vtu_writer, write_pvd_collection
    use fem_physics, only : beam_section, beam_timoshenko
    use fem_application, only : beam_shell_model, beam_shell_dof_map, &
        initialize_beam_shell_dof_map, solve_beam_shell_modes
    implicit none

    ! A 144 m main span and two 72 m side spans. Each tower has two legs
    ! below and above the 18 m wide deck, with seven stays per fan.
    integer, parameter :: nx = 96, ny = 6, cross_spacing = 4
    integer, parameter :: lower = 15, upper = 24, nstay = 7
    integer, parameter :: towers(2) = [nx/4,3*nx/4], mode_count = 10
    real(real64), parameter :: half_length = 144d0, half_width = 9d0
    real(real64), parameter :: tower_step = 2d0, pi = acos(-1d0)
    real(real64), parameter :: steel_e = 200d9, steel_g = steel_e/2.6d0

    ! Part labels are exported as cell data so the deck, framing and stays
    ! can be selected independently in ParaView.
    integer, parameter :: deck_part = 1, girder_part = 2, cross_part = 3
    integer, parameter :: tower_part = 4, stay_part = 5
    type(beam_shell_model) :: problem
    type(beam_shell_dof_map) :: dof_map
    type(constraint_manager) :: supports
    type(modal_options) :: options
    type(modal_info) :: info
    integer, allocatable :: beam_parts(:), fixed_dofs(:)
    real(real64), allocatable :: eigenvalues(:), modes(:,:)
    character(1024) :: output_path
    character(:), allocatable :: error
    integer :: status, separator, path_end

    output_path = 'cable_stayed_bridge.pvd'
    if (command_argument_count() > 1) &
        error stop 'Usage: cable_stayed_bridge [output.pvd]'
    if (command_argument_count() == 1) then
        call get_command_argument(1,output_path,status=status)
        if (status /= 0 .or. len_trim(output_path) == 0) &
            error stop 'Invalid bridge output path'
    end if
    ! Keep each snapshot beside the collection, even when the caller
    ! supplies a directory. Accept both slash styles on Windows.
    path_end = len_trim(output_path)
    separator = scan(output_path(:path_end),'/'//achar(92),back=.true.)
    if (path_end-separator <= len('.pvd')) &
        error stop 'Expected a collection filename ending in .pvd'
    if (output_path(path_end-3:path_end) /= '.pvd') &
        error stop 'Expected a collection filename ending in .pvd'

    ! Mesh the shell first. The beam mesh reuses its IDs and coordinates
    ! at every connection to the deck, then adds tower-only nodes.
    call build_deck(problem%shell_mesh)
    call build_framing(problem%shell_mesh,problem%beam_mesh,beam_parts)
    call assign_sections(beam_parts,problem%beam_sections)
    problem%beam_formulation = beam_timoshenko
    problem%beam_density = [7850d0]
    allocate(problem%shell_materials(1))
    problem%shell_materials(1)%young = 32d9
    problem%shell_materials(1)%poisson = 0.20d0
    problem%shell_density = [2500d0]
    problem%shell_thickness = [0.30d0]
    problem%shell_directors = spread([0d0,0d0,1d0],2, &
        size(problem%shell_mesh%node_ids))

    ! The map merges nodes with identical external IDs. At these joints
    ! beams and shells share three translations and three rotations.
    call initialize_beam_shell_dof_map(problem,dof_map,error)
    call check(error)
    call build_supports(dof_map,supports,fixed_dofs)
    write(*,'(a,i0,a,i0,a,i0,a)') 'Bridge mesh: ', size(dof_map%node_ids), &
        ' nodes, ', size(beam_parts), ' beams, ', nx*ny, ' Q8 shells'
    write(*,'(a,i0)') 'Free equations: ',supports%free_size()

    ! Solve K*phi = lambda*M*phi with consistent element mass matrices.
    ! A negative shift targets the lowest modes and adds a positive mass
    ! contribution to the stiffness. For the fine mesh, factor that
    ! shifted matrix once with a sparse direct solver and reuse it during
    ! Lanczos.
    ! The workflow expands mass-normalized modes back to every node.
    options%count = mode_count
    options%shift = -1d0
    options%use_sparse_direct = .true.
    call solve_beam_shell_modes(problem,dof_map,supports,options, &
        eigenvalues,modes,info,error)
    call check(error)
    if (.not. all(ieee_is_finite(eigenvalues)) .or. &
        any(eigenvalues <= 0d0) .or. .not. all(ieee_is_finite(modes))) &
        error stop 'Expected finite, positive bridge modes'
    if (maxval(abs(modes(fixed_dofs,:))) > 1d-12) &
        error stop 'Bridge modes violate prescribed supports'
    call write_modes(trim(output_path),separator,problem,dof_map, &
        beam_parts,eigenvalues,modes)
contains
! ------------------------------------------------------------------------------
    pure integer function deck_node(ix, iy) result(node)
        !! Convert half-panel grid indices to a compact Q8 node index.
        integer, intent(in) :: ix
            !! Longitudinal half-panel coordinate (0 through 2*nx).
        integer, intent(in) :: iy
            !! Transverse half-panel coordinate (0 through 2*ny).

        ! Even X rows contain every Y node; odd X rows omit the unused
        ! panel centers (odd Y), leaving only midsides on those rows.
        node = (ix/2)*(3*ny+2)
        if (mod(ix,2) == 0) then
            node = node+iy+1
        else
            node = node+(2*ny+1)+iy/2+1
        end if
    end function
! ------------------------------------------------------------------------------
    subroutine build_deck(deck)
        !! Create the structured, upward-facing Q8 deck midsurface.
        type(mesh), intent(out) :: deck
            !! Deck mesh with compact node numbering and global IDs.
        integer :: i, j, x, y, node, panel, n

        n = deck_node(2*nx,2*ny)
        allocate(deck%coordinates(3,n),deck%connectivity(8*nx*ny))
        deck%node_ids = [(int(i,int64),i=1,n)]
        do i = 0, 2*nx
            do j = 0, 2*ny, 1+mod(i,2)
                node = deck_node(i,j)
                deck%coordinates(:,node) = [ &
                    half_length*(real(i,real64)/nx-1d0), &
                    half_width*(real(j,real64)/ny-1d0), 0d0]
            end do
        end do
        deck%cell_ids = [(int(i,int64),i=1,nx*ny)]
        allocate(deck%cell_types(nx*ny),source=cell_quadrilateral8)
        ! Connectivity lists the four corners counterclockwise, then the
        ! four edge midpoints in the same order. Offsets are one-based.
        deck%offsets = [(1+8*i,i=0,nx*ny)]
        do i = 0, nx-1
            do j = 0, ny-1
                x = 2*i
                y = 2*j
                panel = i*ny+j+1
                deck%connectivity(deck%offsets(panel):deck%offsets(panel+1)-1) &
                    = [deck_node(x,y), deck_node(x+2,y), &
                    deck_node(x+2,y+2), deck_node(x,y+2), &
                    deck_node(x+1,y), deck_node(x+2,y+1), &
                    deck_node(x+1,y+2), deck_node(x,y+1)]
            end do
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine build_framing(deck, framing, parts)
        !! Connect girders, cross-members, tower legs and stays.
        type(mesh), intent(in) :: deck
            !! Shell mesh defining attachment IDs and coordinates.
        type(mesh), intent(out) :: framing
            !! Two-node line mesh, with beam-local connectivity.
        integer, allocatable, intent(out) :: parts(:)
            !! Component ID for each beam cell.
        integer, parameter :: nt = size(towers), n_cross = nx/cross_spacing+1
        integer, parameter :: n_deck = 2*(2*nx+1)+n_cross*(2*ny-1)
        integer, parameter :: n_nodes = n_deck+2*nt*(lower+upper)
        integer, parameter :: n_cells = 4*nx+2*ny*n_cross+ &
            nt*(2*(lower+upper)+2+4*nstay)
        integer :: i, j, side, t, level, direction, x, y, anchor, node
        integer :: n, member, from, to
        integer :: legs(-lower:upper,2), shell_to_beam(size(deck%node_ids))

        allocate(framing%node_ids(n_nodes),framing%coordinates(3,n_nodes), &
            framing%connectivity(2*n_cells),parts(n_cells))
        framing%cell_ids = [(int(size(deck%cell_ids)+i,int64),i=1,n_cells)]
        allocate(framing%cell_types(n_cells),source=cell_line)
        framing%offsets = [(1+2*i,i=0,n_cells)]

        ! Use shell nodes along both long edges and at transverse beam
        ! stations. Matching the shell midsides keeps those joints coupled.
        n = 0
        do i = 0, 2*nx
            do j = 0, 2*ny
                if (j /= 0 .and. j /= 2*ny .and. &
                    mod(i,2*cross_spacing) /= 0) cycle
                node = deck_node(i,j)
                n = n+1
                shell_to_beam(node) = n
                framing%node_ids(n) = deck%node_ids(node)
                framing%coordinates(:,n) = deck%coordinates(:,node)
            end do
        end do
        member = 0
        do side = 1, 2
            y = (side-1)*2*ny
            do i = 0, 2*nx-1
                from = shell_to_beam(deck_node(i,y))
                to = shell_to_beam(deck_node(i+1,y))
                call add_member(framing,parts,member,from,to,girder_part)
            end do
        end do
        do i = 0, 2*nx, 2*cross_spacing
            do j = 0, 2*ny-1
                from = shell_to_beam(deck_node(i,j))
                to = shell_to_beam(deck_node(i,j+1))
                call add_member(framing,parts,member,from,to,cross_part)
            end do
        end do

        ! The deck crossing at each leg is a shared node, not an overlapping
        ! but disconnected one. Tower legs run from Z = -30 m to +48 m.
        do t = 1, nt
            x = 2*towers(t)
            do side = 1, 2
                y = (side-1)*2*ny
                node = deck_node(x,y)
                legs(0,side) = shell_to_beam(node)
                do level = -lower, upper
                    if (level == 0) cycle
                    n = n+1
                    legs(level,side) = n
                    framing%node_ids(n) = int(size(deck%node_ids)+n,int64)
                    framing%coordinates(:,n) = deck%coordinates(:,node)
                    framing%coordinates(3,n) = tower_step*level
                end do
                do level = -lower, upper-1
                    call add_member(framing,parts,member, &
                        legs(level,side),legs(level+1,side),tower_part)
                end do

                ! Higher stays reach farther along the deck. Use one
                ! straight beam per stay: no intermediate, unstressed
                ! cable nodes that could introduce local whipping modes.
                do j = 1, nstay
                    level = 10+2*j
                    do direction = -1, 1, 2
                        anchor = x+2*direction*(1+3*j)
                        to = shell_to_beam(deck_node(anchor,y))
                        call add_member(framing,parts,member, &
                            legs(level,side),to,stay_part)
                    end do
                end do
            end do
            ! Two transverse tower ties make a portal, in addition to
            ! the deck cross-member that passes through both legs.
            call add_member(framing,parts,member, &
                legs(-6,1),legs(-6,2),cross_part)
            call add_member(framing,parts,member, &
                legs(upper,1),legs(upper,2),cross_part)
        end do
        if (n /= n_nodes .or. member /= n_cells) &
            error stop 'Unexpected bridge framing mesh size'
    end subroutine
! ------------------------------------------------------------------------------
    subroutine add_member(framing, parts, member, from, to, category)
        !! Append one beam connectivity entry and its part label.
        type(mesh), intent(inout) :: framing
            !! Mesh with preallocated beam connectivity and offsets.
        integer, intent(inout) :: parts(:)
            !! Component ID for each beam.
        integer, intent(inout) :: member
            !! Number of beams already appended.
        integer, intent(in) :: from
            !! Beam-local node position at the start of the member.
        integer, intent(in) :: to
            !! Beam-local node position at the end of the member.
        integer, intent(in) :: category
            !! Part label of the new beam.

        member = member+1
        framing%connectivity(framing%offsets(member): &
            framing%offsets(member+1)-1) = [from,to]
        parts(member) = category
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assign_sections(parts, sections)
        !! Assign illustrative steel sections to the main member families.
        integer, intent(in) :: parts(:)
            !! Per-beam part labels in framing cell order.
        type(beam_section), allocatable, intent(out) :: sections(:)
            !! Section properties in framing cell order.
        type(beam_section) :: girder, cross_member, tower, stay
        real(real64), parameter :: radius = 0.085d0
        integer :: i

        girder = box_section(1.2d0,2.4d0,0.028d0,[0d0,1d0,0d0])
        cross_member = box_section(0.7d0,1.3d0,0.022d0,[1d0,0d0,0d0])
        tower = box_section(2.4d0,2.4d0,0.050d0,[0d0,1d0,0d0])
        ! A solid circular equivalent gives the stay its axial rigidity
        ! and mass. This is a linear beam surrogate, not a tension-only
        ! or prestressed cable model.
        stay%young = steel_e
        stay%shear = steel_g
        stay%area = pi*radius**2
        stay%iy = pi*radius**4/4d0
        stay%iz = stay%iy
        stay%torsion_constant = 2d0*stay%iy
        stay%shear_area_y = 0.9d0*stay%area
        stay%shear_area_z = stay%shear_area_y
        stay%orientation = [0d0,1d0,0d0]

        allocate(sections(size(parts)))
        do i = 1, size(parts)
            select case (parts(i))
            case (girder_part)
                sections(i) = girder
            case (cross_part)
                sections(i) = cross_member
            case (tower_part)
                sections(i) = tower
            case (stay_part)
                sections(i) = stay
            case default
                error stop 'Unknown bridge beam part'
            end select
        end do
    end subroutine
! ------------------------------------------------------------------------------
    pure function box_section(width, depth, wall, orientation) result(section)
        !! Compute idealized section properties of a closed steel box.
        real(real64), intent(in) :: width
            !! Outside dimension along the local y axis, in metres.
        real(real64), intent(in) :: depth
            !! Outside dimension along the local z axis, in metres.
        real(real64), intent(in) :: wall
            !! Uniform wall thickness, in metres.
        real(real64), intent(in) :: orientation(3)
            !! Global reference vector projected to define local y.
        type(beam_section) :: section
        real(real64) :: inside_y, inside_z, mean_y, mean_z

        inside_y = width-2d0*wall
        inside_z = depth-2d0*wall
        mean_y = width-wall
        mean_z = depth-wall
        section%young = steel_e
        section%shear = steel_g
        section%area = width*depth-inside_y*inside_z
        section%iy = (width*depth**3-inside_y*inside_z**3)/12d0
        section%iz = (depth*width**3-inside_z*inside_y**3)/12d0
        ! Thin-wall closed-section torsion, and approximate shear areas
        ! from the walls parallel to each transverse shear direction.
        section%torsion_constant = &
            4d0*(mean_y*mean_z)**2*wall/(2d0*(mean_y+mean_z))
        section%shear_area_y = 2d0*mean_y*wall
        section%shear_area_z = 2d0*mean_z*wall
        section%orientation = orientation
    end function
! ------------------------------------------------------------------------------
    subroutine build_supports(map, constraints, fixed)
        !! Apply fixed tower bases and idealized abutment bearings.
        type(beam_shell_dof_map), intent(in) :: map
            !! Combined node ordering and geometry.
        type(constraint_manager), intent(out) :: constraints
            !! Homogeneous constraints on the combined DOFs.
        integer, allocatable, intent(out) :: fixed(:)
            !! Constrained DOF indices, for checking the returned modes.
        logical, allocatable :: is_fixed(:)
        real(real64), parameter :: coordinate_tolerance = 1d-10
        integer :: i, base, n
        real(real64) :: x, z
        character(:), allocatable :: message

        n = 6*size(map%node_ids)
        allocate(is_fixed(n),source=.false.)
        do i = 1, size(map%node_ids)
            base = 6*(i-1)
            x = map%coordinates(1,i)
            z = map%coordinates(3,i)
            if (abs(z+lower*tower_step) < coordinate_tolerance) then
                is_fixed(base+1:base+6) = .true.
            else if (abs(x+half_length) < coordinate_tolerance) then
                ! Left end: restrained in X, Y and Z, with free rotations.
                is_fixed(base+1:base+3) = .true.
            else if (abs(x-half_length) < coordinate_tolerance) then
                ! Right end: free longitudinal expansion; restrained Y, Z.
                is_fixed(base+2:base+3) = .true.
            end if
        end do
        fixed = pack([(i,i=1,n)],is_fixed)
        if (size(fixed) /= 6*2*size(towers)+5*(2*ny+1)) &
            error stop 'Unexpected number of bridge support DOFs'
        ! Each relation has zero prescribed displacement or rotation and
        ! no master DOFs, so every row starts at the same empty position.
        call constraints%initialize_relations(n,fixed, &
            spread(0d0,1,size(fixed)),spread(1,1,size(fixed)+1), &
            [integer ::],[real(real64) ::],message)
        call check(message)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine write_modes(path, separator, bridge, map, parts, values, shapes)
        !! Export one VTU per mode and index the snapshots in a PVD.
        character(*), intent(in) :: path
            !! Destination collection path, ending in .pvd.
        integer, intent(in) :: separator
            !! Position of the last path separator, or zero for a basename.
        type(beam_shell_model), intent(in) :: bridge
            !! Separate frame and deck meshes.
        type(beam_shell_dof_map), intent(in) :: map
            !! Maps from the two component DOF orders to the union order.
        integer, intent(in) :: parts(:)
            !! Part labels in beam cell order.
        real(real64), intent(in) :: values(:)
            !! Eigenvalues in squared radians per second squared.
        real(real64), intent(in) :: shapes(:,:)
            !! Mass-normalized modes in combined DOF order.
        type(mesh) :: combined
        type(nodal_vector_field) :: fields(1)
        type(vtu_scalar_metadata) :: metadata(2)
        type(cell_field) :: labels(1)
        type(vtu_writer) :: writer
        integer, allocatable :: beam_nodes(:), deck_nodes(:)
        integer :: i, n, nb, first_shell
        real(real64) :: peak, steps(size(values))
        character(:), allocatable :: message, stem, files(:)
        character(3) :: mode_suffix

        ! The first DOF of a node is always its X displacement. Convert
        ! each component's first DOF to the corresponding union node.
        beam_nodes = (map%beam_dofs(1::6)+5)/6
        deck_nodes = (map%shell_dofs(1::6)+5)/6
        combined%node_ids = map%node_ids
        combined%coordinates = map%coordinates
        combined%cell_ids = [bridge%beam_mesh%cell_ids, &
            bridge%shell_mesh%cell_ids]
        combined%cell_types = [bridge%beam_mesh%cell_types, &
            bridge%shell_mesh%cell_types]
        nb = size(parts)
        first_shell = bridge%beam_mesh%offsets(nb+1)
        combined%offsets = [bridge%beam_mesh%offsets(:nb), &
            first_shell-1+bridge%shell_mesh%offsets]
        combined%connectivity = &
            [beam_nodes(bridge%beam_mesh%connectivity), &
            deck_nodes(bridge%shell_mesh%connectivity)]
        labels(1)%name = 'bridge_part'
        labels(1)%values = [real(parts,real64), &
            spread(real(deck_part,real64),1,size(bridge%shell_mesh%cell_ids))]

        ! Export translations only. Give every display vector a peak of
        ! one metre for Warp By Vector; the amplitude and sign of a mode
        ! are not a prediction of the bridge's real motion.
        stem = path(separator+1:len(path)-len('.pvd'))
        allocate(character(len(stem)+len('_mode_000.vtu')) :: &
            files(size(values)))
        n = size(map%node_ids)
        allocate(fields(1)%values(3,n))
        fields(1)%name = 'mode_shape'
        metadata(1)%name = 'mode_number'
        metadata(2)%name = 'frequency_Hz'
        do i = 1, size(values)
            fields(1)%values(1,:) = shapes(1::6,i)
            fields(1)%values(2,:) = shapes(2::6,i)
            fields(1)%values(3,:) = shapes(3::6,i)
            peak = maxval(norm2(fields(1)%values,dim=1))
            if (peak <= 0d0) error stop 'Bridge mode has no translations'
            fields(1)%values = fields(1)%values/peak
            steps(i) = real(i,real64)
            metadata(1)%value = steps(i)
            metadata(2)%value = sqrt(values(i))/(2d0*pi)
            write(*,'(a,i2,a,f9.4,a)') 'Mode ',i,': ', &
                metadata(2)%value,' Hz'
            write(mode_suffix,'(i3.3)') i
            files(i) = stem//'_mode_'//mode_suffix//'.vtu'
            call writer%write_with_vectors(path(:separator)//files(i), &
                combined,message,vectors=fields,metadata=metadata, &
                cell_fields=labels)
            call check(message)
        end do
        ! ParaView calls these steps "time", but the keys are mode numbers,
        ! not seconds or frequencies. Repeated frequencies stay distinct.
        ! The collection uses only basenames so the whole set is portable.
        call write_pvd_collection(path,steps,files,message)
        call check(message)
        write(*,'(a,a)') 'Wrote ',path
    end subroutine
! ------------------------------------------------------------------------------
    subroutine check(message)
        !! Stop with the reported diagnostic if an operation fails.
        character(*), intent(in) :: message
            !! Empty on success, otherwise a diagnostic.

        if (len(message) /= 0) error stop message
    end subroutine
end program
