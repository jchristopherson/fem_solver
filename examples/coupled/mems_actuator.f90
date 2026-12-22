! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
!
! EXAMPLE: A THERMALLY ACTUATED MEMS DEVICE
!
! A voltage drives current through a set of slender silicon beams. The current
! heats the beams, the beams grow longer, and because they are slightly
! inclined they push a central shuttle sideways. The shuttle then moves two
! flexures through small blocks of silicon underneath it.
!
! Three different physical problems describe this device, each one feeding the
! next:
!
!   voltage -> current -> heat -> temperature -> expansion -> motion
!
! The coupling runs in one direction only, because the material properties
! used here do not depend on temperature. The problems can therefore be solved
! one after the other instead of all at once:
!
!   1. ELECTRICAL (steady). Currents settle far faster than heat moves, so
!      one steady solution is enough. It gives the heat produced in each cell.
!   2. THERMAL (transient). That heat warms the device over time.
!   3. ELASTIC (static at each output time). The motion is far slower than
!      the vibrations of the device, so inertia is neglected.
!
! BONDED BODIES. The device is a stack of two silicon layers with an oxide
! film between them. The upper "device" layer contains the actuator and two
! flexures; the lower "handle" layer contains a frame and two small blocks.
! These six bodies are meshed separately, so their nodes do not coincide
! where they touch. The program bonds them with TIES: each device node on the
! interface is made to follow the handle surface beneath it. The oxide is not
! modeled, but because it insulates, the electrical problem has no ties. Heat
! and motion pass through a perfect bond.
!
! WHAT IS NEGLECTED. Heat lost to the air, thermal radiation, the thermal
! resistance of the oxide, and the change of silicon's properties with
! temperature. Cooling by the air and by radiation lowers the temperature of a
! real device, and the oxide raises it. Add them before relying on the
! results for a design.
!
! RUNNING IT. From the repository root:
!
!   mems_actuator
!
! reads examples/coupled/mems_actuator.msh and writes its results to the same
! folder. Two optional arguments replace the mesh file and the output folder.
! Open mems_actuator.pvd in ParaView, apply the "Warp By Vector" filter to
! "displacement", and color by "temperature". The motion is a few micrometers,
! so use a large scale factor.
!
! UNITS. The mesh is drawn in millimeters. It is converted to meters as soon
! as it is read, and everything after that is in SI units.
!
program mems_actuator
    !! Solve electrical heating, heat flow, and motion of a MEMS actuator.
    use iso_fortran_env, only : real64, int64
    use diffeq, only : rosenbrock
    use linalg_sparse, only : csr_matrix, matmul
    use fem_kernel, only : mesh, gmsh_reader, vtu_writer, nodal_field, &
        nodal_vector_field, cell_field, nodal_dof_map, constraint_manager, &
        collect_physical_group, bonded_tie, create_bonded_tie, &
        initialize_tied_constraints, csr_direct_solver, &
        iterative_solver_info, use_direct_ode_solver, write_pvd_collection
    use fem_physics, only : electrical_conduction_problem, &
        assemble_electrical_conduction, compute_joule_heating, &
        thermal_problem, assemble_thermal_conduction, &
        solve_transient_thermal, constant_diffusion_data, &
        cell_diffusion_data, isotropic_elastic_material, &
        assemble_elasticity_3d
    use fem_application, only : solve_constrained_linear_system
    implicit none

    ! ---- Operating conditions ------------------------------------------------
    real(real64), parameter :: voltage = 5d0
        !! Voltage across the electrodes, V.
    real(real64), parameter :: ambient = 293.15d0
        !! Initial temperature, and that of the handle's bottom surface, K.
    real(real64), parameter :: output_times(9) = [0d0,1d-3,1d-2,3d-2,1d-1, &
        3d-1,1d0,3d0,1d1]
        !! Times at which results are written, s. The voltage is switched on
        !! at time zero. The temperature changes quickly at first and slowly
        !! later, so the interval grows.

    ! ---- Properties of silicon -----------------------------------------------
    real(real64), parameter :: resistivity = 1d-4
        !! Electrical resistivity of doped silicon, ohm-m (0.01 ohm-cm).
    real(real64), parameter :: conductivity = 148d0
        !! Thermal conductivity, W/(m-K).
    real(real64), parameter :: density = 2330d0
        !! Mass density, kg/m^3.
    real(real64), parameter :: specific_heat = 712d0
        !! Specific heat, J/(kg-K).
    real(real64), parameter :: young = 169d9
        !! Young's modulus, Pa. Silicon is really anisotropic; one
        !! representative value is used for all directions.
    real(real64), parameter :: poisson = 0.22d0
        !! Poisson's ratio.
    real(real64), parameter :: expansion = 2.6d-6
        !! Linear thermal expansion coefficient, 1/K.

    real(real64), parameter :: bond_tolerance = 1d-6
        !! Largest gap that is bonded, m. The surfaces touch, so this only has
        !! to exceed rounding errors. Nodes farther than this from the other
        !! layer hang over a gap and stay free.
    character(*), parameter :: stem = 'mems_actuator'
        !! First part of the name of every output file.

    type(mesh) :: model
    type(bonded_tie) :: tie
    type(electrical_conduction_problem) :: electrical
    type(cell_diffusion_data) :: joule_heat
    type(thermal_problem) :: thermal
    type(rosenbrock) :: integrator
    real(real64), allocatable, dimension(:) :: potential, times
    real(real64), allocatable, dimension(:,:) :: temperatures, displacements
    character(1024) :: mesh_file, folder
    integer(int64) :: clock
    integer :: status

    ! ---- Command-line arguments ----------------------------------------------
    mesh_file = 'examples/coupled/mems_actuator.msh'
    folder = 'examples/coupled'
    if (command_argument_count() > 0) then
        call get_command_argument(1,mesh_file,status=status)
        if (status /= 0) error stop 'Invalid mesh file argument'
    end if
    if (command_argument_count() > 1) then
        call get_command_argument(2,folder,status=status)
        if (status /= 0) error stop 'Invalid output folder argument'
    end if
    call system_clock(clock)

    call read_model()
    call bond_layers()
    call solve_electrical()
    call solve_thermal()
    call solve_elastic()
    call write_results()
contains
! ------------------------------------------------------------------------------
    subroutine read_model()
        !! Read the mesh and convert it from millimeters to meters.
        type(gmsh_reader) :: reader
        character(:), allocatable :: error

        call reader%read(trim(mesh_file),model,error)
        call check(error)
        model%coordinates = 1d-3*model%coordinates
        write(*,'(a,i0,a,i0,a)') 'Read ',size(model%node_ids),' nodes and ', &
            size(model%cell_ids),' cells.'
        call report_time('Reading')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine bond_layers()
        !! Bond the device layer to the handle layer.
        !!
        !! A tie has two sides. Each SLAVE node is attached to a point on a
        !! MASTER face, and its value is interpolated from the nodes of that
        !! face. Choose the side with the finer mesh as the slave: a node
        !! whose neighbors on the other side are all tied is then not left
        !! free to pass through the surface. Here that is the device layer.
        !!
        !! One tie holds all three device bodies. A node can be a slave in
        !! only one tie, and the actuator touches three different handle
        !! bodies, so listing every master face together is the simplest way.
        integer(int64), allocatable, dimension(:) :: faces, nodes, unused
        character(:), allocatable :: error

        call collect_surfaces([character(28) :: 'Handle_Top_Surface', &
            'Front_Handle_Top_Surface','Rear_Handle_Top_Surface'], &
            faces,unused)
        call collect_surfaces([character(28) :: 'Actuator_Bottom_Surface', &
            'Front_Flexure_Bottom_Surface','Rear_Flexure_Bottom_Surface'], &
            unused,nodes)
        call create_bonded_tie(model,faces,nodes,bond_tolerance,tie,error)
        call check(error)

        ! Always look at these numbers. Too few bonded nodes means that a
        ! body is loose, or that a bond is a hinge.
        write(*,'(a,i0,a,i0,a)') 'Bonded ',size(tie%slaves), &
            ' device nodes; ',size(tie%untied),' hang over gaps and are free.'
        call report_time('Bonding')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine solve_electrical()
        !! Find the voltage in the actuator and the heat its current produces.
        type(nodal_dof_map) :: map
        type(constraint_manager) :: constraints
        type(csr_direct_solver) :: solver
        type(iterative_solver_info) :: info
        type(csr_matrix) :: matrix
        real(real64), allocatable, dimension(:) :: rhs, current, values
        integer, allocatable, dimension(:) :: left, right, inside, dofs
        logical, allocatable, dimension(:) :: fixed
        character(:), allocatable :: error
        integer :: i

        electrical%model = model
        electrical%field_name = 'potential'
        allocate(electrical%conductivity, &
            source=constant_diffusion_data(1d0/resistivity))
        allocate(electrical%source,source=constant_diffusion_data(0d0))
        call assemble_electrical_conduction(electrical,0d0,matrix,rhs,error)
        call check(error)

        ! Only the actuator carries current. The other bodies share no nodes
        ! with it, and no tie connects them here, so they are electrically
        ! separate. Their voltage still has to be pinned to something, or the
        ! equations would have no unique answer. Zero volts everywhere gives
        ! no current and no heat.
        left = group_nodes(2,'Left_Electrode_Surface')
        right = group_nodes(2,'Right_Electrode_Surface')
        inside = group_nodes(3,'Actuator')
        allocate(fixed(size(model%node_ids)),source=.true.)
        fixed(inside) = .false.
        fixed(left) = .true.
        fixed(right) = .true.
        allocate(potential(size(fixed)),source=0d0)
        potential(left) = voltage
        dofs = pack([(i,i=1,size(fixed))],fixed)
        values = potential(dofs)

        ! A scalar field has one unknown per node, so node positions and
        ! unknowns have the same numbering. The empty list says "no ties".
        call map%initialize(model,1,error)
        call check(error)
        call initialize_tied_constraints(constraints,map,[bonded_tie ::], &
            dofs,values,error)
        call check(error)
        call solve_constrained_linear_system(matrix,rhs,constraints,solver, &
            potential,info,error)
        call check(error)

        ! Heat per unit volume, sigma*|grad(phi)|^2, averaged over each cell.
        call compute_joule_heating(electrical,potential,0d0,joule_heat,error)
        call check(error)

        ! The current leaving each node is K*phi. Away from the electrodes it
        ! is zero; added over one electrode it is the current through the
        ! device.
        current = matmul(matrix,potential)
        write(*,'(a,f8.4,a,f8.3,a,f8.4,a)') 'Current:    ', &
            sum(current(left)),' A, resistance ', &
            voltage/sum(current(left)),' ohm, power ', &
            voltage*sum(current(left)),' W'
        call report_time('Electrical solution')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine solve_thermal()
        !! Find how the temperature changes after the voltage is applied.
        type(nodal_dof_map) :: map
        type(constraint_manager) :: constraints
        type(csr_matrix) :: matrix
        real(real64), allocatable, dimension(:) :: heat, flow, initial
        integer, allocatable, dimension(:) :: base
        character(:), allocatable :: error

        thermal%model = model
        thermal%field_name = 'temperature'
        allocate(thermal%capacity, &
            source=constant_diffusion_data(density*specific_heat))
        allocate(thermal%conductivity, &
            source=constant_diffusion_data(conductivity))
        allocate(thermal%source,source=joule_heat)

        ! The bottom of the handle stays at ambient temperature. A surface
        ! without a condition is insulated. The ties let heat pass between
        ! the layers.
        base = group_nodes(2,'Fixed_Surface')
        call map%initialize(model,1,error)
        call check(error)
        call initialize_tied_constraints(constraints,map,[tie],base, &
            spread(ambient,1,size(base)),error)
        call check(error)

        ! The Rosenbrock integrator suits this problem because the heat
        ! source does not change with time. Prefer BDF for a source that
        ! does. The direct solver factors the equations instead of iterating
        ! on them, which is reliable for a thin, badly proportioned mesh.
        ! Both tolerances apply to the temperature in kelvin.
        call integrator%set_relative_tolerance(1d-6)
        call integrator%set_absolute_tolerance(1d-4)
        call use_direct_ode_solver(integrator)
        allocate(initial(size(model%node_ids)),source=ambient)
        call solve_transient_thermal(thermal,constraints,output_times, &
            initial,integrator,times,temperatures,error)
        call check(error)

        ! Check the answer with an energy balance. In the steady state, all
        ! of the heat produced must leave through the base. A lower value
        ! means that the device is still warming up.
        call assemble_thermal_conduction(thermal,0d0,matrix,heat,error)
        call check(error)
        flow = heat-matmul(matrix,temperatures(:,size(times)))
        write(*,'(a,f8.4,a,f8.4,a)') 'Heat:       ',sum(heat), &
            ' W produced, ',sum(flow(base)),' W leaves the base at the end'
        call report_time('Thermal solution')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine solve_elastic()
        !! Find the displacement caused by the temperature at each time.
        type(isotropic_elastic_material) :: silicon(1)
        type(nodal_dof_map) :: map
        type(constraint_manager) :: constraints
        type(csr_direct_solver) :: solver
        type(csr_matrix) :: matrix, reduced_matrix, unused
        real(real64), allocatable, dimension(:) :: rhs, reduced, free, full
        integer, allocatable, dimension(:) :: base, dofs
        character(:), allocatable :: error
        integer :: i, n

        silicon(1)%young = young
        silicon(1)%poisson = poisson
        silicon(1)%expansion = expansion
        silicon(1)%reference_temperature = ambient
        n = size(model%node_ids)
        allocate(displacements(3*n,size(times)))

        ! Every node moves in three directions, numbered node by node:
        ! x, y, z of node 1, then x, y, z of node 2, and so on. The bottom of
        ! the handle is held in all three.
        base = group_nodes(2,'Fixed_Surface')
        dofs = [3*base-2,3*base-1,3*base]
        call map%initialize(model,3,error)
        call check(error)
        call initialize_tied_constraints(constraints,map,[tie],dofs, &
            spread(0d0,1,size(dofs)),error)
        call check(error)

        ! The stiffness does not depend on temperature, so assemble and
        ! factor it once. REDUCE removes the fixed and the tied unknowns,
        ! moving what acts on a tied node to its master nodes.
        call assemble_elasticity_3d(model,silicon,[0d0,0d0,0d0], &
            'displacement',0d0,matrix,rhs,error)
        call check(error)
        call constraints%reduce_matrix(matrix,reduced_matrix,error)
        call check(error)
        call solver%factor(reduced_matrix,error)
        call check(error)
        call report_time('Elastic factorization')

        ! Only the load changes from one time to the next: heated material
        ! pushes on its surroundings. LOAD_ONLY skips the stiffness, and the
        ! factors are reused, so each time costs a small fraction of the
        ! first. All prescribed displacements are zero, so they add nothing
        ! to the load.
        do i = 1, size(times)
            call assemble_elasticity_3d(model,silicon,[0d0,0d0,0d0], &
                'displacement',times(i),unused,rhs,error, &
                temperature_nodes=temperatures(:,i),load_only=.true.)
            call check(error)
            call constraints%reduce_vector(rhs,reduced,error)
            call check(error)
            call solver%solve_factored(reduced,free,error)
            call check(error)
            ! EXPAND restores the fixed and tied unknowns.
            call constraints%expand(free,full,error)
            call check(error)
            displacements(:,i) = full
        end do
        call report_time('Elastic solutions')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine write_results()
        !! Write one ParaView file per output time, and print a summary.
        type(vtu_writer) :: writer
        type(nodal_field) :: scalars(2)
        type(nodal_vector_field) :: vectors(1)
        type(cell_field) :: cells(1)
        character(64), allocatable, dimension(:) :: files
        character(:), allocatable :: error
        integer :: i, actuator, front, rear

        ! These points lie on the centerline of the three moving shuttles.
        actuator = nearest_node([0d0,0d0,0.127d-3])
        front = nearest_node([-4.572d-3,0d0,0.127d-3])
        rear = nearest_node([4.572d-3,0d0,0.127d-3])
        write(*,'(/,a)') '                Peak   X motion of the shuttles (um)'
        write(*,'(a)') '  Time (s)  temp. (K)  actuator     front      rear'

        scalars(1)%name = 'temperature'
        scalars(2)%name = 'potential'
        scalars(2)%values = potential
        vectors(1)%name = 'displacement'
        cells(1)%name = 'joule_heating'
        cells(1)%values = joule_heat%values
        allocate(files(size(times)))
        do i = 1, size(times)
            write(*,'(f10.4,f11.2,3f10.3)') times(i), &
                maxval(temperatures(:,i)), &
                1d6*displacements(3*actuator-2,i), &
                1d6*displacements(3*front-2,i),1d6*displacements(3*rear-2,i)
            scalars(1)%values = temperatures(:,i)
            vectors(1)%values = reshape(displacements(:,i), &
                [3,size(model%node_ids)])
            write(files(i),'(a,"_",i2.2,".vtu")') stem,i-1
            call writer%write_with_vectors( &
                trim(folder)//'/'//trim(files(i)),model, &
                error,scalars,vectors,cell_fields=cells)
            call check(error)
        end do

        ! The collection file tells ParaView the time of each result file.
        call write_pvd_collection(trim(folder)//'/'//stem//'.pvd',times, &
            files,error)
        call check(error)
        write(*,'(/,a)') 'Wrote '//trim(folder)//'/'//stem//'.pvd'
        call report_time('Writing')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine collect_surfaces(names, cells, nodes)
        !! List the faces and nodes of several named surfaces.
        character(*), intent(in) :: names(:)
            !! Names of physical surfaces that share no faces or nodes.
        integer(int64), allocatable, intent(out) :: cells(:)
            !! Cell IDs of all faces.
        integer(int64), allocatable, intent(out) :: nodes(:)
            !! Node IDs of all faces.
        integer(int64), allocatable, dimension(:) :: some_cells, some_nodes
        character(:), allocatable :: error
        integer :: i

        allocate(cells(0),nodes(0))
        do i = 1, size(names)
            call collect_physical_group(model,2,some_cells,some_nodes,error, &
                name=trim(names(i)))
            call check(error)
            cells = [cells,some_cells]
            nodes = [nodes,some_nodes]
        end do
    end subroutine
! ------------------------------------------------------------------------------
    function group_nodes(dimension, name) result(positions)
        !! List the nodes of one named region by their position in the mesh.
        integer, intent(in) :: dimension
            !! Two for a surface, three for a volume.
        character(*), intent(in) :: name
            !! Name of the physical group.
        integer, allocatable :: positions(:)
            !! Positions in the node arrays of the mesh, without repeats.
        logical, allocatable :: selected(:)
        integer :: i, j, group, cell

        ! A mesh file numbers its nodes freely, so these positions are not
        ! the same as the node IDs. Results are stored by position.
        group = 0
        do i = 1, size(model%physical_groups)
            if (model%physical_groups(i)%dimension == dimension .and. &
                model%physical_groups(i)%name == name) group = i
        end do
        if (group == 0) call check('The mesh has no group named '//name)
        allocate(selected(size(model%node_ids)),source=.false.)
        do i = 1, size(model%physical_groups(group)%cell_indices)
            cell = model%physical_groups(group)%cell_indices(i)
            do j = model%offsets(cell), model%offsets(cell+1)-1
                selected(model%connectivity(j)) = .true.
            end do
        end do
        positions = pack([(i,i=1,size(selected))],selected)
    end function
! ------------------------------------------------------------------------------
    integer function nearest_node(point)
        !! Find the position of the node closest to a point.
        real(real64), intent(in) :: point(3)
            !! Location, m.
        real(real64) :: distance, best
        integer :: i

        nearest_node = 1
        best = huge(best)
        do i = 1, size(model%node_ids)
            distance = norm2(model%coordinates(:,i)-point)
            if (distance < best) then
                best = distance
                nearest_node = i
            end if
        end do
    end function
! ------------------------------------------------------------------------------
    subroutine report_time(stage)
        !! Print the time used since the last report.
        character(*), intent(in) :: stage
            !! Name of the work that has just finished.
        integer(int64) :: now, rate

        call system_clock(now,rate)
        write(*,'(4x,a,": ",f0.1," s")') stage, &
            real(now-clock,real64)/real(rate,real64)
        clock = now
    end subroutine
! ------------------------------------------------------------------------------
    subroutine check(message)
        !! Stop with a diagnostic if an operation has failed.
        !!
        !! Library procedures never stop the program. They return an error
        !! message, which is empty on success, so always look at it.
        character(*), intent(in) :: message
            !! Empty on success, otherwise a diagnostic.

        if (len(message) /= 0) error stop message
    end subroutine
end program
