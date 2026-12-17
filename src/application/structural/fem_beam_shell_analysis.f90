! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_beam_shell_analysis
    !! Combined static and modal workflows for beam-shell structures.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix, create_csr_matrix, &
        validate_csr_storage, operator(+), size
    use fem_mesh, only : mesh
    use fem_constraints, only : constraint_manager
    use fem_linear_solvers, only : linear_system_solver, iterative_solver_info
    use fem_modal, only : modal_options, modal_info, solve_modes
    use fem_beam, only : beam_section, beam_timoshenko, assemble_beam_3d, &
        assemble_beam_mass_3d
    use fem_shell, only : assemble_shell_3d
    use fem_shell_mass, only : assemble_shell_mass_3d
    use fem_elasticity_materials, only : isotropic_elastic_material
    use fem_linear_analysis, only : solve_constrained_linear_system
    use fem_modal_participation, only : modal_participation_report, &
        compute_modal_participation
    implicit none
    private
    public :: beam_shell_model, beam_shell_dof_map
    public :: initialize_beam_shell_dof_map
    public :: solve_beam_shell_static, solve_beam_shell_modes

    type :: beam_shell_model
        !! Separate beam and Q8 shell components sharing six nodal DOFs.
        type(mesh) :: beam_mesh
            !! Straight two-node beam cells.
        type(beam_section), allocatable :: beam_sections(:)
            !! One beam section or one section per beam mesh cell.
        integer :: beam_formulation = beam_timoshenko
            !! Timoshenko or Euler--Bernoulli beam formulation.
        real(real64), allocatable :: beam_density(:)
            !! Positive beam mass density, required for modal analysis.
        type(mesh) :: shell_mesh
            !! Eight-node quadrilateral shell cells.
        real(real64), allocatable :: shell_directors(:,:)
            !! Unit nodal directors, shape (3, number of shell nodes).
        real(real64), allocatable :: shell_thickness(:)
            !! Positive shell thickness, uniform or per cell.
        type(isotropic_elastic_material), allocatable :: shell_materials(:)
            !! One isotropic material or one per shell mesh cell.
        real(real64), allocatable :: shell_density(:)
            !! Positive shell mass density, required for modal analysis.
    end type

    type :: beam_shell_dof_map
        !! Union node ordering and component-to-global DOF maps.
        integer(int64), allocatable :: node_ids(:)
            !! Beam nodes first, followed by shell-only nodes.
        real(real64), allocatable :: coordinates(:,:)
            !! Coordinates in union node order, shape (3, number of nodes).
        integer, allocatable :: beam_dofs(:)
            !! Combined global DOF for each beam-local DOF.
        integer, allocatable :: shell_dofs(:)
            !! Combined global DOF for each shell-local DOF.
    end type
contains
! ------------------------------------------------------------------------------
    subroutine initialize_beam_shell_dof_map(problem, dof_map, error)
        !! Merge shared external node IDs and form deterministic DOF maps.
        type(beam_shell_model), intent(in) :: problem
            !! Beam and shell components to combine.
        type(beam_shell_dof_map), intent(out) :: dof_map
            !! Union node data and component DOF maps.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(beam_shell_dof_map) :: result
        integer(int64), allocatable :: ids(:)
        integer, allocatable :: beam_nodes(:), shell_nodes(:)
        real(real64), allocatable :: coordinates(:,:)
        integer(int64) :: max_nodes, max_dofs
        integer :: nb, ns, n, i, node, component, stat
        character(512) :: message

        call problem%beam_mesh%validate(error)
        if (len(error) /= 0) return
        call problem%shell_mesh%validate(error)
        if (len(error) /= 0) return
        nb = size(problem%beam_mesh%node_ids)
        ns = size(problem%shell_mesh%node_ids)
        if (nb == 0 .or. ns == 0) then
            error = 'Beam-shell components must each contain mesh nodes'
            return
        end if
        max_nodes = int(nb,int64)+int(ns,int64)
        max_dofs = 6_int64*max_nodes
        if (max_nodes > int(huge(n),int64) .or. &
            max_dofs > int(huge(n),int64)) then
            error = 'Beam-shell global DOF count exceeds integer range'
            return
        end if
        allocate(ids(int(max_nodes)),coordinates(3,int(max_nodes)), &
            beam_nodes(nb),shell_nodes(ns),stat=stat,errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate beam-shell node map: '//trim(message)
            return
        end if
        ids(:nb) = problem%beam_mesh%node_ids
        coordinates(:,:nb) = problem%beam_mesh%coordinates
        do i = 1, nb
            beam_nodes(i) = i
        end do
        n = nb
        do i = 1, ns
            node = findloc(ids(:n),problem%shell_mesh%node_ids(i),dim=1)
            if (node == 0) then
                n = n+1
                node = n
                ids(node) = problem%shell_mesh%node_ids(i)
                coordinates(:,node) = problem%shell_mesh%coordinates(:,i)
            else if (.not. coordinates_match(coordinates(:,node), &
                problem%shell_mesh%coordinates(:,i))) then
                error = 'Shared beam-shell node IDs have mismatched coordinates'
                return
            end if
            shell_nodes(i) = node
        end do
        allocate(result%node_ids(n),result%coordinates(3,n), &
            result%beam_dofs(6*nb),result%shell_dofs(6*ns), &
            stat=stat,errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate beam-shell DOF map: '//trim(message)
            return
        end if
        result%node_ids = ids(:n)
        result%coordinates = coordinates(:,:n)
        do i = 1, nb
            do component = 1, 6
                result%beam_dofs(6*(i-1)+component) = &
                    6*(beam_nodes(i)-1)+component
            end do
        end do
        do i = 1, ns
            do component = 1, 6
                result%shell_dofs(6*(i-1)+component) = &
                    6*(shell_nodes(i)-1)+component
            end do
        end do
        call move_alloc(result%node_ids,dof_map%node_ids)
        call move_alloc(result%coordinates,dof_map%coordinates)
        call move_alloc(result%beam_dofs,dof_map%beam_dofs)
        call move_alloc(result%shell_dofs,dof_map%shell_dofs)
        error = ''
    end subroutine
! ------------------------------------------------------------------------------
    subroutine solve_beam_shell_static(problem, dof_map, constraints, solver, &
        displacement, info, error, applied_loads, beam_thermal_resultants, &
        beam_temperature_nodes, beam_temperature_gradients, &
        shell_temperature_nodes, shell_temperature_gradient_nodes)
        !! Assemble and solve a combined small-strain beam-shell model.
        type(beam_shell_model), intent(in) :: problem
            !! Beam and shell geometry, material, and section data.
        type(beam_shell_dof_map), intent(in) :: dof_map
            !! Map returned by initialize_beam_shell_dof_map.
        type(constraint_manager), intent(in) :: constraints
            !! Affine constraints for six DOFs per union node.
        class(linear_system_solver), intent(in) :: solver
            !! Linear solver for the reduced global system.
        real(real64), allocatable, intent(out) :: displacement(:)
            !! Full union-node displacement and rotation vector.
        type(iterative_solver_info), intent(out) :: info
            !! Linear solver diagnostics.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), optional, intent(in) :: applied_loads(:)
            !! Additional nodal loads in combined global DOF order.
        real(real64), optional, intent(in) :: beam_thermal_resultants(:,:)
            !! Local beam thermal resultants, uniform or per beam cell.
        real(real64), optional, intent(in) :: beam_temperature_nodes(:)
            !! Beam-axis temperatures in beam node order.
        real(real64), optional, intent(in) :: beam_temperature_gradients(:,:)
            !! Cartesian beam temperature gradients, shape (3,beam nodes).
        real(real64), optional, intent(in) :: shell_temperature_nodes(:)
            !! Shell mid-surface temperatures in shell node order.
        real(real64), optional, intent(in) :: shell_temperature_gradient_nodes(:)
            !! Temperature derivatives along shell directors.
        type(csr_matrix) :: stiffness
        real(real64), allocatable :: rhs(:)

        info = iterative_solver_info()
        call assemble_combined_stiffness(problem,dof_map,stiffness,rhs,error, &
            beam_thermal_resultants,beam_temperature_nodes, &
            beam_temperature_gradients,shell_temperature_nodes, &
            shell_temperature_gradient_nodes)
        if (len(error) /= 0) return
        call add_global_loads(rhs,applied_loads,error)
        if (len(error) /= 0) return
        call solve_constrained_linear_system(stiffness,rhs,constraints,solver, &
            displacement,info,error)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine solve_beam_shell_modes(problem, dof_map, constraints, options, &
        eigenvalues, modes, info, error, participation)
        !! Assemble and solve a combined small-strain beam-shell modal model.
        type(beam_shell_model), intent(in) :: problem
            !! Beam and shell geometry, material, section, and density data.
        type(beam_shell_dof_map), intent(in) :: dof_map
            !! Map returned by initialize_beam_shell_dof_map.
        type(constraint_manager), intent(in) :: constraints
            !! Affine constraints; modal shapes use the homogeneous transform.
        type(modal_options), intent(in) :: options
            !! Eigensolver and shifted linear solver controls.
        real(real64), allocatable, intent(out) :: eigenvalues(:)
            !! Eigenvalues in ascending order, unallocated on failure.
        real(real64), allocatable, intent(out) :: modes(:,:)
            !! Full mass-normalized modes in union-node DOF order.
        type(modal_info), intent(out) :: info
            !! Modal solver diagnostics.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(modal_participation_report), optional, intent(out) :: participation
            !! Translational effective masses and ratios, empty on failure.
        type(csr_matrix) :: stiffness, mass

        info = modal_info()
        call assemble_combined_modes(problem,dof_map,stiffness,mass,error)
        if (len(error) /= 0) return
        call solve_modes(stiffness,mass,constraints,options,eigenvalues,modes, &
            info,error)
        if (len(error) /= 0) return
        if (present(participation)) then
            call compute_modal_participation( &
                mass, modes, 6, 3, participation, error &
            )
            if (len(error) /= 0) then
                deallocate(eigenvalues,modes)
                return
            end if
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assemble_combined_stiffness(problem, dof_map, stiffness, rhs, &
        error, beam_thermal_resultants, beam_temperature_nodes, &
        beam_temperature_gradients, shell_temperature_nodes, &
        shell_temperature_gradient_nodes)
        !! Assemble and map both component stiffnesses and thermal loads.
        type(beam_shell_model), intent(in) :: problem
            !! Beam and shell component data.
        type(beam_shell_dof_map), intent(in) :: dof_map
            !! Current component-to-global DOF maps.
        type(csr_matrix), intent(out) :: stiffness
            !! Combined global stiffness, empty on failure.
        real(real64), allocatable, intent(out) :: rhs(:)
            !! Combined thermal load vector, unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), optional, intent(in) :: beam_thermal_resultants(:,:)
            !! Local beam thermal resultants.
        real(real64), optional, intent(in) :: beam_temperature_nodes(:)
            !! Beam-axis temperatures.
        real(real64), optional, intent(in) :: beam_temperature_gradients(:,:)
            !! Cartesian beam temperature gradients.
        real(real64), optional, intent(in) :: shell_temperature_nodes(:)
            !! Shell mid-surface temperatures.
        real(real64), optional, intent(in) :: shell_temperature_gradient_nodes(:)
            !! Temperature derivatives along shell directors.
        type(csr_matrix) :: beam_stiffness, shell_stiffness
        type(csr_matrix) :: global_beam, global_shell
        real(real64), allocatable :: beam_rhs(:), shell_rhs(:)
        integer :: ndof, stat
        character(512) :: message

        call validate_problem(problem,.false.,error)
        if (len(error) /= 0) return
        call validate_dof_map(problem,dof_map,error)
        if (len(error) /= 0) return
        call assemble_beam_3d(problem%beam_mesh,problem%beam_sections, &
            problem%beam_formulation,beam_stiffness,beam_rhs,error, &
            thermal_resultants=beam_thermal_resultants, &
            temperature_nodes=beam_temperature_nodes, &
            temperature_gradients=beam_temperature_gradients)
        if (len(error) /= 0) return
        call assemble_shell_3d(problem%shell_mesh,problem%shell_directors, &
            problem%shell_thickness,problem%shell_materials,shell_stiffness, &
            shell_rhs,error,temperature_nodes=shell_temperature_nodes, &
            temperature_gradient_nodes=shell_temperature_gradient_nodes)
        if (len(error) /= 0) return
        ndof = 6*size(dof_map%node_ids)
        call map_component_matrix(beam_stiffness,dof_map%beam_dofs,ndof, &
            global_beam,error)
        if (len(error) /= 0) return
        call map_component_matrix(shell_stiffness,dof_map%shell_dofs,ndof, &
            global_shell,error)
        if (len(error) /= 0) return
        stiffness = global_beam+global_shell
        if (validate_csr_storage(stiffness) /= 0) then
            error = 'Combined beam-shell stiffness is invalid or nonfinite'
            return
        end if
        allocate(rhs(ndof),stat=stat,errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate combined structural RHS: '//trim(message)
            return
        end if
        rhs = 0d0
        call add_component_vector(beam_rhs,dof_map%beam_dofs,rhs,error)
        if (len(error) /= 0) return
        call add_component_vector(shell_rhs,dof_map%shell_dofs,rhs,error)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine assemble_combined_modes(problem, dof_map, stiffness, mass, error)
        !! Assemble and map combined beam-shell stiffness and mass matrices.
        type(beam_shell_model), intent(in) :: problem
            !! Beam and shell component data.
        type(beam_shell_dof_map), intent(in) :: dof_map
            !! Current component-to-global DOF maps.
        type(csr_matrix), intent(out) :: stiffness
            !! Combined global stiffness, empty on failure.
        type(csr_matrix), intent(out) :: mass
            !! Combined global mass, empty on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(csr_matrix) :: beam_stiffness, shell_stiffness
        type(csr_matrix) :: beam_mass, shell_mass
        type(csr_matrix) :: beam_stiffness_global, shell_stiffness_global
        type(csr_matrix) :: beam_mass_global, shell_mass_global
        real(real64), allocatable :: beam_rhs(:), shell_rhs(:)
        integer :: ndof

        call validate_problem(problem,.true.,error)
        if (len(error) /= 0) return
        call validate_dof_map(problem,dof_map,error)
        if (len(error) /= 0) return
        call assemble_beam_3d(problem%beam_mesh,problem%beam_sections, &
            problem%beam_formulation,beam_stiffness,beam_rhs,error)
        if (len(error) /= 0) return
        call assemble_beam_mass_3d(problem%beam_mesh,problem%beam_sections, &
            problem%beam_formulation,problem%beam_density,beam_mass,error)
        if (len(error) /= 0) return
        call assemble_shell_3d(problem%shell_mesh,problem%shell_directors, &
            problem%shell_thickness,problem%shell_materials,shell_stiffness, &
            shell_rhs,error)
        if (len(error) /= 0) return
        call assemble_shell_mass_3d(problem%shell_mesh, &
            problem%shell_directors,problem%shell_thickness, &
            problem%shell_density,shell_mass,error)
        if (len(error) /= 0) return
        ndof = 6*size(dof_map%node_ids)
        call map_component_matrix(beam_stiffness,dof_map%beam_dofs,ndof, &
            beam_stiffness_global,error)
        if (len(error) /= 0) return
        call map_component_matrix(shell_stiffness,dof_map%shell_dofs,ndof, &
            shell_stiffness_global,error)
        if (len(error) /= 0) return
        call map_component_matrix(beam_mass,dof_map%beam_dofs,ndof, &
            beam_mass_global,error)
        if (len(error) /= 0) return
        call map_component_matrix(shell_mass,dof_map%shell_dofs,ndof, &
            shell_mass_global,error)
        if (len(error) /= 0) return
        stiffness = beam_stiffness_global+shell_stiffness_global
        mass = beam_mass_global+shell_mass_global
        if (validate_csr_storage(stiffness) /= 0) then
            error = 'Combined beam-shell stiffness is invalid or nonfinite'
            return
        end if
        if (validate_csr_storage(mass) /= 0) &
            error = 'Combined beam-shell mass is invalid or nonfinite'
    end subroutine
! ------------------------------------------------------------------------------
    subroutine map_component_matrix(component, dofs, ndof, result, error)
        !! Embed one component CSR matrix into union-node global DOF order.
        type(csr_matrix), intent(in) :: component
            !! Component matrix in local node order.
        integer, intent(in) :: dofs(:)
            !! Global DOF for each component-local DOF.
        integer, intent(in) :: ndof
            !! Number of combined global DOFs.
        type(csr_matrix), intent(out) :: result
            !! Reindexed global CSR matrix.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        integer, allocatable :: rows(:), columns(:)
        real(real64), allocatable :: values(:)
        integer :: n, row, p, k, nnz, stat
        character(512) :: message

        error = ''
        if (validate_csr_storage(component) /= 0) then
            error = 'Cannot combine an invalid component matrix'
            return
        end if
        n = size(dofs)
        if (size(component,1) /= n .or. size(component,2) /= n .or. &
            any(dofs < 1) .or. any(dofs > ndof)) then
            error = 'Component matrix and DOF map dimensions differ'
            return
        end if
        nnz = size(component%values)
        allocate(rows(nnz),columns(nnz),values(nnz), &
            stat=stat,errmsg=message)
        if (stat /= 0) then
            error = 'Cannot allocate component matrix map: '//trim(message)
            return
        end if
        k = 0
        do row = 1, n
            do p = component%row_indices(row),component%row_indices(row+1)-1
                k = k+1
                rows(k) = dofs(row)
                columns(k) = dofs(component%column_indices(p))
                values(k) = component%values(p)
            end do
        end do
        result = create_csr_matrix(ndof,ndof,rows,columns,values)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine add_component_vector(component, dofs, global, error)
        !! Scatter-add a component vector into the combined DOF order.
        real(real64), intent(in) :: component(:)
            !! Component vector in local node order.
        integer, intent(in) :: dofs(:)
            !! Global DOF for each component-local entry.
        real(real64), intent(inout) :: global(:)
            !! Combined vector updated on success.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        integer :: i, global_dof

        error = ''
        if (size(component) /= size(dofs) .or. &
            any(dofs < 1) .or. any(dofs > size(global)) .or. &
            .not. all(ieee_is_finite(component))) then
            error = 'Component vector and DOF map are incompatible'
            return
        end if
        do i = 1, size(component)
            global_dof = dofs(i)
            global(global_dof) = global(global_dof)+component(i)
            if (.not. ieee_is_finite(global(global_dof))) then
                error = 'Combined structural load vector is nonfinite'
                return
            end if
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine add_global_loads(rhs, applied_loads, error)
        !! Add and validate an optional combined global load vector.
        real(real64), intent(inout) :: rhs(:)
            !! Combined beam-shell thermal load vector.
        real(real64), optional, intent(in) :: applied_loads(:)
            !! Additional loads in combined global DOF order.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.

        error = ''
        if (.not. present(applied_loads)) return
        if (size(applied_loads) /= size(rhs) .or. &
            .not. all(ieee_is_finite(applied_loads))) then
            error = 'Applied structural loads have invalid dimensions or values'
            return
        end if
        rhs = rhs+applied_loads
        if (.not. all(ieee_is_finite(rhs))) &
            error = 'Combined structural load vector is nonfinite'
    end subroutine
! ------------------------------------------------------------------------------
    subroutine validate_problem(problem, require_density, error)
        !! Check required component data before assembly.
        type(beam_shell_model), intent(in) :: problem
            !! Model to validate.
        logical, intent(in) :: require_density
            !! Require beam and shell density data for modal analysis.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.

        error = ''
        if (.not. allocated(problem%beam_sections) .or. &
            .not. allocated(problem%shell_directors) .or. &
            .not. allocated(problem%shell_thickness) .or. &
            .not. allocated(problem%shell_materials)) then
            error = 'Beam sections and shell geometry/material data are required'
            return
        end if
        if (require_density .and. &
            (.not. allocated(problem%beam_density) .or. &
            .not. allocated(problem%shell_density))) &
            error = 'Beam and shell densities are required for modal analysis'
    end subroutine
! ------------------------------------------------------------------------------
    subroutine validate_dof_map(problem, dof_map, error)
        !! Reject stale or modified maps before using their global indices.
        type(beam_shell_model), intent(in) :: problem
            !! Current component meshes.
        type(beam_shell_dof_map), intent(in) :: dof_map
            !! Map to validate.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(beam_shell_dof_map) :: expected

        call initialize_beam_shell_dof_map(problem,expected,error)
        if (len(error) /= 0) return
        if (.not. allocated(dof_map%node_ids) .or. &
            .not. allocated(dof_map%coordinates) .or. &
            .not. allocated(dof_map%beam_dofs) .or. &
            .not. allocated(dof_map%shell_dofs)) then
            error = 'Beam-shell DOF map is not initialized'
            return
        end if
        if (size(dof_map%node_ids) /= size(expected%node_ids) .or. &
            size(dof_map%coordinates,1) /= 3 .or. &
            size(dof_map%coordinates,2) /= size(expected%node_ids) .or. &
            size(dof_map%beam_dofs) /= size(expected%beam_dofs) .or. &
            size(dof_map%shell_dofs) /= size(expected%shell_dofs)) then
            error = 'Beam-shell DOF map dimensions are stale'
            return
        end if
        if (any(dof_map%node_ids /= expected%node_ids) .or. &
            any(dof_map%coordinates /= expected%coordinates) .or. &
            any(dof_map%beam_dofs /= expected%beam_dofs) .or. &
            any(dof_map%shell_dofs /= expected%shell_dofs)) &
            error = 'Beam-shell DOF map does not match the component meshes'
    end subroutine
! ------------------------------------------------------------------------------
    logical function coordinates_match(first, second)
        !! Compare shared-node coordinates within floating-point roundoff.
        real(real64), intent(in) :: first(3)
            !! Coordinates from the beam mesh.
        real(real64), intent(in) :: second(3)
            !! Coordinates from the shell mesh.
        real(real64) :: scale

        scale = max(1d0,maxval(abs(first)),maxval(abs(second)))
        coordinates_match = &
            maxval(abs(first/scale-second/scale)) <= 64d0*epsilon(1d0)
    end function
end module
