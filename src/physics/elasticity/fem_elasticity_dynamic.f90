! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_elasticity_dynamic
    !! Elastic force adapter for second-order kernel integrators.
    use iso_fortran_env, only : real64
    use linalg_sparse, only : csr_matrix, matmul
    use fem_mesh, only : mesh
    use fem_boundary_conditions, only : constant_boundary_value, &
        neumann_condition
    use fem_generalized_alpha, only : dynamic_problem
    use fem_nonlinear_solvers, only : nonlinear_ok, nonlinear_error
    use fem_elasticity, only : assemble_elasticity_2d
    use fem_elasticity_3d, only : assemble_elasticity_3d
    use fem_elasticity_materials, only : isotropic_elastic_material, &
        anisotropic_elastic_material
    use fem_finite_strain_problem, only : finite_strain_problem
    implicit none
    private
    public :: elasticity_dynamic_problem

    type :: small_strain_cache
        !! Small-strain stiffness and load with the inputs that produced them.
        !! The problem data are public and may change between evaluations, so
        !! the inputs are compared rather than assumed constant.
        logical :: has_stiffness = .false.
            !! True if stiffness matches the stiffness inputs below.
        logical :: has_load = .false.
            !! True if load matches all inputs below at every time.
        type(csr_matrix) :: stiffness
            !! Unconstrained stiffness matrix.
        real(real64), allocatable, dimension(:) :: load
            !! Unconstrained load vector.
        type(mesh) :: model
            !! Stiffness input: assembled mesh.
        integer :: dimension = 0
            !! Stiffness input: displacement dimension.
        integer :: formulation = 0
            !! Stiffness input: planar formulation.
        real(real64) :: thickness = 0d0
            !! Stiffness input: planar thickness.
        type(isotropic_elastic_material), allocatable :: isotropic(:)
            !! Stiffness input: isotropic materials.
        type(anisotropic_elastic_material), allocatable :: anisotropic(:)
            !! Stiffness input: anisotropic materials.
        integer, allocatable :: volume_degree
            !! Stiffness input: volume quadrature degree.
        real(real64) :: body_force(3) = 0d0
            !! Load input: body force.
        character(:), allocatable :: field_name
            !! Load input: displacement field name.
        type(neumann_condition), allocatable :: traction(:)
            !! Load input: tractions, all constant in space and time.
        integer, allocatable :: boundary_degree
            !! Load input: boundary quadrature degree.
        real(real64), allocatable :: temperature_nodes(:)
            !! Load input: nodal temperatures.
    end type

    type, extends(dynamic_problem) :: elasticity_dynamic_problem
        !! Reference data shared by linear and finite-strain dynamics.
        !! The constant small-strain stiffness is assembled once and reused
        !! until the data that determine it change.
        type(finite_strain_problem) :: data
            !! Mesh, material, loads and temperature descriptions.
        logical :: finite_strain = .false.
            !! True for total-Lagrangian rather than small-strain mechanics.
        type(small_strain_cache), private :: cache
            !! Reusable small-strain stiffness and load.
    contains
        procedure :: residual => elastic_dynamic_residual
        procedure :: tangent => elastic_dynamic_tangent
    end type
contains
! ------------------------------------------------------------------------------
    subroutine elastic_dynamic_residual(this, time, x, residual, status, error)
        !! Evaluate elastic internal minus external force.
        class(elasticity_dynamic_problem), intent(inout) :: this
            !! Elastic problem data.
        real(real64), intent(in) :: time
            !! Evaluation time.
        real(real64), intent(in), dimension(:) :: x
            !! Trial displacement vector.
        real(real64), intent(out), dimension(:) :: residual
            !! Full force residual on success.
        integer, intent(out) :: status
            !! Kernel nonlinear status.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64) :: saved_time

        status = nonlinear_error
        if (size(x) /= size(residual)) then
            error = 'Elastic displacement and residual dimensions differ'
            return
        end if
        if (this%finite_strain) then
            saved_time = this%data%time
            this%data%time = time
            call this%data%residual(x,residual,status,error)
            this%data%time = saved_time
        else
            call update_small_strain(this%data,this%cache,time,.true.,error)
            if (len(error) /= 0) return
            if (size(this%cache%load) /= size(x)) then
                error = 'Elastic displacement and mesh dimensions differ'
                return
            end if
            residual = matmul(this%cache%stiffness,x)-this%cache%load
            status = nonlinear_ok
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine elastic_dynamic_tangent(this, time, x, tangent, error)
        !! Evaluate the elastic force tangent.
        class(elasticity_dynamic_problem), intent(inout) :: this
            !! Elastic problem data.
        real(real64), intent(in) :: time
            !! Evaluation time.
        real(real64), intent(in), dimension(:) :: x
            !! Trial displacement vector.
        type(csr_matrix), intent(out) :: tangent
            !! Full sparse elastic tangent on success.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64) :: saved_time

        if (this%finite_strain) then
            saved_time = this%data%time
            this%data%time = time
            call this%data%tangent(x,tangent,error)
            this%data%time = saved_time
        else
            call update_small_strain(this%data,this%cache,time,.false.,error)
            if (len(error) == 0) tangent = this%cache%stiffness
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine update_small_strain(data, cache, time, need_load, error)
        !! Assemble whatever part of the small-strain system is out of date.
        type(finite_strain_problem), intent(in) :: data
            !! Mesh, material and loads.
        type(small_strain_cache), intent(inout) :: cache
            !! Stiffness, and the load at the given time if requested.
        real(real64), intent(in) :: time
            !! Evaluation time.
        logical, intent(in) :: need_load
            !! True to bring the load up to date as well as the stiffness.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(csr_matrix) :: unused

        error = ''
        if (data%dimension /= 2 .and. data%dimension /= 3) then
            error = 'Elasticity dimension must be 2 or 3'
            return
        end if
        if (allocated(data%isotropic) .eqv. allocated(data%anisotropic)) then
            error = 'Allocate exactly one elasticity material array'
            return
        end if
        if (.not. allocated(data%field_name)) then
            error = 'Displacement field name must be allocated'
            return
        end if
        if (cache%has_stiffness) &
            cache%has_stiffness = same_stiffness_inputs(data,cache)
        if (cache%has_stiffness) then
            if (.not. need_load) return
            if (cache%has_load) cache%has_load = same_load_inputs(data,cache)
            if (cache%has_load) return
            call assemble_linear(data,time,.true.,unused,cache%load,error)
            if (len(error) /= 0) return
        else
            cache%has_load = .false.
            call assemble_linear(data,time,.false.,cache%stiffness, &
                cache%load,error)
            if (len(error) /= 0) return
            cache%model = data%model
            cache%dimension = data%dimension
            cache%formulation = data%formulation
            cache%thickness = data%thickness
            if (allocated(cache%isotropic)) deallocate(cache%isotropic)
            if (allocated(data%isotropic)) cache%isotropic = data%isotropic
            if (allocated(cache%anisotropic)) deallocate(cache%anisotropic)
            if (allocated(data%anisotropic)) &
                cache%anisotropic = data%anisotropic
            call copy_integer(data%volume_degree,cache%volume_degree)
            cache%has_stiffness = .true.
        end if
        ! A callback can depend on time or on state that cannot be compared,
        ! so only a load made entirely of plain values is kept.
        if (.not. has_constant_load(data)) return
        cache%body_force = data%body_force
        cache%field_name = data%field_name
        call copy_integer(data%boundary_degree,cache%boundary_degree)
        if (allocated(cache%temperature_nodes)) &
            deallocate(cache%temperature_nodes)
        if (allocated(data%temperature_nodes)) &
            cache%temperature_nodes = data%temperature_nodes
        if (allocated(cache%traction)) deallocate(cache%traction)
        if (allocated(data%traction)) &
            allocate(cache%traction, source=data%traction)
        cache%has_load = .true.
    end subroutine
! ------------------------------------------------------------------------------
    subroutine copy_integer(source, copy)
        !! Copy an integer that may be unallocated.
        integer, allocatable, intent(in) :: source
            !! Value to copy.
        integer, allocatable, intent(inout) :: copy
            !! Copy with the same allocation status.
        if (allocated(copy)) deallocate(copy)
        if (allocated(source)) allocate(copy, source=source)
    end subroutine
! ------------------------------------------------------------------------------
    pure function same_integer(a, b) result(same)
        !! Compare two integers that may be absent.
        integer, optional, intent(in) :: a
            !! First value.
        integer, optional, intent(in) :: b
            !! Second value.
        logical :: same
            !! True if both are absent, or both are present and equal.
        same = present(a) .eqv. present(b)
        if (same .and. present(a)) same = a == b
    end function
! ------------------------------------------------------------------------------
    pure function same_mesh(a, b) result(same)
        !! Compare the mesh data used by assembly, ignoring physical groups.
        !! The cached mesh was assembled, so all its arrays are allocated.
        type(mesh), intent(in) :: a
            !! Current mesh.
        type(mesh), intent(in) :: b
            !! Cached mesh.
        logical :: same
            !! True if both meshes assemble identically.
        same = .false.
        if (.not. (allocated(a%coordinates) .and. allocated(a%node_ids) &
            .and. allocated(a%cell_ids) .and. allocated(a%cell_types) &
            .and. allocated(a%offsets) .and. &
            allocated(a%connectivity))) return
        if (any(shape(a%coordinates) /= shape(b%coordinates)) .or. &
            size(a%node_ids) /= size(b%node_ids) .or. &
            size(a%cell_ids) /= size(b%cell_ids) .or. &
            size(a%cell_types) /= size(b%cell_types) .or. &
            size(a%offsets) /= size(b%offsets) .or. &
            size(a%connectivity) /= size(b%connectivity)) return
        if (any(a%cell_types /= b%cell_types)) return
        if (any(a%offsets /= b%offsets)) return
        if (any(a%connectivity /= b%connectivity)) return
        if (any(a%cell_ids /= b%cell_ids)) return
        if (any(a%node_ids /= b%node_ids)) return
        same = all(a%coordinates == b%coordinates)
    end function
! ------------------------------------------------------------------------------
    pure function same_stiffness_inputs(data, cache) result(same)
        !! Compare all data that determine the small-strain stiffness.
        type(finite_strain_problem), intent(in) :: data
            !! Current problem data.
        type(small_strain_cache), intent(in) :: cache
            !! Inputs of the cached stiffness.
        logical :: same
            !! True if the cached stiffness is still correct.
        integer :: i

        same = .false.
        if (data%dimension /= cache%dimension .or. &
            data%formulation /= cache%formulation .or. &
            data%thickness /= cache%thickness) return
        if (.not. same_integer(data%volume_degree,cache%volume_degree)) return
        if (allocated(data%isotropic) .neqv. allocated(cache%isotropic)) return
        if (allocated(data%isotropic)) then
            if (size(data%isotropic) /= size(cache%isotropic)) return
            do i = 1, size(data%isotropic)
                if (data%isotropic(i)%young /= cache%isotropic(i)%young .or. &
                    data%isotropic(i)%poisson /= &
                    cache%isotropic(i)%poisson .or. &
                    data%isotropic(i)%expansion /= &
                    cache%isotropic(i)%expansion .or. &
                    data%isotropic(i)%reference_temperature /= &
                    cache%isotropic(i)%reference_temperature) return
            end do
        else
            if (size(data%anisotropic) /= size(cache%anisotropic)) return
            do i = 1, size(data%anisotropic)
                if (any(data%anisotropic(i)%stiffness /= &
                    cache%anisotropic(i)%stiffness) .or. &
                    any(data%anisotropic(i)%expansion /= &
                    cache%anisotropic(i)%expansion) .or. &
                    data%anisotropic(i)%reference_temperature /= &
                    cache%anisotropic(i)%reference_temperature) return
            end do
        end if
        same = same_mesh(data%model,cache%model)
    end function
! ------------------------------------------------------------------------------
    function has_constant_load(data) result(constant)
        !! Check whether the load consists only of plain, comparable values.
        type(finite_strain_problem), intent(in) :: data
            !! Problem data.
        logical :: constant
            !! False if any load is supplied by a user-defined callback.
        integer :: i

        constant = .not. allocated(data%temperature_function)
        if (.not. constant .or. .not. allocated(data%traction)) return
        do i = 1, size(data%traction)
            if (.not. allocated(data%traction(i)%flux)) then
                constant = .false.
                return
            end if
            select type (flux => data%traction(i)%flux)
            type is (constant_boundary_value)
            class default
                constant = .false.
                return
            end select
        end do
    end function
! ------------------------------------------------------------------------------
    function same_load_inputs(data, cache) result(same)
        !! Compare the data that determine a constant load, other than those
        !! already checked for the stiffness.
        type(finite_strain_problem), intent(in) :: data
            !! Current problem data.
        type(small_strain_cache), intent(in) :: cache
            !! Inputs of the cached load.
        logical :: same
            !! True if the cached load is still correct.
        integer :: i

        same = .false.
        if (.not. has_constant_load(data)) return
        if (any(data%body_force /= cache%body_force)) return
        if (data%field_name /= cache%field_name) return
        if (.not. same_integer(data%boundary_degree, &
            cache%boundary_degree)) return
        if (allocated(data%temperature_nodes) .neqv. &
            allocated(cache%temperature_nodes)) return
        if (allocated(data%temperature_nodes)) then
            if (size(data%temperature_nodes) /= &
                size(cache%temperature_nodes)) return
            if (any(data%temperature_nodes /= cache%temperature_nodes)) return
        end if
        if (allocated(data%traction) .neqv. allocated(cache%traction)) return
        if (allocated(data%traction)) then
            if (size(data%traction) /= size(cache%traction)) return
            do i = 1, size(data%traction)
                if (.not. same_traction(data%traction(i), &
                    cache%traction(i))) return
            end do
        end if
        same = .true.
    end function
! ------------------------------------------------------------------------------
    function same_traction(a, b) result(same)
        !! Compare two tractions, treating any callback as different.
        type(neumann_condition), intent(in) :: a
            !! Current traction.
        type(neumann_condition), intent(in) :: b
            !! Cached traction, which passed validation.
        logical :: same
            !! True if both apply the same constant value to the same cells.

        same = .false.
        if (.not. allocated(a%field_name) .or. &
            .not. allocated(a%target_ids)) return
        if (a%component /= b%component .or. &
            a%field_name /= b%field_name) return
        if (size(a%target_ids) /= size(b%target_ids)) return
        if (any(a%target_ids /= b%target_ids)) return
        select type (current => a%flux)
        type is (constant_boundary_value)
            select type (cached => b%flux)
            type is (constant_boundary_value)
                same = current%value == cached%value
            end select
        end select
    end function
! ------------------------------------------------------------------------------
    subroutine assemble_linear(data, time, load_only, tangent, rhs, error)
        !! Dispatch small-strain assembly for data that update_small_strain
        !! has checked, using the stored material type.
        type(finite_strain_problem), intent(in) :: data
            !! Mesh, material and loads.
        real(real64), intent(in) :: time
            !! Evaluation time.
        logical, intent(in) :: load_only
            !! True to skip the stiffness and leave it empty.
        type(csr_matrix), intent(out) :: tangent
            !! Full stiffness matrix unless load_only is true.
        real(real64), allocatable, intent(out), dimension(:) :: rhs
            !! Full load vector.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.

        if (data%dimension == 2) then
            if (allocated(data%isotropic)) then
                call assemble_elasticity_2d(data%model,data%isotropic, &
                    data%formulation,data%thickness,data%body_force(:2), &
                    data%field_name,time,tangent,rhs,error,data%traction, &
                    data%volume_degree,data%boundary_degree, &
                    data%temperature_nodes,data%temperature_function, &
                    load_only)
            else
                call assemble_elasticity_2d(data%model,data%anisotropic, &
                    data%formulation,data%thickness,data%body_force(:2), &
                    data%field_name,time,tangent,rhs,error,data%traction, &
                    data%volume_degree,data%boundary_degree, &
                    data%temperature_nodes,data%temperature_function, &
                    load_only)
            end if
        else
            if (allocated(data%isotropic)) then
                call assemble_elasticity_3d(data%model,data%isotropic, &
                    data%body_force,data%field_name,time,tangent,rhs,error, &
                    data%traction,data%volume_degree,data%boundary_degree, &
                    data%temperature_nodes,data%temperature_function, &
                    load_only)
            else
                call assemble_elasticity_3d(data%model,data%anisotropic, &
                    data%body_force,data%field_name,time,tangent,rhs,error, &
                    data%traction,data%volume_degree,data%boundary_degree, &
                    data%temperature_nodes,data%temperature_function, &
                    load_only)
            end if
        end if
    end subroutine
end module
