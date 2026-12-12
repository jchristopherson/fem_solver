! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program fem_thermal_electrical_tests
    !! Verify standalone thermal and electrical physics and Joule transfer.
    use iso_fortran_env, only : real64, int64
    use diffeq, only : bdf
    use linalg_sparse, only : csr_matrix
    use fem_kernel, only : mesh, cell_quadrilateral, cell_tetrahedron, &
        constraint_manager
    use fem_physics, only : thermal_problem, assemble_thermal_conduction, &
        solve_transient_thermal, electrical_conduction_problem, &
        assemble_electrical_conduction, compute_joule_heating, &
        constant_diffusion_data, constant_tensor_diffusion_data, &
        constant_tensor_diffusion_data_3d, cell_diffusion_data
    implicit none

    call test_thermal_transient()
    call test_electrical_and_joule_heating()
    call test_anisotropic_joule_heating()
    call test_spatial_tensor_joule_heating()
contains
! ------------------------------------------------------------------------------
    subroutine test_thermal_transient()
        !! Verify thermal assembly and transient behavior against a one-DOF case.
        type(thermal_problem) :: problem
        type(constraint_manager) :: constraints
        type(bdf) :: solver
        type(csr_matrix) :: matrix
        real(real64), allocatable :: rhs(:), times(:), temperatures(:,:)
        real(real64) :: exact
        integer :: i
        character(:), allocatable :: error

        call make_unit_quad(problem%model)
        problem%field_name = 'temperature'
        allocate(problem%capacity,source=constant_diffusion_data(1d0))
        allocate(problem%source,source=constant_diffusion_data(1d0))
        allocate(problem%conductivity,source=constant_diffusion_data(1d0))
        call assemble_thermal_conduction(problem,0d0,matrix,rhs,error)
        call require(error == '' .and. size(rhs) == 4, &
            'assemble steady thermal conduction: '//error)

        call constraints%initialize_relations(4,[2,3,4],[0d0,0d0,0d0], &
            [1,1,1,1],[integer ::],[real(real64) ::],error)
        call require(error == '', 'initialize thermal constraints: '//error)
        call solver%set_absolute_tolerance(1d-10)
        call solver%set_relative_tolerance(1d-9)
        call solve_transient_thermal(problem,constraints,[0d0,0.05d0,0.1d0], &
            [0d0,0d0,0d0,0d0],solver,times,temperatures,error)
        call require(error == '', 'solve transient thermal problem: '//error)
        do i = 1, size(times)
            exact = 0.375d0*(1d0-exp(-6d0*times(i)))
            call require(abs(temperatures(1,i)-exact) < 3d-5, &
                'transient thermal analytical response')
            call require(maxval(abs(temperatures(2:4,i))) < 1d-14, &
                'fixed thermal boundary values')
        end do
        deallocate(problem%capacity)
        call solve_transient_thermal(problem,constraints,[0d0,0.1d0], &
            [0d0,0d0,0d0,0d0],solver,times,temperatures,error)
        call require(index(error,'capacity') > 0 .and. &
            .not. allocated(temperatures), &
            'transient thermal solve requires heat capacity')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_electrical_and_joule_heating()
        !! Verify a linear-potential field produces conservative Joule heat.
        type(electrical_conduction_problem) :: problem
        type(cell_diffusion_data) :: heating
        type(csr_matrix) :: matrix
        real(real64), allocatable :: rhs(:)
        real(real64) :: potential(4)
        character(:), allocatable :: error

        call make_unit_quad(problem%model)
        problem%field_name = 'potential'
        allocate(problem%conductivity,source=constant_diffusion_data(2d0))
        allocate(problem%source,source=constant_diffusion_data(0d0))
        call assemble_electrical_conduction(problem,0d0,matrix,rhs,error)
        call require(error == '' .and. size(rhs) == 4, &
            'assemble electrical conduction: '//error)
        potential = problem%model%coordinates(1,:)
        call compute_joule_heating(problem,potential,0d0,heating,error)
        call require(error == '', 'compute Joule heat: '//error)
        call require(size(heating%values) == 1 .and. &
            abs(heating%values(1)-2d0) < 1d-12, &
            'uniform Joule heat equals sigma times field squared')
        deallocate(problem%conductivity)
        allocate(problem%conductivity,source=constant_diffusion_data(1d0))
        potential = [0d0,0d0,1d0,0d0]
        call compute_joule_heating(problem,potential,0d0,heating,error)
        call require(error == '', 'integrate nonuniform Joule heat: '//error)
        call require(abs(heating%values(1)-2d0/3d0) < 1d-12, &
            'cell-average Joule heat preserves quadrature-integrated power')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_anisotropic_joule_heating()
        !! Verify Joule heating uses the inverse anisotropic conductivity.
        type(electrical_conduction_problem) :: problem
        type(cell_diffusion_data) :: heating
        real(real64) :: potential(4)
        character(:), allocatable :: error

        call make_unit_quad(problem%model)
        problem%field_name = 'potential'
        allocate(problem%tensor,source=constant_tensor_diffusion_data( &
            reshape([2d0,0.5d0,0.5d0,3d0],[2,2])))
        allocate(problem%source,source=constant_diffusion_data(0d0))
        potential = problem%model%coordinates(1,:)
        call compute_joule_heating(problem,potential,0d0,heating,error)
        call require(error == '', 'compute anisotropic Joule heat: '//error)
        call require(abs(heating%values(1)-2d0) < 1d-12, &
            'anisotropic Joule heat equals grad(V) dot sigma grad(V)')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_spatial_tensor_joule_heating()
        !! Verify three-dimensional anisotropic Joule heating.
        type(electrical_conduction_problem) :: problem
        type(cell_diffusion_data) :: heating
        real(real64) :: potential(4)
        character(:), allocatable :: error

        call make_unit_tetrahedron(problem%model)
        problem%field_name = 'potential'
        allocate(problem%tensor_3d,source= &
            constant_tensor_diffusion_data_3d(reshape([2d0,0.2d0,0d0, &
            0.2d0,3d0,0.1d0,0d0,0.1d0,4d0],[3,3])))
        allocate(problem%source,source=constant_diffusion_data(0d0))
        potential = problem%model%coordinates(1,:)
        call compute_joule_heating(problem,potential,0d0,heating,error)
        call require(error == '', 'compute spatial tensor Joule heat: '//error)
        call require(abs(heating%values(1)-2d0) < 1d-12, &
            'spatial anisotropic Joule heat uses inverse conductivity')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine make_unit_quad(model)
        !! Create one positively oriented unit-square quadrilateral.
        type(mesh), intent(out) :: model
            !! Unit-square mesh on success.

        model%coordinates = reshape([0d0,0d0,0d0, 1d0,0d0,0d0, &
            1d0,1d0,0d0, 0d0,1d0,0d0],[3,4])
        model%node_ids = [1_int64,2_int64,3_int64,4_int64]
        model%cell_ids = [10_int64]
        model%cell_types = [cell_quadrilateral]
        model%offsets = [1,5]
        model%connectivity = [1,2,3,4]
    end subroutine
! ------------------------------------------------------------------------------
    subroutine make_unit_tetrahedron(model)
        !! Create a positively oriented unit tetrahedron.
        type(mesh), intent(out) :: model
            !! Unit-tetrahedron mesh on success.

        model%coordinates = reshape([0d0,0d0,0d0, 1d0,0d0,0d0, &
            0d0,1d0,0d0, 0d0,0d0,1d0],[3,4])
        model%node_ids = [1_int64,2_int64,3_int64,4_int64]
        model%cell_ids = [10_int64]
        model%cell_types = [cell_tetrahedron]
        model%offsets = [1,5]
        model%connectivity = [1,2,3,4]
    end subroutine
! ------------------------------------------------------------------------------
    subroutine require(condition, message)
        !! Stop with a diagnostic when a test assertion fails.
        logical, intent(in) :: condition
            !! Assertion result.
        character(*), intent(in) :: message
            !! Failure description.

        if (.not. condition) then
            write(*,'(a)') trim(message)
            error stop 1
        end if
    end subroutine
end program
