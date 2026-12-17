! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program fem_thermal_electrical_tests
    !! Verify standalone thermal and electrical physics and Joule transfer.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use diffeq, only : bdf
    use linalg_sparse, only : csr_matrix
    use fem_kernel, only : mesh, cell_quadrilateral, cell_tetrahedron, &
        cell_line, constraint_manager
    use fem_application, only : write_electrical_vtu
    use fem_physics, only : thermal_problem, assemble_thermal_conduction, &
        solve_transient_thermal, electrical_conduction_problem, &
        assemble_electrical_conduction, compute_joule_heating, &
        electrical_field_report, report_electrical_fields, &
        constant_diffusion_data, constant_tensor_diffusion_data, &
        constant_tensor_diffusion_data_3d, cell_diffusion_data
    implicit none

    call test_thermal_transient()
    call test_electrical_and_joule_heating()
    call test_anisotropic_joule_heating()
    call test_spatial_tensor_joule_heating()
    call test_electrical_field_recovery()
    call test_electrical_field_errors()
    call test_electrical_vtu()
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
    subroutine test_electrical_field_recovery()
        !! Check scalar, planar and spatial tensor fields against linear data.
        type(electrical_conduction_problem) :: problem
        type(electrical_field_report) :: report
        type(cell_diffusion_data) :: heating
        real(real64) :: potential(4), expected(3)
        integer :: i
        character(:), allocatable :: error

        call make_unit_quad(problem%model)
        problem%field_name = 'potential'
        allocate(problem%source,source=constant_diffusion_data(0d0))
        allocate(problem%conductivity,source=constant_diffusion_data(2d0))
        potential = problem%model%coordinates(1,:) + &
            2d0*problem%model%coordinates(2,:)
        call report_electrical_fields(problem,potential,0d0,report,error)
        call require(error == '', 'recover scalar electrical fields: '//error)
        call require(size(report%weights) > 0, 'scalar report has samples')
        call require(all(report%cell_ids == 10_int64), 'report cell IDs')
        call require(abs(sum(report%weights)-1d0) < 1d-12, &
            'quadrature weights integrate unit area')
        expected = [-1d0,-2d0,0d0]
        do i = 1, size(report%weights)
            call require(maxval(abs(report%electric_field(:,i)-expected)) &
                < 1d-12, 'scalar electric field sign and components')
            call require(maxval(abs(report%current_density(:,i)- &
                2d0*expected)) < 1d-12, 'scalar current density')
            call require(abs(report%joule_heating(i)-10d0) < 1d-12, &
                'scalar pointwise Joule heating')
        end do
        potential = problem%model%coordinates(1,:)* &
            problem%model%coordinates(2,:)
        call report_electrical_fields(problem,potential,0d0,report,error)
        call require(error == '', 'recover nonuniform fields: '//error)
        do i = 1, size(report%weights)
            expected = [-report%positions(2,i),-report%positions(1,i),0d0]
            call require(maxval(abs(report%electric_field(:,i)-expected)) &
                < 1d-12, 'nonuniform electric field at sample position')
            call require(abs(report%joule_heating(i)- &
                2d0*dot_product(expected,expected)) < 1d-12, &
                'nonuniform pointwise Joule heating')
        end do
        call compute_joule_heating(problem,potential,0d0,heating,error)
        call require(error == '', 'average nonuniform Joule heat: '//error)
        call require(abs(heating%values(1)-sum(report%weights* &
            report%joule_heating)/sum(report%weights)) < 1d-12, &
            'pointwise and cell-average Joule heating agree')

        deallocate(problem%conductivity)
        allocate(problem%tensor,source=constant_tensor_diffusion_data( &
            reshape([2d0,0.5d0,0.5d0,3d0],[2,2])))
        potential = problem%model%coordinates(1,:) + &
            2d0*problem%model%coordinates(2,:)
        call report_electrical_fields(problem,potential,0d0,report,error)
        call require(error == '', 'recover planar tensor fields: '//error)
        do i = 1, size(report%weights)
            call require(maxval(abs(report%electric_field(:,i)- &
                [-1d0,-2d0,0d0])) < 1d-12, 'planar tensor electric field')
            call require(maxval(abs(report%current_density(:,i)- &
                [-3d0,-6.5d0,0d0])) < 1d-12, 'planar tensor current')
            call require(abs(report%joule_heating(i)-16d0) < 1d-12, &
                'planar tensor pointwise Joule heating')
        end do
        call compute_joule_heating(problem,potential,0d0,heating,error)
        call require(error == '', 'average planar tensor Joule heat: '//error)
        call require(abs(heating%values(1)-16d0) < 1d-12, &
            'planar tensor cell-average Joule heating')

        deallocate(problem%tensor)
        call make_unit_tetrahedron(problem%model)
        allocate(problem%tensor_3d,source= &
            constant_tensor_diffusion_data_3d(reshape([2d0,0.2d0,0d0, &
            0.2d0,3d0,0.1d0,0d0,0.1d0,4d0],[3,3])))
        potential = problem%model%coordinates(1,:) + &
            2d0*problem%model%coordinates(2,:) + &
            3d0*problem%model%coordinates(3,:)
        call report_electrical_fields(problem,potential,0d0,report,error)
        call require(error == '', 'recover spatial tensor fields: '//error)
        call require(abs(sum(report%weights)-1d0/6d0) < 1d-12, &
            'quadrature weights integrate unit tetrahedron')
        do i = 1, size(report%weights)
            call require(maxval(abs(report%electric_field(:,i)- &
                [-1d0,-2d0,-3d0])) < 1d-12, 'spatial tensor electric field')
            call require(maxval(abs(report%current_density(:,i)- &
                [-2.4d0,-6.5d0,-12.2d0])) < 1d-12, &
                'spatial tensor current density')
            call require(abs(report%joule_heating(i)-52d0) < 1d-12, &
                'spatial tensor pointwise Joule heating')
        end do
        call compute_joule_heating(problem,potential,0d0,heating,error)
        call require(error == '', 'average spatial tensor Joule heat: '//error)
        call require(abs(heating%values(1)-52d0) < 1d-12, &
            'spatial tensor cell-average Joule heating')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_electrical_field_errors()
        !! Reject invalid problems and leave failed reports empty.
        type(electrical_conduction_problem) :: problem
        type(electrical_field_report) :: report
        type(cell_diffusion_data) :: heating
        real(real64) :: potential(4)
        character(:), allocatable :: error

        problem%field_name = 'potential'
        allocate(problem%source,source=constant_diffusion_data(0d0))
        allocate(problem%conductivity,source=constant_diffusion_data(2d0))
        potential = 0d0
        call report_electrical_fields(problem,potential,0d0,report,error)
        call require(len(error) > 0 .and. .not. allocated(report%weights), &
            'reject missing mesh in electrical report')
        call compute_joule_heating(problem,potential,0d0,heating,error)
        call require(len(error) > 0 .and. .not. allocated(heating%values), &
            'reject missing mesh in Joule heating')
        call make_unit_quad(problem%model)
        call report_electrical_fields(problem,potential(:3),0d0,report,error)
        call require(len(error) > 0 .and. .not. allocated(report%weights), &
            'reject wrong potential length')
        potential(1) = ieee_value(0d0,ieee_quiet_nan)
        call report_electrical_fields(problem,potential,0d0,report,error)
        call require(len(error) > 0 .and. .not. allocated(report%weights), &
            'reject nonfinite potential')
        potential = 0d0
        deallocate(problem%conductivity)
        call report_electrical_fields(problem,potential,0d0,report,error)
        call require(len(error) > 0 .and. .not. allocated(report%weights), &
            'reject missing conductivity')
        allocate(problem%conductivity,source=constant_diffusion_data(0d0))
        call report_electrical_fields(problem,potential,0d0,report,error)
        call require(len(error) > 0 .and. .not. allocated(report%weights), &
            'reject nonpositive conductivity')
        deallocate(problem%conductivity)
        allocate(problem%tensor,source=constant_tensor_diffusion_data( &
            reshape([1d0,2d0,2d0,1d0],[2,2])))
        call report_electrical_fields(problem,potential,0d0,report,error)
        call require(len(error) > 0 .and. .not. allocated(report%weights), &
            'reject indefinite conductivity tensor')
        allocate(problem%conductivity,source=constant_diffusion_data(2d0))
        call report_electrical_fields(problem,potential,0d0,report,error)
        call require(len(error) > 0 .and. .not. allocated(report%weights), &
            'reject multiple conductivity models')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_electrical_vtu()
        !! Check output values, weighted averaging, masks, and invalid reports.
        type(mesh) :: model
        type(electrical_field_report) :: report
        real(real64) :: potential(8)
        character(:), allocatable :: error

        model%coordinates = reshape([0d0,0d0,0d0, 1d0,0d0,0d0, &
            3d0,0d0,0d0, 0d0,1d0,0d0, 1d0,1d0,0d0, 3d0,1d0,0d0, &
            4d0,0d0,0d0, 4d0,1d0,0d0],[3,8])
        model%node_ids = [1_int64,2_int64,3_int64,4_int64, &
            5_int64,6_int64,7_int64,8_int64]
        model%cell_ids = [101_int64,102_int64,103_int64]
        model%cell_types = [cell_quadrilateral,cell_quadrilateral,cell_line]
        model%offsets = [1,5,9,11]
        model%connectivity = [1,2,5,4,2,3,6,5,7,8]
        potential = [0d0,1d0,2d0,3d0,4d0,5d0,6d0,7d0]
        report%cell_ids = [101_int64,101_int64,102_int64]
        report%weights = [1d0,1d0,6d0]
        report%electric_field = reshape([3d0,4d0,1d0,0d0,0d0,1d0, &
            -2d0,-1d0,2d0],[3,3])
        report%current_density = reshape([6d0,12d0,2d0,0d0,0d0,2d0, &
            -4d0,-3d0,4d0],[3,3])
        report%joule_heating = [10d0,20d0,40d0]
        call write_electrical_vtu( &
            'electrical-post-test.vtu', &
            model, &
            potential, &
            report, &
            error &
        )
        call require(error == '', 'write electrical output: '//error)
        call check_electrical_array('PointData','potential',potential)
        call check_electrical_array('PointData','electric_field', &
            [1.5d0,2d0,1d0,-1.125d0,-0.25d0,1.75d0, &
            -2d0,-1d0,2d0,1.5d0,2d0,1d0,-1.125d0,-0.25d0,1.75d0, &
            -2d0,-1d0,2d0,0d0,0d0,0d0,0d0,0d0,0d0])
        call check_electrical_array('PointData','electric_field_x', &
            [1.5d0,-1.125d0,-2d0,1.5d0,-1.125d0,-2d0,0d0,0d0])
        call check_electrical_array('PointData','electric_field_y', &
            [2d0,-0.25d0,-1d0,2d0,-0.25d0,-1d0,0d0,0d0])
        call check_electrical_array('PointData','electric_field_z', &
            [1d0,1.75d0,2d0,1d0,1.75d0,2d0,0d0,0d0])
        call check_electrical_array('PointData','electric_field_magnitude', &
            [sqrt(7.25d0),sqrt(4.390625d0),3d0,sqrt(7.25d0), &
            sqrt(4.390625d0),3d0,0d0,0d0])
        call check_electrical_array('PointData','current_density_x', &
            [3d0,-2.25d0,-4d0,3d0,-2.25d0,-4d0,0d0,0d0])
        call check_electrical_array('PointData','current_density_y', &
            [6d0,-0.75d0,-3d0,6d0,-0.75d0,-3d0,0d0,0d0])
        call check_electrical_array('PointData','current_density_z', &
            [2d0,3.5d0,4d0,2d0,3.5d0,4d0,0d0,0d0])
        call check_electrical_array('PointData','current_density_magnitude', &
            [7d0,sqrt(17.875d0),sqrt(41d0),7d0,sqrt(17.875d0), &
            sqrt(41d0),0d0,0d0])
        call check_electrical_array('PointData','joule_heating', &
            [15d0,33.75d0,40d0,15d0,33.75d0,40d0,0d0,0d0])
        call check_electrical_array('PointData','recovered_field_valid', &
            [1d0,1d0,1d0,1d0,1d0,1d0,0d0,0d0])
        call check_electrical_array('CellData','electric_field', &
            [1.5d0,2d0,1d0,-2d0,-1d0,2d0,0d0,0d0,0d0])
        call check_electrical_array('CellData','electric_field_magnitude', &
            [sqrt(7.25d0),3d0,0d0])
        call check_electrical_array('CellData','electric_field_y', &
            [2d0,-1d0,0d0])
        call check_electrical_array('CellData','current_density', &
            [3d0,6d0,2d0,-4d0,-3d0,4d0,0d0,0d0,0d0])
        call check_electrical_array('CellData','current_density_magnitude', &
            [7d0,sqrt(41d0),0d0])
        call check_electrical_array('CellData','current_density_z', &
            [2d0,4d0,0d0])
        call check_electrical_array('CellData','joule_heating', &
            [15d0,40d0,0d0])
        call check_electrical_array('CellData','recovered_field_valid', &
            [1d0,1d0,0d0])

        potential(1) = ieee_value(0d0,ieee_quiet_nan)
        call write_electrical_vtu( &
            'electrical-post-test.vtu', model, potential, report, error &
        )
        call require(len(error) > 0, 'reject nonfinite output potential')
        potential(1) = 0d0
        report%cell_ids(1) = 999_int64
        call write_electrical_vtu( &
            'electrical-post-test.vtu', model, potential, report, error &
        )
        call require(len(error) > 0, 'reject unknown electrical sample cell')
        call check_electrical_array('CellData','joule_heating', &
            [15d0,40d0,0d0])
        report%cell_ids(1) = 101_int64
        report%weights(1) = 0d0
        call write_electrical_vtu( &
            'electrical-post-test.vtu', model, potential, report, error &
        )
        call require(len(error) > 0, 'reject nonpositive electrical weight')
        report%weights(1) = 1d0
        report%electric_field(1,1) = ieee_value(0d0,ieee_quiet_nan)
        call write_electrical_vtu( &
            'electrical-post-test.vtu', model, potential, report, error &
        )
        call require(len(error) > 0, 'reject nonfinite electrical sample')
        deallocate(report%joule_heating)
        call write_electrical_vtu( &
            'electrical-post-test.vtu', model, potential, report, error &
        )
        call require(len(error) > 0, 'reject incomplete electrical report')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine check_electrical_array(section, name, expected)
        !! Compare a named VTU array in file order; stop on mismatch.
        character(*), intent(in) :: section
            !! PointData or CellData XML section.
        character(*), intent(in) :: name
            !! Array name.
        real(real64), intent(in), dimension(:) :: expected
            !! Expected scalar entries, including flattened vector components.
        character(1024) :: line
        integer :: u, status, i
        real(real64) :: value
        logical :: inside, found

        open(newunit=u,file='electrical-post-test.vtu', &
            status='old',iostat=status)
        call require(status == 0, 'open electrical output')
        inside = .false.
        found = .false.
        do
            read(u,'(a)',iostat=status) line
            if (status /= 0) exit
            if (index(line,'<'//section//'>') /= 0) inside = .true.
            if (index(line,'</'//section//'>') /= 0) inside = .false.
            if (inside .and. index(line,'Name="'//name//'"') /= 0) then
                found = .true.
                exit
            end if
        end do
        call require(found, 'find electrical output array '//name)
        do i = 1, size(expected)
            read(u,*,iostat=status) value
            call require(status == 0, 'read electrical output array '//name)
            call require(abs(value-expected(i)) < 1d-12, &
                'compare electrical output array '//name)
        end do
        read(u,'(a)',iostat=status) line
        call require(status == 0 .and. index(line,'</DataArray>') /= 0, &
            'electrical output array length '//name)
        close(u)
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
