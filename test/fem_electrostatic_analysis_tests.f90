! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program fem_electrostatic_analysis_tests
    !! Verify constrained 2D and 3D electrostatic workflows and fields.
    use iso_fortran_env, only : real64, int64
    use fem_application, only : solve_electrostatics, &
        average_quadrature_samples, write_electrostatic_vtu
    use fem_kernel, only : mesh, constraint_manager, csr_gmres_solver, &
        iterative_solver_info, cell_quadrilateral, cell_tetrahedron, cell_line
    use fem_physics, only : electrostatic_problem, &
        electrostatic_field_report, constant_diffusion_data
    implicit none

    call test_planar_solution()
    call test_spatial_solution_and_all_fixed_case()
    call test_constraint_dimension_error()
    call test_averaged_output()
contains
! ------------------------------------------------------------------------------
    subroutine test_averaged_output()
        !! Check weighted averages, validity masks, and exported field data.
        type(mesh) :: model
        type(electrostatic_field_report) :: report
        real(real64), allocatable, dimension(:,:) :: cells, nodes
        real(real64), allocatable, dimension(:) :: cell_valid, node_valid
        real(real64) :: samples(1,3)
        character(:), allocatable :: error

        call make_two_quad_mesh(model)
        model%cell_ids = [101_int64,102_int64,103_int64]
        model%cell_types = [cell_quadrilateral,cell_quadrilateral,cell_line]
        model%offsets = [1,5,9,11]
        model%connectivity = [1,2,5,4,2,3,6,5,1,2]
        report%cell_ids = [101_int64,101_int64,102_int64]
        report%weights = [1d0,1d0,6d0]
        samples(1,:) = [2d0,4d0,8d0]
        call average_quadrature_samples( &
            model, &
            report%cell_ids, &
            report%weights, &
            samples, &
            cells, &
            nodes, &
            cell_valid, &
            node_valid, &
            error &
        )
        call require(error == '', 'average samples: '//error)
        call require(all(abs(cells(1,:)-[3d0,8d0,0d0]) < 1d-12), &
            'quadrature weighted cell averages')
        call require(all(abs(nodes(1,:)-[3d0,6.75d0,8d0,3d0, &
            6.75d0,8d0]) < 1d-12), 'measure-weighted nodal averages')
        call require(all(cell_valid == [1d0,1d0,0d0]), &
            'boundary cell has invalid recovered data')
        call require(all(node_valid == 1d0), 'nodal data is valid')
        allocate(report%electric_field(3,3), &
            report%electric_displacement(3,3))
        report%electric_field = 0d0
        report%electric_field(1,:) = samples(1,:)
        report%electric_displacement = 2d0*report%electric_field
        call write_electrostatic_vtu( &
            'electrostatic-post-test.vtu', &
            model, &
            [0d0,0d0,0d0,0d0,0d0,0d0], &
            report, &
            error &
        )
        call require(error == '', 'write electrostatic output: '//error)
        call check_output_array('PointData','electric_field_x', &
            [3d0,6.75d0,8d0,3d0,6.75d0,8d0])
        call check_output_array('CellData','electric_field_magnitude', &
            [3d0,8d0,0d0])
        call check_output_array('CellData','recovered_field_valid', &
            [1d0,1d0,0d0])
        report%cell_ids(1) = 999_int64
        call write_electrostatic_vtu( &
            'electrostatic-post-test.vtu', &
            model, &
            [0d0,0d0,0d0,0d0,0d0,0d0], &
            report, &
            error &
        )
        call require(len(error) > 0, 'reject unknown sample cell')
        call check_output_array('CellData','electric_field_magnitude', &
            [3d0,8d0,0d0])
        report%cell_ids = [101_int64,101_int64,103_int64]
        call average_quadrature_samples( &
            model, &
            report%cell_ids, &
            report%weights, &
            samples, &
            cells, &
            nodes, &
            cell_valid, &
            node_valid, &
            error &
        )
        call require(len(error) > 0, 'reject mixed-dimensional averages')
        call require(.not. allocated(cells) .and. .not. allocated(nodes), &
            'failed averaging leaves outputs unallocated')
        report%cell_ids = [101_int64,101_int64,102_int64]
        report%weights(1) = 0d0
        call average_quadrature_samples( &
            model, &
            report%cell_ids, &
            report%weights, &
            samples, &
            cells, &
            nodes, &
            cell_valid, &
            node_valid, &
            error &
        )
        call require(len(error) > 0, 'reject nonpositive sample weights')
        report%weights(1) = 1d0
        ! IDs 1 and -6 collide in a seven-slot lookup; negative IDs and
        ! duplicates must still be resolved without changing error behavior.
        model%cell_ids = [1_int64,-6_int64,8_int64]
        report%cell_ids = [-6_int64,1_int64,-6_int64]
        call average_quadrature_samples( &
            model, report%cell_ids, report%weights, samples, cells, nodes, &
            cell_valid, node_valid, error &
        )
        call require(error == '', 'resolve colliding cell IDs: '//error)
        call require(all(abs(cells(1,:)-[4d0,50d0/7d0,0d0]) < 1d-12), &
            'colliding IDs preserve weighted cell averages')
        model%cell_ids(3) = 1_int64
        call average_quadrature_samples( &
            model, report%cell_ids, report%weights, samples, cells, nodes, &
            cell_valid, node_valid, error &
        )
        call require(len(error) > 0 .and. .not. allocated(cells), &
            'reject ambiguous sampled cell ID')
        report%cell_ids = [-6_int64,-6_int64,-6_int64]
        call average_quadrature_samples( &
            model, report%cell_ids, report%weights, samples, cells, nodes, &
            cell_valid, node_valid, error &
        )
        call require(error == '', 'allow unsampled duplicate cell IDs')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine check_output_array(section, name, expected)
        !! Compare one scalar array in the selected VTU data section.
        character(*), intent(in) :: section
            !! PointData or CellData XML section.
        character(*), intent(in) :: name
            !! Scalar field name.
        real(real64), intent(in), dimension(:) :: expected
            !! Expected entries in file order.
        character(1024) :: line
        integer :: u, status, i
        real(real64) :: value
        logical :: inside, found

        open(newunit=u,file='electrostatic-post-test.vtu', &
            status='old',iostat=status)
        call require(status == 0, 'open electrostatic output')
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
        call require(found, 'find output array '//name)
        do i = 1, size(expected)
            read(u,*,iostat=status) value
            call require(status == 0, 'read output array '//name)
            call require(abs(value-expected(i)) < 1d-12, &
                'compare output array '//name)
        end do
        close(u)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_planar_solution()
        !! Check a linear 2D potential and its electric field and displacement.
        type(electrostatic_problem) :: problem
        type(constraint_manager) :: constraints
        type(csr_gmres_solver) :: solver
        type(iterative_solver_info) :: info
        type(electrostatic_field_report) :: fields
        real(real64), allocatable :: potential(:)
        real(real64) :: expected(6)
        character(:), allocatable :: error

        call make_two_quad_mesh(problem%model)
        problem%field_name = 'potential'
        allocate(problem%permittivity, &
            source=constant_diffusion_data(2d0))
        allocate(problem%charge_density, &
            source=constant_diffusion_data(0d0))
        call constraints%initialize_relations(6,[1,4,3,6],[0d0,0d0,1d0, &
            1d0],[1,1,1,1,1],[integer ::],[real(real64) ::],error)
        call require(error == '', 'initialize planar constraints: '//error)
        solver%relative_tolerance = 1d-12
        call solve_electrostatics(problem,constraints,solver,0d0,potential, &
            fields,info,error)
        call require(error == '', 'solve planar electrostatics: '//error)
        expected = [0d0,0.5d0,1d0,0d0,0.5d0,1d0]
        call require(maxval(abs(potential-expected)) < 1d-11, &
            'planar potential matches the linear solution')
        call require(size(fields%weights) == 8, &
            'planar field report contains volume quadrature samples')
        call require(maxval(abs(fields%electric_field(1,:)+1d0)) < 1d-11, &
            'electric field has the negative potential gradient')
        call require(maxval(abs(fields%electric_field(2:3,:))) < 1d-11, &
            'planar electric field has no transverse components')
        call require(maxval(abs(fields%electric_displacement(1,:)+2d0)) &
            < 1d-11, 'electric displacement uses absolute permittivity')
        call require(abs(sum(fields%weights)-1d0) < 1d-12, &
            'planar quadrature weights integrate the unit-area mesh')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_spatial_solution_and_all_fixed_case()
        !! Check a 3D solve and the no-free-DOF constraint path.
        type(electrostatic_problem) :: problem
        type(constraint_manager) :: constraints
        type(csr_gmres_solver) :: solver
        type(iterative_solver_info) :: info
        type(electrostatic_field_report) :: fields
        real(real64), allocatable :: potential(:)
        character(:), allocatable :: error

        call make_unit_tetrahedron(problem%model)
        problem%field_name = 'potential'
        allocate(problem%permittivity, &
            source=constant_diffusion_data(3d0))
        allocate(problem%charge_density, &
            source=constant_diffusion_data(0d0))
        call constraints%initialize_relations(4,[1,2,3],[0d0,1d0,0d0], &
            [1,1,1,1],[integer ::], &
            [real(real64) ::],error)
        call require(error == '', 'initialize spatial constraints: '//error)
        call solve_electrostatics(problem,constraints,solver,0d0,potential, &
            fields,info,error)
        call require(error == '', 'solve spatial electrostatics: '//error)
        call require(maxval(abs(potential-[0d0,1d0,0d0,0d0])) < 1d-12, &
            'spatial potential matches the linear solution')
        call require(size(fields%weights) > 0, &
            'tetrahedral field report contains quadrature samples')
        call require(abs(sum(fields%weights)-1d0/6d0) < 1d-12, &
            'tetrahedral quadrature weights integrate the unit volume')
        call require(maxval(abs(fields%electric_field(1,:)+1d0)) < 1d-12, &
            '3D electric field is recovered')
        call require(maxval(abs(fields%electric_field(2:3,:))) < 1d-12, &
            '3D electric field has zero transverse components')
        call require(maxval(abs(fields%electric_displacement(1,:)+3d0)) &
            < 1d-12, &
            '3D electric displacement is recovered')
        call constraints%initialize_relations(4,[1,2,3,4], &
            [0d0,1d0,0d0,0d0],[1,1,1,1,1],[integer ::], &
            [real(real64) ::],error)
        call require(error == '', 'initialize fully prescribed constraints')
        call solve_electrostatics(problem,constraints,solver,0d0,potential, &
            fields,info,error)
        call require(error == '', 'expand fully prescribed solution: '//error)
        call require(maxval(abs(potential-[0d0,1d0,0d0,0d0])) < 1d-12, &
            'fully prescribed solution is expanded without a linear solve')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_constraint_dimension_error()
        !! Reject constraints that do not match the assembled system.
        type(electrostatic_problem) :: problem
        type(constraint_manager) :: constraints
        type(csr_gmres_solver) :: solver
        type(iterative_solver_info) :: info
        type(electrostatic_field_report) :: fields
        real(real64), allocatable :: potential(:)
        character(:), allocatable :: error

        call make_two_quad_mesh(problem%model)
        problem%field_name = 'potential'
        allocate(problem%permittivity, &
            source=constant_diffusion_data(1d0))
        allocate(problem%charge_density, &
            source=constant_diffusion_data(0d0))
        call constraints%initialize_relations(5,[1],[0d0],[1,1], &
            [integer ::],[real(real64) ::],error)
        call require(error == '', &
            'initialize invalid-size constraints: '//error)
        call solve_electrostatics(problem,constraints,solver,0d0,potential, &
            fields,info,error)
        call require(index(error,'dimensions') > 0 .and. &
            .not. allocated(potential) .and. &
            .not. allocated(fields%weights), &
            'dimension failure leaves electrostatic outputs unallocated')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine make_two_quad_mesh(model)
        !! Create a two-element unit-square mesh with a middle node column.
        type(mesh), intent(out) :: model
            !! Initialized mesh on return.

        model%coordinates = reshape([0d0,0d0,0d0, 0.5d0,0d0,0d0, &
            1d0,0d0,0d0, 0d0,1d0,0d0, 0.5d0,1d0,0d0, 1d0,1d0,0d0], &
            [3,6])
        model%node_ids = [1_int64,2_int64,3_int64,4_int64,5_int64,6_int64]
        model%cell_ids = [101_int64,102_int64]
        model%cell_types = [cell_quadrilateral,cell_quadrilateral]
        model%offsets = [1,5,9]
        model%connectivity = [1,2,5,4,2,3,6,5]
    end subroutine
! ------------------------------------------------------------------------------
    subroutine make_unit_tetrahedron(model)
        !! Create a positively oriented unit tetrahedron.
        type(mesh), intent(out) :: model
            !! Initialized mesh on return.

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
