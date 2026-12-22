! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program fem_mesh_io_tests
    !! Verify mesh reading and field output.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use fem_kernel, only : mesh, nodal_field, nodal_vector_field, &
        cell_field, cell_vector_field, mesh_reader, mesh_writer, &
        gmsh_reader, vtu_writer, csv_writer, cell_triangle, cell_tetrahedron, &
        cell_triangle6, cell_tetrahedron10, cell_wedge, cell_line3, &
        cell_quadrilateral8, cell_quadrilateral9, cell_hexahedron20, &
        collect_physical_group, vtu_scalar_metadata, write_pvd_collection
    implicit none
    type(mesh) :: data, invalid
    type(nodal_field) :: fields(1)
    class(mesh_reader), allocatable :: reader
    class(mesh_writer), allocatable :: writer
    character(:), allocatable :: error
    integer(int64), allocatable :: group_cells(:), group_nodes(:)
    character(1024) :: fixture, line
    integer :: unit, ios, rows, values_seen, node_id
    real(real64) :: x, y, z, value
    logical :: found

    call get_command_argument(1, fixture)
    allocate(gmsh_reader :: reader)
    call reader%read(trim(fixture), data, error)
    call require(error == '', 'read mixed mesh: ' // error)
    call require(all(data%node_ids == &
        [30_int64, 10_int64, 90_int64, 40_int64]), &
        'preserve noncontiguous node tags')
    call require(all(data%cell_ids == [7_int64, 11_int64]), &
        'preserve cell tags')
    call require(all(data%cell_types == [cell_triangle, cell_tetrahedron]), &
        'mixed 2D and 3D cell types')
    call require(all(data%offsets == [1, 4, 8]), 'cell offsets')
    call require(all(data%connectivity == [1, 2, 3, 1, 2, 3, 4]), &
        'map node tags to indices')
    call require(data%coordinates(3,4) == 1.0d0, 'node coordinates')

    fields(1)%name = 'a&"<,b'
    fields(1)%values = [1.0d0, 2.0d0, 3.0d0, 4.0d0]
    allocate(vtu_writer :: writer)
    call writer%write('mesh-test.vtu', data, error, fields)
    call require(error == '', 'write VTU: ' // error)
    open(newunit=unit, file='mesh-test.vtu', status='old', iostat=ios)
    call require(ios == 0, 'open VTU output')
    found = .false.
    values_seen = 0
    do
        read(unit, '(a)', iostat=ios) line
        if (ios /= 0) exit
        if (index(line, 'Name="a&amp;&quot;&lt;,b"') /= 0) found = .true.
        if (trim(adjustl(line)) == '1.0000000000000000E+000') &
            values_seen = values_seen + 1
    end do
    close(unit)
    call require(found, 'escape VTU field name')
    call require(values_seen >= 1, 'write VTU numeric data')
    deallocate(writer)
    call test_vector_output(data)
    call test_cell_output(data)
    call test_collection()

    allocate(csv_writer :: writer)
    call writer%write('mesh-test.csv', data, error, fields)
    call require(error == '', 'write CSV: ' // error)
    open(newunit=unit, file='mesh-test.csv', status='old', iostat=ios)
    call require(ios == 0, 'open CSV output')
    read(unit, '(a)', iostat=ios) line
    call require(ios == 0 .and. trim(line) == &
        'node_id,x,y,z,"a&""<,b"', 'quote CSV field name')
    rows = 0
    do
        read(unit, '(a)', iostat=ios) line
        if (ios /= 0) exit
        rows = rows + 1
        if (rows == 1) then
            read(line, *, iostat=ios) node_id, x, y, z, value
            call require(ios == 0, 'parse CSV numeric row')
            call require(node_id == 30 .and. x == 0.0d0 .and. y == 0.0d0 &
                .and. z == 0.0d0 .and. value == 1.0d0, &
                'CSV node coordinates and field value')
        end if
    end do
    close(unit)
    call require(rows == 4, 'CSV node row count')

    fields(1)%values = [1.0d0]
    call writer%write('invalid.csv', data, error, fields)
    call require(len(error) > 0, 'reject wrong field length')
    invalid = data
    invalid%connectivity(1) = 5
    call writer%write('invalid.csv', invalid, error)
    call require(len(error) > 0, 'reject out-of-range connectivity')

    call write_bad_mesh('bad-node.msh', 2, 999)
    call reader%read('bad-node.msh', invalid, error)
    call require(len(error) > 0, 'reject unknown node tag')
    call require(.not. allocated(invalid%coordinates), &
        'failed reads must not return partial mesh')
    call write_bad_mesh('bad-type.msh', 99, 1)
    call reader%read('bad-type.msh', invalid, error)
    call require(len(error) > 0, 'reject unsupported element type')
    call reader%read('missing-mesh-file.msh', invalid, error)
    call require(len(error) > 0, 'report missing input file')

    call write_quadratic_mesh('quadratic.msh')
    call reader%read('quadratic.msh', invalid, error)
    call require(error == '', 'read higher-order mesh: ' // error)
    call require(all(invalid%cell_types == &
        [cell_triangle6, cell_tetrahedron10, cell_wedge, cell_line3, &
        cell_quadrilateral8, cell_quadrilateral9, cell_hexahedron20]), &
        'higher-order and wedge cell types')
    call require(all(invalid%offsets == [1, 7, 17, 23, 26, 34, 43, 63]), &
        'higher-order offsets')
    call require(all(invalid%connectivity == &
        [1,2,3,4,5,6, 1,2,3,4,5,6,7,8,10,9, 1,3,2,4,6,5, &
        1,2,3, 1,2,3,4,5,6,7,8, 1,2,3,4,5,6,7,8,9, &
        1,2,3,4,5,6,7,8,9,12,14,10,17,19,20,18,11,13,15,16]), &
        'higher-order tetrahedron, wedge and hexahedron node ordering')
    deallocate(writer)
    allocate(vtu_writer :: writer)
    call writer%write('quadratic.vtu', invalid, error)
    call require(error == '', 'write higher-order VTU: ' // error)
    call expect_vtu_array('connectivity', &
        [0,1,2,3,4,5, 0,1,2,3,4,5,6,7,9,8, 0,2,1,3,5,4, &
        0,1,2, 0,1,2,3,4,5,6,7, 0,1,2,3,4,5,6,7,8, &
        0,1,2,3,4,5,6,7,8,11,13,9,16,18,19,17,10,12,14,15])
    call expect_vtu_array('offsets', [6, 16, 22, 25, 33, 42, 62])
    call expect_vtu_array('types', [22, 24, 13, 21, 23, 28, 25])

    call collect_physical_group(data, 1, group_cells, group_nodes, error, &
        tag=1_int64)
    call require(len(error) > 0, 'missing metadata is an error')
    call get_command_argument(2, fixture)
    call reader%read(trim(fixture), invalid, error)
    call require(error == '', 'read physical groups: ' // error)
    call collect_physical_group(invalid, 1, group_cells, group_nodes, error, &
        name='boundary')
    call require(error == '', 'select named physical group: ' // error)
    call require(all(group_cells == [101_int64, 102_int64]), &
        'named group cell IDs')
    call require(all(group_nodes == [10_int64, 20_int64, 30_int64]), &
        'group node IDs are deduplicated and retain mesh order')
    call collect_physical_group(invalid, 1, group_cells, group_nodes, error, &
        tag=2_int64)
    call require(error == '', 'select unnamed group: ' // error)
    call require(size(group_cells) == 1 .and. group_cells(1) == 101_int64, &
        'overlapping group membership')
    call collect_physical_group(invalid, 2, group_cells, group_nodes, error, &
        name='domain')
    call require(error == '', 'select surface group: ' // error)
    call require(size(group_cells) == 1 .and. group_cells(1) == 103_int64, &
        'surface group contains triangle')
    call collect_physical_group(invalid, 1, group_cells, group_nodes, error, &
        name='unused')
    call require(error == '', 'select empty group: ' // error)
    call require(size(group_cells) == 0 .and. size(group_nodes) == 0, &
        'empty group has empty outputs')
    call collect_physical_group(invalid, 1, group_cells, group_nodes, error, &
        name='duplicate')
    call require(len(error) > 0, 'duplicate names are ambiguous')
    call require(.not. allocated(group_cells) .and. &
        .not. allocated(group_nodes), 'failed selection has no outputs')
    call collect_physical_group(invalid, 2, group_cells, group_nodes, error, &
        tag=1_int64)
    call require(len(error) > 0, 'group lookup uses dimension')
    call collect_physical_group(invalid, 1, group_cells, group_nodes, error, &
        tag=1_int64, name='boundary')
    call require(len(error) > 0, 'reject multiple selectors')
    call collect_physical_group(invalid, 1, group_cells, group_nodes, error)
    call require(len(error) > 0, 'reject absent selector')
    call collect_physical_group(invalid, 1, group_cells, group_nodes, error, &
        tag=0_int64)
    call require(len(error) > 0, 'reject invalid group tag')
    data = invalid
    data%physical_groups(1)%cell_indices = [size(data%cell_ids)+1]
    call collect_physical_group(data, 1, group_cells, group_nodes, error, &
        name='boundary')
    call require(len(error) > 0, 'reject invalid group cell indices')
    call get_command_argument(3, fixture)
    call reader%read(trim(fixture), invalid, error)
    call require(len(error) > 0, 'reject repeated entity physical tags')
    call require(.not. allocated(invalid%coordinates), &
        'malformed metadata does not return a partial mesh')
    call get_command_argument(4, fixture)
    call reader%read(trim(fixture), invalid, error)
    call require(len(error) > 0, 'reject groups with unknown membership')
    call get_command_argument(5, fixture)
    call reader%read(trim(fixture), invalid, error)
    call require(len(error) > 0, 'reject elements with unknown entities')
contains
    subroutine test_cell_output(model)
        !! Check cell data and reject invalid cell fields before writing.
        type(mesh), intent(in) :: model
            !! Test mesh with two cells.
        type(vtu_writer) :: vtk
        type(cell_field) :: scalar(1)
        type(cell_vector_field) :: vector(1)
        character(:), allocatable :: message
        character(1024) :: text
        integer :: u, status
        logical :: in_cell_data, saw_scalar, saw_vector

        scalar(1)%name = 'cell&scalar'
        scalar(1)%values = [10d0,20d0]
        vector(1)%name = 'cell_vector'
        vector(1)%values = reshape([3d0,4d0, 5d0,12d0],[2,2])
        call vtk%write_with_vectors( &
            'vectors-test.vtu', &
            model, &
            message, &
            cell_fields=scalar, &
            cell_vectors=vector &
        )
        call require(message == '', 'write cell data: '//message)
        call expect_real_array('cell&amp;scalar',[10d0,20d0],.false.)
        call expect_real_array( &
            'cell_vector', &
            [3d0,4d0,0d0,5d0,12d0,0d0], &
            .true. &
        )
        call expect_real_array('cell_vector_x',[3d0,5d0],.false.)
        call expect_real_array('cell_vector_y',[4d0,12d0],.false.)
        call expect_real_array('cell_vector_z',[0d0,0d0],.false.)
        call expect_real_array('cell_vector_magnitude',[5d0,13d0],.false.)
        open(newunit=u,file='vectors-test.vtu',status='old',iostat=status)
        call require(status == 0, 'open cell VTU')
        in_cell_data = .false.
        saw_scalar = .false.
        saw_vector = .false.
        do
            read(u,'(a)',iostat=status) text
            if (status /= 0) exit
            if (index(text,'<CellData>') /= 0) in_cell_data = .true.
            if (index(text,'</CellData>') /= 0) in_cell_data = .false.
            if (in_cell_data .and. index(text,'Name="cell&amp;scalar"') /= 0) &
                saw_scalar = .true.
            if (in_cell_data .and. index(text,'Name="cell_vector"') /= 0) &
                saw_vector = .true.
        end do
        close(u)
        call require(saw_scalar .and. saw_vector, 'arrays belong to CellData')
        scalar(1)%name = 'cell_vector_magnitude'
        call vtk%write_with_vectors( &
            'vectors-test.vtu', &
            model, &
            message, &
            cell_fields=scalar, &
            cell_vectors=vector &
        )
        call require(len(message) > 0, 'reject cell field name collision')
        call expect_real_array('cell_vector_magnitude',[5d0,13d0],.false.)
        vector(1)%values = reshape([1d200,1d200,1d-200,1d-200],[2,2])
        call vtk%write_with_vectors( &
            'vectors-test.vtu', model, message, cell_vectors=vector &
        )
        call require(message == '', 'write extreme cell magnitudes: '//message)
        call expect_real_array('cell_vector_magnitude', &
            [sqrt(2d0)*1d200,sqrt(2d0)*1d-200],.false.)
        vector(1)%values(:,1) = [huge(1d0),huge(1d0)]
        call vtk%write_with_vectors( &
            'vectors-test.vtu', model, message, cell_vectors=vector &
        )
        call require(len(message) > 0, 'reject unrepresentable cell magnitude')
        call expect_real_array('cell_vector_magnitude', &
            [sqrt(2d0)*1d200,sqrt(2d0)*1d-200],.false.)
        scalar(1)%name = 'cell_scalar'
        scalar(1)%values(1) = ieee_value(0d0,ieee_quiet_nan)
        call vtk%write_with_vectors( &
            'vectors-test.vtu', &
            model, &
            message, &
            cell_fields=scalar &
        )
        call require(len(message) > 0, 'reject nonfinite cell data')
        vector(1)%values = reshape([1d0,2d0],[2,1])
        call vtk%write_with_vectors( &
            'vectors-test.vtu', &
            model, &
            message, &
            cell_vectors=vector &
        )
        call require(len(message) > 0, 'reject wrong cell vector count')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_vector_output(model)
        !! Check multiple vector fields, generated scalars, and validation.
        type(mesh), intent(in) :: model
            !! Four-node test mesh.
        type(vtu_writer) :: vtk
        type(nodal_vector_field) :: vectors(2)
        type(nodal_field) :: scalar(1)
        type(vtu_scalar_metadata) :: metadata(2)
        character(:), allocatable :: message

        scalar(1)%name = 'temperature'
        scalar(1)%values = [10d0,20d0,30d0,40d0]
        vectors(1)%name = 'mode&one'
        vectors(1)%values = reshape([3d0,4d0, 0d0,0d0, &
            -5d0,12d0, 8d0,-6d0],[2,4])
        vectors(2)%name = 'mode2'
        vectors(2)%values = reshape([1d0,2d0,2d0, 0d0,0d0,0d0, &
            2d0,3d0,6d0, -2d0,-3d0,-6d0],[3,4])
        metadata(1)%name = 'frequency_mode1_Hz'
        metadata(1)%value = 12.5d0
        metadata(2)%name = 'frequency_mode2_Hz'
        metadata(2)%value = 25d0
        call vtk%write_with_vectors('vectors-test.vtu',model,message, &
            scalar,vectors,metadata)
        call require(message == '', 'write vector VTU: '//message)
        call expect_real_array('mode&amp;one',[3d0,4d0,0d0,0d0,0d0,0d0, &
            -5d0,12d0,0d0,8d0,-6d0,0d0],.true.)
        call expect_real_array('mode&amp;one_x',[3d0,0d0,-5d0,8d0],.false.)
        call expect_real_array('mode&amp;one_y',[4d0,0d0,12d0,-6d0],.false.)
        call expect_real_array('mode&amp;one_z',[0d0,0d0,0d0,0d0],.false.)
        call expect_real_array('mode&amp;one_magnitude',[5d0,0d0,13d0,10d0],.false.)
        call expect_real_array('mode2',[1d0,2d0,2d0,0d0,0d0,0d0, &
            2d0,3d0,6d0,-2d0,-3d0,-6d0],.true.)
        call expect_real_array('mode2_magnitude',[3d0,0d0,7d0,7d0],.false.)
        call expect_real_array('frequency_mode1_Hz',[12.5d0],.false.)
        metadata(2)%name = metadata(1)%name
        call vtk%write_with_vectors('vectors-test.vtu',model,message, &
            scalar,vectors,metadata)
        call require(len(message) > 0, 'reject duplicate metadata names')
        metadata(2)%name = 'frequency_mode2_Hz'
        metadata(2)%value = ieee_value(0d0,ieee_quiet_nan)
        call vtk%write_with_vectors('vectors-test.vtu',model,message, &
            scalar,vectors,metadata)
        call require(len(message) > 0, 'reject nonfinite metadata')
        call expect_real_array('frequency_mode1_Hz',[12.5d0],.false.)
        scalar(1)%name = 'mode&one_magnitude'
        call vtk%write_with_vectors('vectors-test.vtu',model,message,scalar,vectors)
        call require(len(message) > 0, 'reject generated scalar name collision')
        call expect_real_array('mode&amp;one_magnitude',[5d0,0d0,13d0,10d0],.false.)
        vectors(2)%name = 'mode&one_x'
        call vtk%write_with_vectors('vectors-test.vtu',model,message,vectors=vectors)
        call require(len(message) > 0, 'reject generated vector name collision')
        vectors(2)%name = 'mode2'
        vectors(2)%values(1,1) = ieee_value(0d0,ieee_quiet_nan)
        call vtk%write_with_vectors('vectors-test.vtu',model,message,vectors=vectors)
        call require(len(message) > 0, 'reject nonfinite vector')
        vectors(2)%values = reshape([real(real64) :: 1d0,2d0,3d0],[1,3])
        call vtk%write_with_vectors('vectors-test.vtu',model,message,vectors=vectors)
        call require(len(message) > 0, 'reject invalid vector shape')
        vectors(2)%values = spread([0d0,0d0,0d0],2,4)
        vectors(2)%values(:,1) = [1d200,1d200,0d0]
        vectors(2)%values(:,2) = [1d-200,1d-200,0d0]
        call vtk%write_with_vectors('vectors-test.vtu',model,message,vectors=vectors)
        call require(message == '', 'write extreme magnitudes: '//message)
        call expect_real_array('mode2_magnitude', &
            [sqrt(2d0)*1d200,sqrt(2d0)*1d-200,0d0,0d0],.false.)
        vectors(2)%values(:,1) = [huge(1d0),huge(1d0),0d0]
        call vtk%write_with_vectors('vectors-test.vtu',model,message,vectors=vectors)
        call require(len(message) > 0, 'reject unrepresentable nodal magnitude')
        call expect_real_array('mode2_magnitude', &
            [sqrt(2d0)*1d200,sqrt(2d0)*1d-200,0d0,0d0],.false.)
        vectors(2)%values = reshape([1d0,2d0,2d0,0d0,0d0,0d0, &
            2d0,3d0,6d0,-2d0,-3d0,-6d0],[3,4])
        scalar(1)%name = 'temperature'
        metadata(2)%value = 25d0
        call vtk%write_with_vectors('vectors-test.vtu',model,message,scalar,vectors,metadata)
        call require(message == '', 'restore vector output: '//message)
    end subroutine

    subroutine expect_real_array(name, expected, is_vector)
        !! Read and compare a named VTU point-data array.
        character(*), intent(in) :: name
            !! XML-escaped array name.
        real(real64), intent(in) :: expected(:)
            !! Expected numeric entries in file order.
        logical, intent(in) :: is_vector
            !! True when the array must have three components.
        character(1024) :: text
        integer :: u, status, i
        real(real64) :: actual
        logical :: exists

        open(newunit=u,file='vectors-test.vtu',status='old',iostat=status)
        call require(status == 0, 'open vector VTU')
        exists = .false.
        do
            read(u,'(a)',iostat=status) text
            if (status /= 0) exit
            if (index(text,'Name="'//name//'"') == 0) cycle
            exists = .true.
            if (is_vector) call require(index(text,'NumberOfComponents="3"') /= 0, &
                'VTU vector has three components')
            do i = 1, size(expected)
                read(u,*,iostat=status) actual
                call require(status == 0, 'read vector array entry')
                if (expected(i) == 0d0) then
                    call require(actual == 0d0, 'vector array value: '//name)
                else
                    call require(abs(actual/expected(i)-1d0) <= 1d-12, &
                        'vector array value: '//name)
                end if
            end do
            read(u,'(a)',iostat=status) text
            call require(status == 0 .and. trim(text) == '</DataArray>', &
                'vector array entry count')
            exit
        end do
        close(u)
        call require(exists, 'find VTU array '//name)
    end subroutine

    subroutine test_collection()
        !! Check physical timestamps, escaped paths and validation before writing.
        character(32) :: files(2)
        character(1024) :: text
        character(:), allocatable :: message
        integer :: u, status, seen
        real(real64) :: invalid_times(2)

        files = [character(32) :: 'step & 1.vtu','step 2.vtu']
        call write_pvd_collection('series-test.pvd',[0d0,0.25d0],files,message)
        call require(message == '', 'write PVD collection: '//message)
        open(newunit=u,file='series-test.pvd',status='old',iostat=status)
        call require(status == 0, 'open PVD collection')
        seen = 0
        do
            read(u,'(a)',iostat=status) text
            if (status /= 0) exit
            if (index(text,'<DataSet ') == 0) cycle
            seen = seen+1
            if (seen == 1) call require(index(text, &
                'timestep="0.0000000000000000E+000"') /= 0 .and. &
                index(text,'file="step &amp; 1.vtu"') /= 0, 'first PVD entry')
            if (seen == 2) call require(index(text, &
                'timestep="2.5000000000000000E-001"') /= 0 .and. &
                index(text,'file="step 2.vtu"') /= 0, 'second PVD entry')
        end do
        close(u)
        call require(seen == 2, 'PVD entry count')
        call write_pvd_collection('series-test.pvd',[0d0,0d0],files,message)
        call require(len(message) > 0, 'reject repeated PVD times')
        invalid_times = [0d0,ieee_value(0d0,ieee_quiet_nan)]
        call write_pvd_collection('series-test.pvd',invalid_times,files,message)
        call require(len(message) > 0, 'reject nonfinite PVD times')
        call write_pvd_collection('series-test.pvd',[0d0],files,message)
        call require(len(message) > 0, 'reject mismatched PVD inputs')
        open(newunit=u,file='series-test.pvd',status='old',iostat=status)
        read(u,'(a)',iostat=status) text
        close(u)
        call require(status == 0 .and. index(text,'<?xml') == 1, &
            'invalid collection leaves existing file intact')
    end subroutine

    subroutine require(condition, message)
        !! Stop the test with a diagnostic when the assertion fails.
        logical, intent(in) :: condition
            !! Assertion to check.
        character(*), intent(in) :: message
            !! Failure description.
        if (.not. condition) then
            write(*, '(a)') 'FAIL: ' // message
            error stop 1
        end if
    end subroutine

    subroutine write_bad_mesh(filename, kind, node)
        !! Write a deliberately malformed Gmsh mesh for a reader test.
        character(*), intent(in) :: filename
            !! Fixture file to create or replace.
        integer, intent(in) :: kind
            !! Gmsh element type to place in the fixture.
        integer, intent(in) :: node
            !! Node identifier to place in the element connectivity.
        integer :: u
        open(newunit=u, file=filename, status='replace', action='write')
        write(u, '(a)') '$MeshFormat', '4.1 0 8', '$EndMeshFormat', &
            '$Nodes', '1 1 1 1', '0 1 0 1', '1', '0 0 0', '$EndNodes', &
            '$Elements', '1 1 1 1'
        write(u, '(a,i0,a)') '2 1 ', kind, ' 1'
        write(u, '(a,i0,a)') '1 ', node, ' 1 1'
        write(u, '(a)') '$EndElements'
        close(u)
    end subroutine

    subroutine write_quadratic_mesh(filename)
        !! Write a Gmsh fixture containing supported quadratic cell types.
        character(*), intent(in) :: filename
            !! Fixture file to create or replace.
        integer :: u, i
        open(newunit=u, file=filename, status='replace', action='write')
        write(u, '(a)') '$MeshFormat', '4.1 0 8', '$EndMeshFormat', &
            '$Nodes', '1 20 1 20', '3 1 0 20'
        do i = 1, 20
            write(u, '(i0)') i
        end do
        do i = 1, 20
            write(u, '(i0,a)') i, ' 0 0'
        end do
        write(u, '(a)') '$EndNodes', '$Elements', '7 7 1 7', &
            '2 1 9 1', '1 1 2 3 4 5 6', &
            '3 1 11 1', '2 1 2 3 4 5 6 7 8 9 10', &
            '3 1 6 1', '3 1 2 3 4 5 6', &
            '1 1 8 1', '4 1 2 3', &
            '2 1 16 1', '5 1 2 3 4 5 6 7 8', &
            '2 1 10 1', '6 1 2 3 4 5 6 7 8 9', &
            '3 1 17 1', &
            '7 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20', &
            '$EndElements'
        close(u)
    end subroutine

    subroutine expect_vtu_array(name, expected)
        !! Compare a named integer VTU data array with expected values.
        character(*), intent(in) :: name
            !! VTU data array name.
        integer, intent(in), dimension(:) :: expected
            !! Expected integer values in file order.
        character(1024) :: text
        integer :: u, stat, i, actual
        logical :: located
        open(newunit=u, file='quadratic.vtu', status='old')
        located = .false.
        do
            read(u, '(a)', iostat=stat) text
            if (stat /= 0) exit
            if (index(text, 'Name="' // name // '"') > 0) then
                located = .true.
                exit
            end if
        end do
        call require(located, 'locate VTU ' // name)
        do i = 1, size(expected)
            read(u, *, iostat=stat) actual
            call require(stat == 0, 'read VTU ' // name)
            call require(actual == expected(i), 'VTU ' // name // ' value')
        end do
        read(u, '(a)', iostat=stat) text
        call require(stat == 0, 'read VTU array end')
        call require(trim(text) == '</DataArray>', 'VTU array length')
        close(u)
    end subroutine
end program
