! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_structural_post
    !! ParaView output for nodal structural states and modes.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use fem_mesh, only : mesh, nodal_field, nodal_vector_field, cell_field, &
        cell_vector_field, cell_line
    use fem_vtu, only : vtu_writer, vtu_scalar_metadata
    use fem_beam, only : beam_end_report
    use fem_structural_fields, only : structural_field_report
    use fem_post_processing, only : average_quadrature_samples
    use fem_modal_participation, only : modal_participation_report, &
        validate_modal_participation
    use fem_frequency_response, only : frequency_response_report, &
        validate_frequency_response
    implicit none
    private
    public :: write_structural_vtu
    public :: write_structural_modes_vtu
    public :: write_modal_participation_csv
    public :: write_frequency_response_csv
    public :: write_beam_vtu
    public :: write_structural_fields_vtu
    public :: compute_structural_measures
contains
! ------------------------------------------------------------------------------
    subroutine write_structural_fields_vtu(filename, model, state, dofs, &
        report, error)
        !! Write averaged stress, strain, invariants, and nodal displacement.
        !! Principal values and von Mises are evaluated after tensor averaging.
        character(*), intent(in) :: filename
            !! VTU output path; existing files are replaced when opened.
        type(mesh), intent(in) :: model
            !! Mesh corresponding to the state and report.
        real(real64), intent(in), dimension(:) :: state
            !! Interleaved nodal state.
        integer, intent(in) :: dofs
            !! Two or three translations, or three translations and rotations.
        type(structural_field_report), intent(in) :: report
            !! Global stress and engineering strain quadrature samples.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        character(32), parameter :: names(19) = [character(32) :: &
            'stress_xx', 'stress_yy', 'stress_zz', 'stress_xy', &
            'stress_yz', 'stress_xz', 'strain_xx', 'strain_yy', &
            'strain_zz', 'strain_gamma_xy', 'strain_gamma_yz', &
            'strain_gamma_xz', 'stress_principal_1', 'stress_principal_2', &
            'stress_principal_3', 'strain_principal_1', &
            'strain_principal_2', 'strain_principal_3', 'stress_von_mises']
        type(vtu_writer) :: writer
        type(nodal_vector_field), allocatable, dimension(:) :: vectors
        type(nodal_field) :: fields(20)
        type(cell_field) :: cell_fields(20)
        real(real64), allocatable, dimension(:,:) :: samples, cells, nodes
        real(real64), allocatable, dimension(:,:) :: cell_values, node_values
        real(real64), allocatable, dimension(:) :: cell_valid, node_valid
        integer :: n, i

        call state_vectors( &
            model, &
            state, &
            dofs, &
            'displacement', &
            'rotation', &
            vectors, &
            error &
        )
        if (len(error) /= 0) return
        if (.not. allocated(report%cell_ids) .or. &
            .not. allocated(report%weights) .or. &
            .not. allocated(report%stress) .or. &
            .not. allocated(report%strain)) then
            error = 'Structural report arrays must be allocated'
            return
        end if
        n = size(report%weights)
        if (any(shape(report%stress) /= [6,n]) .or. &
            any(shape(report%strain) /= [6,n])) then
            error = 'Structural report field dimensions are inconsistent'
            return
        end if
        allocate(samples(12,n))
        samples(:6,:) = report%stress
        samples(7:,:) = report%strain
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
        if (len(error) /= 0) return
        call compute_structural_measures(cells,cell_values,error)
        if (len(error) /= 0) return
        call compute_structural_measures(nodes,node_values,error)
        if (len(error) /= 0) return
        do i = 1, 19
            fields(i)%name = trim(names(i))
            fields(i)%values = node_values(i,:)
            cell_fields(i)%name = trim(names(i))
            cell_fields(i)%values = cell_values(i,:)
        end do
        fields(20)%name = 'recovered_field_valid'
        fields(20)%values = node_valid
        cell_fields(20)%name = 'recovered_field_valid'
        cell_fields(20)%values = cell_valid
        call writer%write_with_vectors( &
            filename, &
            model, &
            error, &
            fields=fields, &
            vectors=vectors, &
            cell_fields=cell_fields &
        )
    end subroutine
! ------------------------------------------------------------------------------
    subroutine compute_structural_measures(tensors, values, error)
        !! Calculate principal values and von Mises at each supplied location.
        !! Values remain unallocated on failure.
        real(real64), intent(in), dimension(:,:) :: tensors
            !! Six stress and six engineering-strain components by location.
        real(real64), allocatable, intent(out), dimension(:,:) :: values
            !! Rows 1:12 are input; 13:15 and 16:18 are descending principal
            !! stresses and strains; row 19 is von Mises stress.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), allocatable, dimension(:,:) :: result
        real(real64) :: stress(6), strain(6), scale, von
        integer :: i

        error = ''
        if (size(tensors,1) /= 12 .or. &
            .not. all(ieee_is_finite(tensors))) then
            error = 'Structural tensors must have twelve finite components'
            return
        end if
        allocate(result(19,size(tensors,2)))
        result(:12,:) = tensors
        do i = 1, size(tensors,2)
            stress = tensors(:6,i)
            strain = tensors(7:12,i)
            strain(4:6) = strain(4:6)/2d0
            call principal_values(stress,result(13:15,i))
            call principal_values(strain,result(16:18,i))
            scale = maxval(abs(stress))
            von = 0d0
            if (scale > 0d0) then
                stress = stress/scale
                von = scale*sqrt(0.5d0*((stress(1)-stress(2))**2 + &
                    (stress(2)-stress(3))**2 + (stress(3)-stress(1))**2) + &
                    3d0*sum(stress(4:6)**2))
            end if
            result(19,i) = von
        end do
        if (.not. all(ieee_is_finite(result))) then
            error = 'Structural invariant is not representable'
            return
        end if
        call move_alloc(result,values)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine principal_values(components, values)
        !! Compute descending eigenvalues of a symmetric Cartesian tensor.
        real(real64), intent(in) :: components(6)
            !! Tensor components [xx, yy, zz, xy, yz, xz].
        real(real64), intent(out) :: values(3)
            !! Eigenvalues in descending order.
        real(real64) :: matrix(3,3), scale, mean, spread, determinant, angle
        real(real64) :: temp
        integer :: i, j

        scale = maxval(abs(components))
        values = 0d0
        if (scale == 0d0) return
        matrix(1,:) = components([1,4,6])/scale
        matrix(2,:) = components([4,2,5])/scale
        matrix(3,:) = components([6,5,3])/scale
        mean = (matrix(1,1)+matrix(2,2)+matrix(3,3))/3d0
        do i = 1, 3
            matrix(i,i) = matrix(i,i)-mean
        end do
        spread = sqrt(sum(matrix*matrix)/6d0)
        if (spread == 0d0) then
            values = mean*scale
            return
        end if
        matrix = matrix/spread
        determinant = matrix(1,1)*(matrix(2,2)*matrix(3,3)- &
            matrix(2,3)*matrix(3,2)) - &
            matrix(1,2)*(matrix(2,1)*matrix(3,3)- &
            matrix(2,3)*matrix(3,1)) + &
            matrix(1,3)*(matrix(2,1)*matrix(3,2)- &
            matrix(2,2)*matrix(3,1))
        angle = acos(max(-1d0,min(1d0,determinant/2d0)))/3d0
        values(1) = mean+2d0*spread*cos(angle)
        values(3) = mean+2d0*spread*cos(angle+2d0*acos(-1d0)/3d0)
        values(2) = 3d0*mean-values(1)-values(3)
        values = values*scale
        do i = 1, 2
            do j = i+1, 3
                if (values(j) > values(i)) then
                    temp = values(i)
                    values(i) = values(j)
                    values(j) = temp
                end if
            end do
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine write_beam_vtu(filename, model, state, report, error)
        !! Write beam end results and length-weighted averages, or report error.
        character(*), intent(in) :: filename
            !! VTU output path; existing files are replaced when opened.
        type(mesh), intent(in) :: model
            !! Beam mesh used to obtain the report.
        real(real64), intent(in), dimension(:) :: state
            !! Six nodal translations and rotations in mesh node order.
        type(beam_end_report), intent(in) :: report
            !! Local end quantities and axes returned by beam recovery.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        character(24), parameter :: action_names(6) = [character(24) :: &
            'beam_local_axial', 'beam_local_shear_y', 'beam_local_shear_z', &
            'beam_local_torsion', 'beam_local_moment_y', 'beam_local_moment_z']
        character(24), parameter :: strain_names(6) = [character(24) :: &
            'beam_axial_strain', 'beam_shear_strain_y', &
            'beam_shear_strain_z', 'beam_twist', 'beam_curvature_y', &
            'beam_curvature_z']
        character(32) :: suffix
        type(vtu_writer) :: writer
        type(nodal_vector_field), allocatable, dimension(:) :: state_fields
        type(nodal_vector_field) :: vectors(6)
        type(cell_vector_field) :: cell_vectors(4)
        type(nodal_field) :: fields(2)
        type(cell_field) :: cell_fields(26)
        integer(int64), allocatable, dimension(:) :: ids
        real(real64), allocatable, dimension(:,:) :: samples, cells, nodes
        real(real64), allocatable, dimension(:) :: weights, cell_valid
        real(real64), allocatable, dimension(:) :: node_valid
        real(real64) :: length, axes(3,3), shear(3)
        integer :: ncell, n, i, j, k, p, first, node1, node2

        call state_vectors( &
            model, &
            state, &
            6, &
            'displacement', &
            'rotation', &
            state_fields, &
            error &
        )
        if (len(error) /= 0) return
        if (.not. allocated(report%actions) .or. &
            .not. allocated(report%strains) .or. &
            .not. allocated(report%axes) .or. &
            .not. allocated(report%valid)) then
            error = 'Beam report arrays must be allocated'
            return
        end if
        ncell = size(model%cell_ids)
        if (size(report%valid) /= ncell .or. &
            any(shape(report%actions) /= [6,2,ncell]) .or. &
            any(shape(report%strains) /= [6,2,ncell]) .or. &
            any(shape(report%axes) /= [3,3,ncell])) then
            error = 'Beam report dimensions do not match the mesh'
            return
        end if
        if (any(report%valid .neqv. (model%cell_types == cell_line))) then
            error = 'Beam report validity does not match mesh cells'
            return
        end if
        if (.not. all(ieee_is_finite(report%actions)) .or. &
            .not. all(ieee_is_finite(report%strains)) .or. &
            .not. all(ieee_is_finite(report%axes))) then
            error = 'Beam report must contain finite values'
            return
        end if
        n = count(report%valid)
        if (n == 0 .or. n > huge(n)/2) then
            error = 'Beam output requires a representable nonzero cell count'
            return
        end if
        allocate(samples(13,2*n),weights(2*n),ids(2*n))
        p = 0
        do i = 1, ncell
            if (.not. report%valid(i)) cycle
            first = model%offsets(i)
            node1 = model%connectivity(first)
            node2 = model%connectivity(first+1)
            length = norm2(model%coordinates(:,node2)- &
                model%coordinates(:,node1))
            if (.not. ieee_is_finite(length) .or. length <= 0d0) then
                error = 'Beam output requires finite positive element lengths'
                return
            end if
            axes = report%axes(:,:,i)
            do j = 1, 2
                p = p+1
                ids(p) = model%cell_ids(i)
                weights(p) = length/2d0
                samples(1:3,p) = &
                    matmul(transpose(axes),report%actions(1:3,j,i))
                samples(4:6,p) = &
                    matmul(transpose(axes),report%actions(4:6,j,i))
                shear = [0d0,report%strains(2,j,i),report%strains(3,j,i)]
                samples(7:9,p) = matmul(transpose(axes),shear)
                samples(10:12,p) = &
                    matmul(transpose(axes),report%strains(4:6,j,i))
                samples(13,p) = report%strains(1,j,i)
            end do
        end do
        call average_quadrature_samples( &
            model, &
            ids, &
            weights, &
            samples, &
            cells, &
            nodes, &
            cell_valid, &
            node_valid, &
            error &
        )
        if (len(error) /= 0) return
        vectors(:2) = state_fields
        fields(1)%name = 'beam_axial_strain_average'
        fields(1)%values = nodes(13,:)
        fields(2)%name = 'beam_result_valid'
        fields(2)%values = node_valid
        cell_fields(1)%name = 'beam_axial_strain_average'
        cell_fields(1)%values = cells(13,:)
        cell_fields(2)%name = 'beam_result_valid'
        cell_fields(2)%values = cell_valid
        vectors(3)%name = 'beam_force_average'
        vectors(4)%name = 'beam_moment_average'
        vectors(5)%name = 'beam_shear_strain_average'
        vectors(6)%name = 'beam_curvature_average'
        do i = 1, 4
            vectors(i+2)%values = nodes(3*i-2:3*i,:)
            cell_vectors(i)%name = vectors(i+2)%name
            cell_vectors(i)%values = cells(3*i-2:3*i,:)
        end do
        do j = 1, 2
            write(suffix,'(a,i0)') '_end_',j
            do k = 1, 6
                p = 2+(j-1)*12+k
                cell_fields(p)%name = trim(action_names(k))//trim(suffix)
                cell_fields(p)%values = report%actions(k,j,:)
                cell_fields(p+6)%name = trim(strain_names(k))//trim(suffix)
                cell_fields(p+6)%values = report%strains(k,j,:)
            end do
        end do
        call writer%write_with_vectors( &
            filename, &
            model, &
            error, &
            fields=fields, &
            vectors=vectors, &
            cell_fields=cell_fields, &
            cell_vectors=cell_vectors &
        )
    end subroutine
! ------------------------------------------------------------------------------
    subroutine write_structural_vtu(filename, model, state, dofs, error)
        !! Write displacements and rotations or return a diagnostic.
        character(*), intent(in) :: filename
            !! Output VTU path; existing files are replaced when opened.
        type(mesh), intent(in) :: model
            !! Mesh matching the state.
        real(real64), intent(in), dimension(:) :: state
            !! Nodal state in interleaved mesh node order.
        integer, intent(in) :: dofs
            !! Two or three translations, or three translations and rotations.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(nodal_vector_field), allocatable, dimension(:) :: vectors
        type(vtu_writer) :: writer

        call state_vectors( &
            model, &
            state, &
            dofs, &
            'displacement', &
            'rotation', &
            vectors, &
            error &
        )
        if (len(error) /= 0) return
        call writer%write_with_vectors(filename,model,error,vectors=vectors)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine write_structural_modes_vtu(filename, model, modes, eigenvalues, &
        dofs, error, participation)
        !! Write mode vectors and eigenvalues; frequencies require positivity.
        character(*), intent(in) :: filename
            !! Output VTU path; existing files are replaced when opened.
        type(mesh), intent(in) :: model
            !! Mesh matching the modal DOF ordering.
        real(real64), intent(in), dimension(:,:) :: modes
            !! Full nodal mode vectors as columns.
        real(real64), intent(in), dimension(:) :: eigenvalues
            !! Modal eigenvalues in squared angular-frequency units.
        integer, intent(in) :: dofs
            !! Two or three translations, or three translations and rotations.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        type(modal_participation_report), optional, intent(in) :: participation
            !! Optional effective masses and ratios in mode order.
        type(vtu_writer) :: writer
        type(nodal_vector_field), allocatable, dimension(:) :: vectors, one
        type(vtu_scalar_metadata), allocatable, dimension(:) :: metadata
        character(32) :: number
        character(1), parameter :: directions(3) = ['x','y','z']
        integer :: i, j, nvec, m, nd, extra

        error = ''
        if (size(eigenvalues) == 0 .or. size(modes,2) /= size(eigenvalues)) then
            error = 'Mode and eigenvalue counts must match and be nonzero'
            return
        end if
        if (.not. all(ieee_is_finite(eigenvalues))) then
            error = 'Mode eigenvalues must be finite'
            return
        end if
        nd = 0
        extra = 0
        if (present(participation)) then
            call validate_modal_participation( &
                participation, size(eigenvalues), error &
            )
            if (len(error) /= 0) return
            nd = size(participation%total_mass)
            if (nd > min(dofs,3)) then
                error = 'Modal participation directions exceed translations'
                return
            end if
            extra = nd + size(eigenvalues)*(1+3*nd)
        end if
        nvec = 1
        if (dofs == 6) nvec = 2
        allocate(vectors(nvec*size(eigenvalues)))
        allocate(metadata(size(eigenvalues)+count(eigenvalues > 0d0)+extra))
        m = 0
        if (present(participation)) then
            do j = 1, nd
                m = m+1
                metadata(m)%name = 'modal_total_mass_'//directions(j)
                metadata(m)%value = participation%total_mass(j)
            end do
        end if
        do i = 1, size(eigenvalues)
            write(number,'(i0)') i
            call state_vectors( &
                model, &
                modes(:,i), &
                dofs, &
                'mode_'//trim(number)//'_displacement', &
                'mode_'//trim(number)//'_rotation', &
                one, &
                error &
            )
            if (len(error) /= 0) return
            do j = 1, nvec
                vectors((i-1)*nvec+j) = one(j)
            end do
            m = m+1
            metadata(m)%name = 'mode_'//trim(number)//'_eigenvalue'
            metadata(m)%value = eigenvalues(i)
            if (eigenvalues(i) > 0d0) then
                m = m+1
                metadata(m)%name = 'mode_'//trim(number)//'_frequency_hz'
                metadata(m)%value = sqrt(eigenvalues(i))/(2d0*acos(-1d0))
            end if
            if (present(participation)) then
                m = m+1
                metadata(m)%name = 'mode_'//trim(number)//'_generalized_mass'
                metadata(m)%value = participation%generalized_mass(i)
                do j = 1, nd
                    m = m+1
                    metadata(m)%name = 'mode_'//trim(number)// &
                        '_effective_mass_'//directions(j)
                    metadata(m)%value = participation%effective_mass(j,i)
                    m = m+1
                    metadata(m)%name = 'mode_'//trim(number)// &
                        '_mass_participation_ratio_'//directions(j)
                    metadata(m)%value = participation%ratio(j,i)
                    m = m+1
                    metadata(m)%name = 'mode_'//trim(number)// &
                        '_cumulative_mass_participation_ratio_'//directions(j)
                    metadata(m)%value = participation%cumulative_ratio(j,i)
                end do
            end if
        end do
        call writer%write_with_vectors( &
            filename, &
            model, &
            error, &
            vectors=vectors, &
            metadata=metadata &
        )
    end subroutine
! ------------------------------------------------------------------------------
    subroutine write_modal_participation_csv(filename, eigenvalues, &
        participation, error)
        !! Write one row per mode; nonpositive eigenvalues have no frequency.
        !! Existing files are replaced only after validating all input.
        character(*), intent(in) :: filename
            !! CSV output path.
        real(real64), intent(in), dimension(:) :: eigenvalues
            !! Eigenvalues in the same order as the participation report.
        type(modal_participation_report), intent(in) :: participation
            !! Directional masses and ratios in mode order.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        character(1), parameter :: directions(3) = ['x','y','z']
        character(512) :: iomsg, close_msg
        integer :: unit, ios, close_ios, i, j

        call validate_modal_participation( &
            participation, size(eigenvalues), error &
        )
        if (len(error) /= 0) return
        if (.not. all(ieee_is_finite(eigenvalues))) then
            error = 'Mode eigenvalues must be finite'
            return
        end if
        open(newunit=unit,file=filename,status='replace',action='write', &
            iostat=ios,iomsg=iomsg)
        if (ios /= 0) then
            error = 'Cannot open modal CSV file: '//trim(iomsg)
            return
        end if
        write(unit,'(a)',advance='no',iostat=ios,iomsg=iomsg) &
            'mode,eigenvalue,frequency_per_time_unit,generalized_mass'
        do j = 1, size(participation%total_mass)
            if (ios == 0) write(unit,'(a)',advance='no', &
                iostat=ios,iomsg=iomsg) ',total_mass_'//directions(j)// &
                ',effective_mass_'//directions(j)// &
                ',mass_participation_ratio_'//directions(j)// &
                ',cumulative_mass_participation_ratio_'//directions(j)
        end do
        if (ios == 0) write(unit,'(a)',iostat=ios,iomsg=iomsg) ''
        do i = 1, size(eigenvalues)
            if (ios /= 0) exit
            write(unit,'(i0,",",es24.16e3,",")',advance='no', &
                iostat=ios,iomsg=iomsg) i,eigenvalues(i)
            if (ios == 0 .and. eigenvalues(i) > 0d0) &
                write(unit,'(es24.16e3)',advance='no', &
                    iostat=ios,iomsg=iomsg) &
                    sqrt(eigenvalues(i))/(2d0*acos(-1d0))
            if (ios == 0) write(unit,'(",",es24.16e3)',advance='no', &
                iostat=ios,iomsg=iomsg) participation%generalized_mass(i)
            do j = 1, size(participation%total_mass)
                if (ios == 0) write(unit,'(4(",",es24.16e3))',advance='no', &
                    iostat=ios,iomsg=iomsg) participation%total_mass(j), &
                    participation%effective_mass(j,i), &
                    participation%ratio(j,i), &
                    participation%cumulative_ratio(j,i)
            end do
            if (ios == 0) write(unit,'(a)',iostat=ios,iomsg=iomsg) ''
        end do
        close(unit,iostat=close_ios,iomsg=close_msg)
        if (ios /= 0) then
            error = 'Cannot write modal CSV file: '//trim(iomsg)
        else if (close_ios /= 0) then
            error = 'Cannot close modal CSV file: '//trim(close_msg)
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine write_frequency_response_csv(filename, report, error)
        !! Write one row per requested DOF and frequency, or report failure.
        !! Zero-amplitude rows have an empty phase because it is undefined.
        !! The existing file is replaced only after input validation.
        character(*), intent(in) :: filename
            !! CSV output path.
        type(frequency_response_report), intent(in) :: report
            !! Validated frequency response amplitudes and phases.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        integer :: unit, ios, close_ios, i, j
        character(512) :: iomsg, close_msg

        call validate_frequency_response(report,error)
        if (len(error) /= 0) return
        open(newunit=unit,file=filename,status='replace',action='write', &
            iostat=ios,iomsg=iomsg)
        if (ios /= 0) then
            error = 'Cannot open frequency response CSV: '//trim(iomsg)
            return
        end if
        write(unit,'(a)',iostat=ios,iomsg=iomsg) &
            'frequency_cycles_per_time_unit,dof,amplitude,phase_rad'
        do j = 1, size(report%frequencies)
            if (ios /= 0) exit
            do i = 1, size(report%dofs)
                if (ios /= 0) exit
                write(unit,'(es24.16e3,",",i0,",",es24.16e3,",")', &
                    advance='no',iostat=ios,iomsg=iomsg) &
                    report%frequencies(j),report%dofs(i), &
                    report%amplitude(i,j)
                if (ios == 0 .and. report%phase_valid(i,j)) &
                    write(unit,'(es24.16e3)',advance='no', &
                        iostat=ios,iomsg=iomsg) report%phase(i,j)
                if (ios == 0) write(unit,'(a)',iostat=ios,iomsg=iomsg) ''
            end do
        end do
        close(unit,iostat=close_ios,iomsg=close_msg)
        if (ios /= 0) then
            error = 'Cannot write frequency response CSV: '//trim(iomsg)
        else if (close_ios /= 0) then
            error = 'Cannot close frequency response CSV: '//trim(close_msg)
        end if
    end subroutine
! ------------------------------------------------------------------------------
    subroutine state_vectors(model, state, dofs, displacement_name, &
        rotation_name, vectors, error)
        !! Convert supported nodal DOF orderings into vectors, or report error.
        type(mesh), intent(in) :: model
            !! Mesh matching the state.
        real(real64), intent(in), dimension(:) :: state
            !! Interleaved nodal state.
        integer, intent(in) :: dofs
            !! DOFs per node: 2, 3, or 6.
        character(*), intent(in) :: displacement_name
            !! Name of the translational vector.
        character(*), intent(in) :: rotation_name
            !! Name of the rotational vector when dofs is six.
        type(nodal_vector_field), allocatable, intent(out), dimension(:) :: &
            vectors
            !! Output vectors, unallocated on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        integer :: n, i, j, components

        call model%validate(error)
        if (len(error) /= 0) return
        if (dofs /= 2 .and. dofs /= 3 .and. dofs /= 6) then
            error = 'Structural DOFs per node must be 2, 3, or 6'
            return
        end if
        n = size(model%node_ids)
        if (int(size(state),int64) /= int(n,int64)*int(dofs,int64) .or. &
            .not. all(ieee_is_finite(state))) then
            error = 'Structural state must be finite and match mesh DOFs'
            return
        end if
        components = min(dofs,3)
        if (dofs == 6) then
            allocate(vectors(2))
            vectors(2)%name = rotation_name
            allocate(vectors(2)%values(3,n))
            do i = 1, n
                do j = 1, 3
                    vectors(2)%values(j,i) = state(dofs*(i-1)+3+j)
                end do
            end do
        else
            allocate(vectors(1))
        end if
        vectors(1)%name = displacement_name
        allocate(vectors(1)%values(components,n))
        do i = 1, n
            do j = 1, components
                vectors(1)%values(j,i) = state(dofs*(i-1)+j)
            end do
        end do
    end subroutine
end module
