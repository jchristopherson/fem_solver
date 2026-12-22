! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program fem_ties_tests
    !! Verify bonded ties between meshes that do not share nodes.
    use iso_fortran_env, only : real64, int64
    use linalg_sparse, only : csr_matrix, matmul
    use fem_kernel, only : mesh, nodal_dof_map, constraint_manager, &
        csr_gmres_solver, iterative_solver_info, bonded_tie, &
        create_bonded_tie, initialize_tied_constraints, cell_hexahedron, &
        cell_quadrilateral, cell_triangle6, cell_line3
    use fem_physics, only : assemble_diffusion, assemble_elasticity_3d, &
        isotropic_elastic_material
    implicit none

    call test_heat_patch()
    call test_elastic_patch()
    call test_partial_overlap()
    call test_curved_faces()
    call test_prescribed_slave()
    call test_invalid_input()
contains
! ------------------------------------------------------------------------------
    subroutine test_heat_patch()
        !! Check a uniform heat flow through nested and other meshes.
        real(real64) :: coarse, fine, flow

        ! Slave faces nested in the master faces reproduce it exactly.
        call uniform_heat_flow(2, 4, fine, flow)
        call require(fine < 1d-9 .and. abs(flow-2d0) < 1d-9, &
            'nested heat flow')
        ! A node-to-surface tie is approximate for other meshes, but it
        ! must converge.
        call uniform_heat_flow(2, 3, coarse, flow)
        call uniform_heat_flow(4, 6, fine, flow)
        call require(fine < 0.55d0*coarse .and. abs(flow-2d0) < 5d-3, &
            'converging heat flow')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine uniform_heat_flow(n_lower, n_upper, largest, flow)
        !! Solve for the exact field T=z with a conductivity of two.
        integer, intent(in) :: n_lower
            !! Master block subdivisions.
        integer, intent(in) :: n_upper
            !! Slave block subdivisions.
        real(real64), intent(out) :: largest
            !! Largest nodal temperature error.
        real(real64), intent(out) :: flow
            !! Heat flow entering through z=1; the exact value is two.
        type(mesh) :: model
        type(bonded_tie) :: tie(1)
        type(nodal_dof_map) :: map
        type(constraint_manager) :: constraints
        type(csr_matrix) :: matrix
        real(real64), allocatable :: rhs(:), temperature(:)
        integer, allocatable :: dofs(:)
        character(:), allocatable :: error
        integer :: i

        call stacked_blocks(model, n_lower, n_upper, 0d0)
        call bond(model, tie(1))
        call require(size(tie(1)%slaves) == (n_upper+1)**2 .and. &
            size(tie(1)%untied) == 0, 'tie every slave node')
        call assemble_diffusion(model, 2d0, 0d0, 'temperature', 0d0, &
            matrix, rhs, error)
        call require(error == '', 'assemble conduction: '//error)
        call map%initialize(model, 1, error)
        call require(error == '', 'initialize scalar map')
        dofs = pack([(i,i=1,size(model%node_ids))], &
            abs(model%coordinates(3,:)) > 1d0-1d-12)
        call initialize_tied_constraints(constraints, map, tie, dofs, &
            model%coordinates(3,dofs), error)
        call require(error == '', 'initialize heat ties: '//error)
        call solve(constraints, matrix, rhs, temperature)
        largest = maxval(abs(temperature-model%coordinates(3,:)))
        rhs = matmul(matrix, temperature)
        flow = sum(rhs, mask=model%coordinates(3,:) > 1d0-1d-12)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_elastic_patch()
        !! Uniform stretching must cross a nested interface exactly.
        type(mesh) :: model
        type(bonded_tie) :: tie(1)
        type(nodal_dof_map) :: map
        type(constraint_manager) :: constraints
        type(isotropic_elastic_material) :: material(1)
        type(csr_matrix) :: matrix
        real(real64), allocatable :: rhs(:), displacement(:), exact(:)
        integer, allocatable :: dofs(:)
        character(:), allocatable :: error
        integer :: i

        call stacked_blocks(model, 2, 4, 0d0)
        call bond(model, tie(1))
        material(1)%young = 100d0
        material(1)%poisson = 0.25d0
        call assemble_elasticity_3d(model, material, [0d0,0d0,0d0], &
            'displacement', 0d0, matrix, rhs, error)
        call require(error == '', 'assemble elasticity: '//error)
        call map%initialize(model, 3, error)
        call require(error == '', 'initialize vector map')
        allocate(exact(3*size(model%node_ids)))
        exact(1::3) = -0.25d-2*model%coordinates(1,:)
        exact(2::3) = -0.25d-2*model%coordinates(2,:)
        exact(3::3) = 1d-2*model%coordinates(3,:)
        allocate(dofs(0))
        do i = 1, size(model%node_ids)
            if (abs(model%coordinates(3,i)) < 1d0-1d-12) cycle
            dofs = [dofs,3*i-2,3*i-1,3*i]
        end do
        call initialize_tied_constraints(constraints, map, tie, dofs, &
            exact(dofs), error)
        call require(error == '', 'initialize elastic ties: '//error)
        call solve(constraints, matrix, rhs, displacement)
        call require(maxval(abs(displacement-exact)) < 1d-10, &
            'uniform stretch patch')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_partial_overlap()
        !! Slave nodes beyond the master surface must remain free.
        type(mesh) :: model
        type(bonded_tie) :: tie
        integer :: i, first, last
        character(:), allocatable :: error

        call stacked_blocks(model, 2, 4, 0.375d0)
        call bond(model, tie)
        call require(size(tie%slaves) == 15 .and. size(tie%untied) == 10, &
            'count tied and free nodes')
        call require(all(model%coordinates(1,tie%untied) > 1d0), &
            'free nodes lie outside the overlap')
        do i = 1, size(tie%slaves)
            first = tie%offsets(i)
            last = tie%offsets(i+1)-1
            call require(norm2(matmul( &
                model%coordinates(:,tie%masters(first:last)), &
                tie%weights(first:last))- &
                model%coordinates(:,tie%slaves(i))) < 1d-12, &
                'interpolate slave coordinates')
        end do
        ! Separated surfaces must not be bonded by accident.
        model%coordinates(3,28:) = model%coordinates(3,28:)+0.01d0
        call create_bonded_tie(model, model%cell_ids(1:4), &
            model%node_ids(28:52), 1d-3, tie, error)
        call require(len(error) > 0, 'reject a gap beyond tolerance')
        call create_bonded_tie(model, model%cell_ids(1:4), &
            model%node_ids(28:52), 0.02d0, tie, error)
        call require(error == '', 'accept a gap within tolerance: '//error)
        call require(maxval(abs(tie%gaps-0.01d0)) < 1d-12, 'measure the gap')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_curved_faces()
        !! Project onto curved quadratic faces and edges.
        type(mesh) :: model
        type(bonded_tie) :: tie
        real(real64) :: a, b, w(6)
        character(:), allocatable :: error

        ! z=x**2 is represented exactly by the quadratic triangle.
        a = 0.3d0
        b = 0.2d0
        model%coordinates = reshape([0d0,0d0,0d0, 1d0,0d0,1d0, &
            0d0,1d0,0d0, 0.5d0,0d0,0.25d0, 0.5d0,0.5d0,0.25d0, &
            0d0,0.5d0,0d0, a,b,a**2],[3,7])
        model%node_ids = [1_int64,2_int64,3_int64,4_int64,5_int64, &
            6_int64,7_int64]
        model%cell_ids = [1_int64]
        model%cell_types = [cell_triangle6]
        model%offsets = [1,7]
        model%connectivity = [1,2,3,4,5,6]
        call create_bonded_tie(model, [1_int64], [7_int64], 1d-8, tie, error)
        call require(error == '', 'tie to a curved triangle: '//error)
        w = 0d0
        w(tie%masters) = tie%weights
        call require(abs(w(1)-(1d0-a-b)*(1d0-2d0*(a+b))) < 1d-10 .and. &
            abs(w(5)-4d0*a*b) < 1d-10 .and. abs(sum(w)-1d0) < 1d-14, &
            'quadratic triangle weights')

        model%cell_types = [cell_line3]
        model%offsets = [1,4]
        model%connectivity = [1,2,4]
        model%coordinates(:,7) = [a,0d0,a**2]
        call create_bonded_tie(model, [1_int64], [7_int64], 1d-8, tie, error)
        call require(error == '', 'tie to a curved edge: '//error)
        call require(abs(dot_product(tie%weights, &
            model%coordinates(1,tie%masters))-a) < 1d-10, &
            'quadratic edge weights')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_prescribed_slave()
        !! A prescribed value must take precedence over the tie.
        type(mesh) :: model
        type(bonded_tie) :: tie(1)
        type(nodal_dof_map) :: map
        type(constraint_manager) :: constraints
        real(real64), allocatable :: q(:), full(:)
        integer :: overridden, slave
        character(:), allocatable :: error

        call stacked_blocks(model, 1, 1, 0d0)
        call bond(model, tie(1))
        call map%initialize(model, 3, error)
        call require(error == '', 'initialize vector map')
        slave = tie(1)%slaves(1)
        call initialize_tied_constraints(constraints, map, tie, &
            [3*slave-1], [7d0], error, overridden)
        call require(error == '' .and. overridden == 1, &
            'count overridden ties')
        allocate(q(constraints%free_size()), source=2d0)
        call constraints%expand(q, full, error)
        call require(error == '', 'expand tied values')
        call require(abs(full(3*slave-1)-7d0) < 1d-14 .and. &
            abs(full(3*slave)-2d0) < 1d-14, 'prescribe one component')
        call initialize_tied_constraints(constraints, map, [tie,tie], &
            [integer ::], [real(real64) ::], error)
        call require(len(error) > 0, 'reject a node tied twice')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_invalid_input()
        !! Reject unusable masters, identifiers, and tolerances.
        type(mesh) :: model
        type(bonded_tie) :: tie
        integer :: n
        character(:), allocatable :: error

        call stacked_blocks(model, 1, 1, 0d0)
        n = size(model%cell_ids)
        call create_bonded_tie(model, model%cell_ids(n:n), &
            model%node_ids(9:12), 1d-6, tie, error)
        call require(len(error) > 0, 'reject solid masters')
        call create_bonded_tie(model, [999_int64], model%node_ids(9:12), &
            1d-6, tie, error)
        call require(len(error) > 0, 'reject an unknown face')
        call create_bonded_tie(model, model%cell_ids(1:1), [999_int64], &
            1d-6, tie, error)
        call require(len(error) > 0, 'reject an unknown node')
        call create_bonded_tie(model, model%cell_ids(1:1), &
            model%node_ids(9:12), 0d0, tie, error)
        call require(len(error) > 0, 'reject a zero tolerance')
        call create_bonded_tie(model, model%cell_ids(1:1), &
            model%node_ids(5:8), 1d-6, tie, error)
        call require(error == '', 'accept a shared interface: '//error)
        call require(size(tie%slaves) == 0, &
            'skip nodes shared with the master')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine stacked_blocks(model, n_lower, n_upper, shift)
        !! Mesh z=-1..0 and z=0..1 unit-square blocks with separate nodes.
        !! The first N_LOWER**2 cells are the lower block's top faces.
        type(mesh), intent(out) :: model
            !! Mesh of linear hexahedra and quadrilateral master faces.
        integer, intent(in) :: n_lower
            !! Lower block subdivisions along each axis.
        integer, intent(in) :: n_upper
            !! Upper block subdivisions along each axis.
        real(real64), intent(in) :: shift
            !! Offset of the upper block along x.
        integer :: n, i, j, k, b, base, node, total, cell, position, s
        integer, dimension(2) :: counts

        counts = [n_lower,n_upper]
        total = sum((counts+1)**3)
        cell = n_lower**2+sum(counts**3)
        allocate(model%coordinates(3,total), &
            model%cell_types(cell), model%offsets(cell+1), &
            model%connectivity(4*n_lower**2+8*sum(counts**3)))
        model%node_ids = [(int(i+100,int64),i=1,total)]
        model%cell_ids = [(int(i+500,int64),i=1,cell)]
        node = 0
        do b = 1, 2
            n = counts(b)
            do k = 0, n
                do j = 0, n
                    do i = 0, n
                        node = node+1
                        model%coordinates(:,node) = [ &
                            real(i,real64)/n+(b-1)*shift, &
                            real(j,real64)/n, real(k,real64)/n+b-2]
                    end do
                end do
            end do
        end do
        cell = 0
        position = 1
        base = n_lower*(n_lower+1)**2
        do j = 0, n_lower-1
            do i = 0, n_lower-1
                cell = cell+1
                model%cell_types(cell) = cell_quadrilateral
                model%offsets(cell) = position
                node = base+1+i+(n_lower+1)*j
                model%connectivity(position:position+3) = [node,node+1, &
                    node+n_lower+2,node+n_lower+1]
                position = position+4
            end do
        end do
        base = 0
        do b = 1, 2
            n = counts(b)
            s = (n+1)**2
            do k = 0, n-1
                do j = 0, n-1
                    do i = 0, n-1
                        cell = cell+1
                        model%cell_types(cell) = cell_hexahedron
                        model%offsets(cell) = position
                        node = base+1+i+(n+1)*j+s*k
                        model%connectivity(position:position+7) = [node, &
                            node+1,node+n+2,node+n+1,node+s,node+s+1, &
                            node+s+n+2,node+s+n+1]
                        position = position+8
                    end do
                end do
            end do
            base = base+(n+1)**3
        end do
        model%offsets(cell+1) = position
    end subroutine
! ------------------------------------------------------------------------------
    subroutine bond(model, tie)
        !! Tie the upper block's bottom nodes to the lower block's top.
        type(mesh), intent(in) :: model
            !! Mesh from STACKED_BLOCKS.
        type(bonded_tie), intent(out) :: tie
            !! Resulting tie.
        integer :: faces, lower_nodes
        logical, allocatable :: upper(:)
        character(:), allocatable :: error

        faces = count(model%cell_types == cell_quadrilateral)
        lower_nodes = (nint(sqrt(real(faces,real64)))+1)**3
        allocate(upper(size(model%node_ids)))
        upper = abs(model%coordinates(3,:)) < 1d-12
        upper(:lower_nodes) = .false.
        call create_bonded_tie(model, model%cell_ids(:faces), &
            pack(model%node_ids,upper), 1d-6, tie, error)
        call require(error == '', 'create tie: '//error)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine solve(constraints, matrix, rhs, solution)
        !! Solve a constrained linear system.
        type(constraint_manager), intent(in) :: constraints
            !! Ties and prescribed values.
        type(csr_matrix), intent(in) :: matrix
            !! Full system matrix.
        real(real64), intent(in) :: rhs(:)
            !! Full right-hand side.
        real(real64), allocatable, intent(out) :: solution(:)
            !! Full solution.
        type(csr_gmres_solver) :: solver
        type(iterative_solver_info) :: info
        type(csr_matrix) :: reduced
        real(real64), allocatable :: q(:), b(:), offset(:)
        character(:), allocatable :: error

        allocate(q(constraints%free_size()), source=0d0)
        call constraints%expand(q, offset, error)
        call require(error == '', 'expand offset: '//error)
        call constraints%reduce_matrix(matrix, reduced, error)
        call require(error == '', 'reduce matrix: '//error)
        call constraints%reduce_vector(rhs-matmul(matrix,offset), b, error)
        call require(error == '', 'reduce vector: '//error)
        solver%relative_tolerance = 1d-12
        call solver%solve(reduced, b, q, info, error)
        call require(error == '', 'solve: '//error)
        call constraints%expand(q, solution, error)
        call require(error == '', 'expand solution: '//error)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine require(condition, message)
        !! Stop with a diagnostic when a check fails.
        logical, intent(in) :: condition
            !! Check result.
        character(*), intent(in) :: message
            !! Description of the check.

        if (.not. condition) then
            write(*,'(a)') 'FAILED: '//message
            error stop 1
        end if
    end subroutine
end program
