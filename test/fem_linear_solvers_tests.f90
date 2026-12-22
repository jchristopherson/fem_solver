! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module linear_test_values
    !! Position- and time-dependent boundary data for solver tests.
    use iso_fortran_env, only : real64
    use fem_kernel, only : boundary_value
    implicit none
    type, extends(boundary_value) :: varying_value
        !! Boundary value linear in position and time.
        real(real64) :: scale
            !! Coefficient multiplying the first position component.
    contains
        procedure :: evaluate => evaluate_varying
    end type
contains
    function evaluate_varying(this, position, time) result(value)
        !! Evaluate a position- and time-dependent test boundary value.
        class(varying_value), intent(in) :: this
            !! Boundary value and scale.
        real(real64), intent(in) :: position(3)
            !! Physical evaluation position.
        real(real64), intent(in) :: time
            !! Evaluation time.
        real(real64) :: value
        value = this%scale * position(1) + time
    end function
end module

program fem_linear_solvers_tests
    !! Verify sparse linear solves and associated boundary conditions.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use linalg_sparse, only : csr_matrix, csr_to_dense
    use fem_kernel, only : mesh, cell_line, nodal_dof_map, csr_assembler, &
        dirichlet_condition, constant_boundary_value, collect_dirichlet_dofs, &
        apply_dirichlet_dofs, linear_system_solver, csr_gmres_solver, &
        csr_direct_solver, &
        iterative_solver_info
    use linear_test_values, only : varying_value
    implicit none
    type(mesh) :: model, other
    type(nodal_dof_map) :: map, vector_map, short_map
    type(csr_assembler) :: assembler
    type(dirichlet_condition) :: conditions(2), fixed(1), varying, constant
    type(csr_matrix) :: matrix, constrained, invalid
    type(csr_gmres_solver) :: solver
    type(csr_direct_solver) :: direct
    class(linear_system_solver), allocatable :: polymorphic
    type(iterative_solver_info) :: info
    real(real64), allocatable, dimension(:) :: rhs, b, values, x
    real(real64), allocatable, dimension(:,:) :: dense
    integer, allocatable, dimension(:) :: dofs
    real(real64) :: nan
    character(:), allocatable :: error

    model%coordinates = reshape([0d0,0d0,0d0, 1d0,0d0,0d0, &
        2d0,0d0,0d0], [3,3])
    model%node_ids = [10_int64, -4_int64, 30_int64]
    model%cell_ids = [1_int64, 2_int64]
    model%cell_types = [cell_line, cell_line]
    model%offsets = [1,3,5]
    model%connectivity = [1,2,2,3]
    call map%initialize(model, 1, error)
    call require(error == '', 'initialize scalar map')
    call vector_map%initialize(model, 2, error)
    call require(error == '', 'initialize vector map')

    varying%field_name = 'displacement'
    varying%component = 2
    varying%target_ids = [-4_int64, 10_int64, -4_int64]
    varying%value = varying_value(1d0)
    call require(varying%value%evaluate(model%coordinates(:,2), 2d0) &
        == 3d0, 'evaluate test condition')
    conditions(1) = varying
    constant%field_name = 'displacement'
    constant%component = 2
    constant%target_ids = [10_int64]
    constant%value = constant_boundary_value(2d0)
    conditions(2) = constant
    call conditions(1)%validate(error)
    call require(error == '', 'validate first Dirichlet: ' // error)
    call conditions(2)%validate(error)
    call require(error == '', 'validate second Dirichlet: ' // error)
    call require(conditions(1)%value%evaluate(model%coordinates(:,2), 2d0) &
        == 3d0, 'evaluate test condition')
    call collect_dirichlet_dofs(model, vector_map, 'displacement', &
        conditions, 2d0, dofs, values, error)
    call require(error == '', 'resolve spatial Dirichlet values: ' // error)
    call require(all(dofs == [2,4]) .and. all(values == [2d0,3d0]), &
        'node IDs, components, time, and duplicates')
    constant%value = constant_boundary_value(3d0)
    conditions(2) = constant
    call collect_dirichlet_dofs(model, vector_map, 'displacement', &
        conditions, 2d0, dofs, values, error)
    call require(len(error) > 0 .and. .not. allocated(dofs) .and. &
        .not. allocated(values), 'reject conflicting conditions')
    constant%value = constant_boundary_value(2d0)
    conditions(2) = constant
    conditions(2)%target_ids = [999_int64]
    call collect_dirichlet_dofs(model, vector_map, 'displacement', &
        conditions, 2d0, dofs, values, error)
    call require(len(error) > 0, 'reject missing node')
    conditions(2)%target_ids = [10_int64]
    other = model
    other%node_ids(2) = 10_int64
    call collect_dirichlet_dofs(other, vector_map, 'displacement', &
        conditions, 2d0, dofs, values, error)
    call require(len(error) > 0, 'reject ambiguous node ID')
    call collect_dirichlet_dofs(model, vector_map, 'temperature', &
        conditions, 2d0, dofs, values, error)
    call require(len(error) > 0, 'reject wrong field')
    conditions(1)%component = 3
    call collect_dirichlet_dofs(model, vector_map, 'displacement', &
        conditions, 2d0, dofs, values, error)
    call require(len(error) > 0, 'reject invalid component')
    conditions(1)%component = 2
    other = model
    other%coordinates = other%coordinates(:,1:2)
    other%node_ids = other%node_ids(1:2)
    other%cell_ids = [1_int64]
    other%cell_types = [cell_line]
    other%offsets = [1,3]
    other%connectivity = [1,2]
    call short_map%initialize(other, 2, error)
    call require(error == '', 'initialize shorter map')
    call collect_dirichlet_dofs(model, short_map, 'displacement', &
        conditions, 2d0, dofs, values, error)
    call require(len(error) > 0, 'reject short map')
    call collect_dirichlet_dofs(other, vector_map, 'displacement', &
        conditions, 2d0, dofs, values, error)
    call require(len(error) > 0, 'reject long map')
    call collect_dirichlet_dofs(model, vector_map, 'displacement', &
        conditions(:0), 2d0, dofs, values, error)
    call require(error == '' .and. size(dofs) == 0 .and. &
        size(values) == 0, 'accept no conditions')
    nan = ieee_value(0d0, ieee_quiet_nan)
    call collect_dirichlet_dofs(model, vector_map, 'displacement', &
        conditions, nan, dofs, values, error)
    call require(len(error) > 0, 'reject nonfinite evaluation time')
    constant%value = constant_boundary_value(nan)
    conditions(2) = constant
    call collect_dirichlet_dofs(model, vector_map, 'displacement', &
        conditions, 2d0, dofs, values, error)
    call require(len(error) > 0, 'reject nonfinite evaluated value')

    ! Assemble a two-element bar and prescribe a nonzero displacement.
    call assembler%initialize(3, error)
    call require(error == '', 'initialize assembler')
    call assembler%add([1,2], error, &
        matrix=reshape([1d0,-1d0,-1d0,1d0],[2,2]))
    call require(error == '', 'assemble first element')
    call assembler%add([2,3], error, &
        matrix=reshape([1d0,-1d0,-1d0,1d0],[2,2]), vector=[0d0,1d0])
    call require(error == '', 'assemble second element')
    call assembler%finalize(matrix, rhs, error)
    call require(error == '', 'finalize bar')
    constant%field_name = 'displacement'
    constant%component = 1
    constant%target_ids = [10_int64]
    constant%value = constant_boundary_value(2d0)
    fixed(1) = constant
    call collect_dirichlet_dofs(model, map, 'displacement', fixed, 0d0, &
        dofs, values, error)
    call require(error == '', 'map bar constraint')
    call apply_dirichlet_dofs(matrix, rhs, dofs, values, &
        constrained, b, error)
    call require(error == '', 'constrain bar: ' // error)
    call require(all(abs(b-[2d0,2d0,1d0]) < 1d-12), 'adjust bar RHS')
    dense = csr_to_dense(constrained)
    call require(all(abs(dense-transpose(dense)) < 1d-12), &
        'symmetric elimination preserves symmetry')
    allocate(csr_gmres_solver :: polymorphic)
    call polymorphic%solve(constrained, b, x, info, error)
    call require(error == '' .and. info%converged, 'solve bar: ' // error)
    call require(all(abs(x-[2d0,3d0,4d0]) < 1d-7), 'bar solution')
    dense = csr_to_dense(matrix)
    call require(abs(dot_product(dense(1,:),x)-rhs(1)+1d0) < 1d-7, &
        'original system retained for support reaction')

    ! The direct solver must reuse its factors for several right-hand sides.
    call direct%solve_factored(b, x, error)
    call require(len(error) > 0 .and. .not. allocated(x), &
        'reject a direct solution without factors')
    call direct%solve(constrained, b, x, info, error)
    call require(error == '' .and. info%converged, 'direct solve: ' // error)
    call require(all(abs(x-[2d0,3d0,4d0]) < 1d-12), 'direct bar solution')
    call direct%factor(constrained, error)
    call require(error == '', 'factor bar: ' // error)
    call direct%solve_factored(b, x, error)
    call require(error == '' .and. all(abs(x-[2d0,3d0,4d0]) < 1d-12), &
        'factored bar solution')
    call direct%solve_factored(2d0*b, x, error)
    call require(error == '' .and. all(abs(x-[4d0,6d0,8d0]) < 1d-12), &
        'second factored bar solution')
    call direct%solve_factored(b(:2), x, error)
    call require(len(error) > 0 .and. .not. allocated(x), &
        'reject a direct RHS of the wrong size')
    call direct%factor(matrix, error)
    call direct%solve_factored([1d0,0d0,0d0], x, error)
    call require(len(error) > 0 .and. .not. allocated(x), &
        'reject the unconstrained, singular bar')

    solver%use_ilut = .true.
    call solver%solve(constrained, b, x, info, error)
    call require(error == '' .and. info%converged, 'solve with ILUT: ' // error)
    call require(all(abs(x-[2d0,3d0,4d0]) < 1d-7), 'ILUT bar solution')
    call require(info%residual_norm <= info%target_residual, &
        'true residual meets requested tolerance')

    ! Nonsymmetric system with a missing constrained diagonal.
    call assembler%initialize(3, error)
    call assembler%add([1,2,3], error, &
        matrix=reshape([0d0,4d0,7d0,2d0,5d0,8d0,3d0,6d0,9d0],[3,3]), &
        vector=[4d0,10d0,0d0])
    call assembler%finalize(matrix, rhs, error)
    call apply_dirichlet_dofs(matrix, rhs, [1,3,1], [2d0,-1d0,2d0], &
        constrained, b, error)
    call require(error == '', 'constrain nonsymmetric matrix')
    dense = csr_to_dense(constrained)
    call require(all(abs(dense-reshape([1d0,0d0,0d0,0d0,5d0,0d0, &
        0d0,0d0,1d0],[3,3])) < 1d-12), 'insert missing diagonal')
    call require(all(abs(b-[2d0,8d0,-1d0]) < 1d-12), &
        'nonsymmetric column adjustment')
    call solver%solve(constrained, b, x, info, error)
    call require(error == '', 'solve nonsymmetric constrained system')
    call require(all(abs(x-[2d0,1.6d0,-1d0]) < 1d-7), &
        'nonsymmetric solution')
    call apply_dirichlet_dofs(matrix, rhs, [integer ::], [real(real64) ::], &
        constrained, b, error)
    call require(error == '', 'accept no constraints')
    call require(all(csr_to_dense(constrained) == csr_to_dense(matrix)) &
        .and. all(b == rhs), 'unconstrained snapshot')
    call apply_dirichlet_dofs(matrix, rhs, [3,1,2], [-1d0,2d0,4d0], &
        constrained, b, error)
    call require(error == '', 'constrain all DOFs')
    dense = csr_to_dense(constrained)
    call require(all(dense == reshape([1d0,0d0,0d0,0d0,1d0,0d0, &
        0d0,0d0,1d0],[3,3])) .and. all(b == [2d0,4d0,-1d0]), &
        'fully constrained identity system')
    call apply_dirichlet_dofs(matrix, rhs, [1,1], [1d0,2d0], &
        constrained, b, error)
    call require(len(error) > 0 .and. .not. allocated(b) .and. &
        .not. allocated(constrained%values), 'reject conflicting DOFs')
    call apply_dirichlet_dofs(matrix, rhs, [0], [1d0], &
        constrained, b, error)
    call require(len(error) > 0, 'reject out-of-range DOF')
    call apply_dirichlet_dofs(matrix, rhs, [1], [nan], &
        constrained, b, error)
    call require(len(error) > 0, 'reject nonfinite prescribed value')
    call apply_dirichlet_dofs(matrix, rhs, [1], [huge(1d0)], &
        constrained, b, error)
    call require(len(error) > 0, 'reject RHS adjustment overflow')
    call apply_dirichlet_dofs(matrix, rhs, [1,2], [2d0], &
        constrained, b, error)
    call require(len(error) > 0, 'reject mismatched prescribed arrays')
    invalid = matrix
    invalid%row_indices(1) = 0
    call apply_dirichlet_dofs(invalid, rhs, [1], [1d0], &
        constrained, b, error)
    call require(len(error) > 0, 'reject invalid CSR storage')
    call solver%solve(invalid, rhs, x, info, error)
    call require(len(error) > 0 .and. info%status /= 0 .and. &
        .not. allocated(x), 'report invalid solver input')
    solver%relative_tolerance = -1d0
    call solver%solve(matrix, rhs, x, info, error)
    call require(len(error) > 0 .and. info%status /= 0 .and. &
        .not. allocated(x), 'report invalid solver controls')
    solver%relative_tolerance = 1d-8
    solver%use_ilut = .true.
    call solver%solve(matrix, rhs, x, info, error)
    call require(len(error) > 0 .and. info%status /= 0 .and. &
        .not. allocated(x), 'report ILUT failure on zero pivot')
    solver%use_ilut = .false.
    solver%max_matvecs = 1
    call solver%solve(matrix, rhs, x, info, error)
    call require(len(error) > 0 .and. .not. info%converged .and. &
        .not. allocated(x), 'report exhausted GMRES budget')
    call assembler%initialize(2, error)
    call assembler%add([1,2], error, &
        matrix=reshape([0d0,1d0,1d0,1d0], [2,2]), vector=[1d0,2d0])
    call assembler%finalize(matrix, rhs, error)
    solver%max_matvecs = 300
    call solver%solve(matrix, rhs, x, info, error)
    call require(error == '' .and. info%converged, &
        'solve without ILUT when diagonal has a zero')
    call require(all(abs(x-[1d0,1d0]) < 1d-7), 'zero diagonal solution')
    call direct%solve(matrix, rhs, x, info, error)
    call require(error == '' .and. all(abs(x-[1d0,1d0]) < 1d-12), &
        'direct solution of an indefinite system')
    call assembler%initialize(2, error)
    call assembler%add([1,2], error, &
        matrix=reshape([1d0,0d0,0d0,0d0], [2,2]), vector=[1d0,1d0])
    call assembler%finalize(matrix, rhs, error)
    call solver%solve(matrix, rhs, x, info, error)
    call require(len(error) > 0 .and. .not. info%converged .and. &
        .not. allocated(x), 'report inconsistent singular system')
contains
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
end program
