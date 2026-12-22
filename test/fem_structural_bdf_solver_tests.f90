! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program fem_structural_bdf_solver_tests
    !! Verify the condensed linear solver for structural BDF systems.
    use iso_fortran_env, only : real64
    use linalg_sparse, only : csr_matrix, dense_to_csr
    use diffeq, only : DIFFEQ_SPARSE_SUCCESS, DIFFEQ_SPARSE_FAILURE
    use fem_kernel, only : structural_bdf_solver
    implicit none
    integer, parameter :: n = 3
    real(real64), parameter :: c0 = 50d0
    type(structural_bdf_solver) :: solver
    real(real64) :: stiffness(n,n), velocity(n,n), system(2*n,2*n)
    real(real64) :: x(2*n)
    integer :: status

    call solver%solve([1d0,0d0,0d0,0d0,0d0,0d0],x,1d-10,status)
    call require(status == DIFFEQ_SPARSE_FAILURE, 'reject unprepared solve')

    ! One solver object handles every case, so each also checks that the
    ! factors and analysis of the previous matrix are not used by mistake.
    velocity = reshape([110d0,-2d0,0d0, -2d0,115d0,-3d0, &
        0d0,-3d0,120d0],[n,n])
    stiffness = reshape([2d3,-1d3,0d0, -1d3,2d3,-1d3, 0d0,-1d3,1d3],[n,n])
    call check_solution('symmetric positive definite')
    stiffness = 3d0*stiffness
    call check_solution('new values with the same pattern')
    stiffness(1,3) = -5d2
    stiffness(3,1) = -5d2
    call check_solution('changed sparsity pattern')
    stiffness(1,2) = stiffness(1,2)+4d2
    call check_solution('nonsymmetric stiffness')
    stiffness = reshape([-2d4,1d3,0d0, 1d3,2d3,-1d3, 0d0,-1d3,1d3],[n,n])
    call check_solution('indefinite with a negative diagonal')
    stiffness = -c0*velocity
    stiffness(1,2) = stiffness(1,2)+9d3
    stiffness(2,1) = stiffness(2,1)+9d3
    stiffness(1,1) = stiffness(1,1)+1d3
    stiffness(2,2) = stiffness(2,2)+1d3
    stiffness(3,3) = stiffness(3,3)+1d3
    call check_solution('indefinite with a positive diagonal')

    stiffness = -c0*velocity
    call build_system()
    call check_singular()
    call build_system()
    system(2,2) = 2d0*c0
    call check_rejected(DIFFEQ_SPARSE_FAILURE,'unequal kinematic diagonal')
    call build_system()
    system(1,n+1) = -2d0
    call check_rejected(DIFFEQ_SPARSE_FAILURE,'wrong velocity coupling')
    call build_system()
    system(1,2) = 1d0
    call check_rejected(DIFFEQ_SPARSE_FAILURE,'extra kinematic coupling')
contains
! ------------------------------------------------------------------------------
    subroutine build_system()
        !! Form the full block matrix from the current structural blocks.
        integer :: i
        system = 0d0
        do i = 1, n
            system(i,i) = c0
            system(i,n+i) = -1d0
        end do
        system(n+1:,:n) = stiffness
        system(n+1:,n+1:) = velocity
    end subroutine
! ------------------------------------------------------------------------------
    subroutine check_solution(label)
        !! Prepare the current system and compare with a chosen solution.
        character(*), intent(in) :: label
            !! Case description.
        type(csr_matrix) :: matrix
        real(real64) :: expected(2*n), rhs(2*n), solution(2*n)
        logical :: reused

        call build_system()
        matrix = dense_to_csr(system)
        call solver%prepare(matrix,.true.,status,reused)
        call require(status == DIFFEQ_SPARSE_SUCCESS .and. .not. reused, &
            'prepare '//label)
        expected = [1d0,-2d0,0.5d0,30d0,-10d0,4d0]
        rhs = matmul(system,expected)
        call solver%solve(rhs,solution,1d-13,status)
        call require(status == DIFFEQ_SPARSE_SUCCESS, 'solve '//label)
        call require(maxval(abs(solution-expected)) < 1d-9, &
            'solution for '//label)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine check_singular()
        !! Confirm a singular system never reports a successful solution.
        !! Some factorizations detect it while others perturb the pivots, so
        !! either stage may report the failure.
        type(csr_matrix) :: matrix
        real(real64) :: solution(2*n)
        logical :: reused

        matrix = dense_to_csr(system)
        call solver%prepare(matrix,.false.,status,reused)
        if (status == DIFFEQ_SPARSE_SUCCESS) &
            call solver%solve(spread(1d0,1,2*n),solution,1d-10,status)
        call require(status /= DIFFEQ_SPARSE_SUCCESS, 'reject singular system')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine check_rejected(expected, label)
        !! Confirm a bad matrix is reported and leaves no usable factors.
        integer, intent(in) :: expected
            !! Required DIFFEQ status from the preparation.
        character(*), intent(in) :: label
            !! Case description.
        type(csr_matrix) :: matrix
        real(real64) :: solution(2*n)
        logical :: reused

        matrix = dense_to_csr(system)
        call solver%prepare(matrix,.false.,status,reused)
        call require(status == expected, 'reject '//label)
        call solver%solve(spread(1d0,1,2*n),solution,1d-10,status)
        call require(status == DIFFEQ_SPARSE_FAILURE, &
            'no stale factors after '//label)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine require(condition, message)
        !! Stop with a diagnostic when a test assertion fails.
        logical, intent(in) :: condition
            !! Assertion to verify.
        character(*), intent(in) :: message
            !! Failure description.
        if (.not. condition) then
            write(*,'(2a)') 'FAILED: ', message
            error stop 1
        end if
    end subroutine
end program
