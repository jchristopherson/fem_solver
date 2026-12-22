! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program fem_direct_ode_solver_tests
    !! Verify the sparse direct solver for implicit first-order equations.
    use iso_fortran_env, only : real64
    use linalg_sparse, only : csr_matrix, dense_to_csr
    use diffeq, only : DIFFEQ_SPARSE_SUCCESS, DIFFEQ_SPARSE_FAILURE
    use fem_kernel, only : direct_ode_solver
    implicit none
    integer, parameter :: n = 4
    type(direct_ode_solver) :: solver
    real(real64) :: system(n,n), x(n)
    integer :: status

    call solver%solve([1d0,0d0,0d0,0d0],x,1d-10,status)
    call require(status == DIFFEQ_SPARSE_FAILURE, 'reject unprepared solve')

    ! One solver object handles every case, so each also checks that the
    ! factors and analysis of the previous matrix are not used by mistake.
    system = reshape([4d0,-1d0,0d0,0d0, -1d0,4d0,-1d0,0d0, &
        0d0,-1d0,4d0,-1d0, 0d0,0d0,-1d0,4d0],[n,n])
    call check_solution('symmetric positive definite')
    system = 3d0*system
    call check_solution('new values with the same pattern')
    system(1,2) = -5d0
    call check_solution('nonsymmetric values')
    system(1,4) = 2d0
    call check_solution('nonsymmetric pattern')
    system(4,1) = 2d0
    system(1,2) = system(2,1)
    system(2,2) = -7d0
    call check_solution('indefinite with a negative diagonal')
    system = 5d0
    system(1,1) = 1d0
    system(2,2) = 2d0
    system(3,3) = 3d0
    system(4,4) = 4d0
    call check_solution('indefinite with a positive diagonal')
    system = 0d0
    system(1:2,1:2) = 1d0
    system(3,3) = 1d0
    system(4,4) = 1d0
    call check_singular()
contains
! ------------------------------------------------------------------------------
    subroutine check_solution(label)
        !! Prepare the current system and compare with a chosen solution.
        character(*), intent(in) :: label
            !! Case description.
        type(csr_matrix) :: matrix
        real(real64) :: expected(n), solution(n)
        logical :: reused

        matrix = dense_to_csr(system)
        call solver%prepare(matrix,.true.,status,reused)
        call require(status == DIFFEQ_SPARSE_SUCCESS .and. .not. reused, &
            'prepare '//label)
        expected = [1d0,-2d0,0.5d0,3d0]
        call solver%solve(matmul(system,expected),solution,1d-13,status)
        call require(status == DIFFEQ_SPARSE_SUCCESS, 'solve '//label)
        call require(maxval(abs(solution-expected)) < 1d-11, &
            'solution for '//label)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine check_singular()
        !! Confirm a singular system never reports a successful solution.
        !! Some factorizations detect it while others perturb the pivots, so
        !! either stage may report the failure.
        type(csr_matrix) :: matrix
        real(real64) :: solution(n)
        logical :: reused

        matrix = dense_to_csr(system)
        call solver%prepare(matrix,.false.,status,reused)
        if (status == DIFFEQ_SPARSE_SUCCESS) &
            call solver%solve([1d0,2d0,3d0,4d0],solution,1d-10,status)
        call require(status /= DIFFEQ_SPARSE_SUCCESS, 'reject singular system')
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
