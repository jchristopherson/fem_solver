! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_linear_analysis
    !! Application-level workflows for constrained linear systems.
    use iso_fortran_env, only : real64
    use linalg_sparse, only : csr_matrix, matmul
    use fem_constraints, only : constraint_manager
    use fem_linear_solvers, only : linear_system_solver, iterative_solver_info
    implicit none
    private
    public :: solve_constrained_linear_system
contains
! ------------------------------------------------------------------------------
    subroutine solve_constrained_linear_system(matrix, rhs, constraints, &
        solver, solution, info, error)
        !! Solve a full linear system subject to affine constraints.
        type(csr_matrix), intent(in) :: matrix
            !! Finite square CSR matrix in full DOF order.
        real(real64), intent(in), dimension(:) :: rhs
            !! Finite right-hand side in full DOF order.
        type(constraint_manager), intent(in) :: constraints
            !! Initialized constraints for the full system.
        class(linear_system_solver), intent(in) :: solver
            !! Linear solver used for the reduced system.
        real(real64), allocatable, intent(out), dimension(:) :: solution
            !! Full constrained solution, unallocated on failure.
        type(iterative_solver_info), intent(out) :: info
            !! Linear solver diagnostics; default values if no solve is needed.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a description of the failure.
        type(csr_matrix) :: reduced_matrix
        real(real64), allocatable :: zero_coordinates(:), offset(:)
        real(real64), allocatable :: reduced_rhs(:), coordinates(:)
        real(real64), allocatable :: full_solution(:)
        integer :: nfree

        info = iterative_solver_info()
        error = ''
        if (size(rhs) /= constraints%size()) then
            error = 'System RHS dimensions do not match constraints'
            return
        end if
        nfree = constraints%free_size()
        allocate(zero_coordinates(nfree),source=0d0)
        call constraints%expand(zero_coordinates,offset,error)
        if (len(error) /= 0) return
        call constraints%reduce_matrix(matrix,reduced_matrix,error)
        if (len(error) /= 0) return
        call constraints%reduce_vector(rhs-matmul(matrix,offset), &
            reduced_rhs,error)
        if (len(error) /= 0) return
        if (nfree == 0) then
            allocate(coordinates(0))
        else
            call solver%solve(reduced_matrix,reduced_rhs,coordinates,info,error)
            if (len(error) /= 0) return
        end if
        call constraints%expand(coordinates,full_solution,error)
        if (len(error) /= 0) return
        call move_alloc(full_solution,solution)
    end subroutine
end module
