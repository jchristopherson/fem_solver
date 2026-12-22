! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_sparse_factors
    !! Retained sparse factorizations using LINALG's portable direct solver.
    !!
    !! CMake compiles this file when LINALG has no PARDISO support, and
    !! fem_sparse_factors_pardiso.f90 otherwise. Both define the same module.
    use iso_fortran_env, only : real64
    use linalg_sparse, only : csr_matrix
    use linalg_sparse, only : sparse_direct_solver, sparse_direct_diagnostics
    use linalg_errors, only : LA_MATRIX_FORMAT_ERROR, LA_NO_ERROR
    implicit none
    private
    public :: sparse_factors

    type :: sparse_factors
        !! Factors whose symbolic analysis is kept between matrices.
        private
        type(sparse_direct_solver) :: solver
            !! LINALG direct solver holding the analysis and factors.
    contains
        procedure :: factor
        procedure :: solve
    end type
contains
! ------------------------------------------------------------------------------
    subroutine factor(this, matrix, positive_definite, flag)
        !! Factor a matrix, repeating the analysis only for a new pattern.
        class(sparse_factors), intent(inout) :: this
            !! Factors to replace. Use one object per value of
            !! POSITIVE_DEFINITE because the analysis depends on it.
        type(csr_matrix), intent(in) :: matrix
            !! Square matrix with both triangles stored.
        logical, intent(in) :: positive_definite
            !! True for Cholesky, which requires symmetric values; false for
            !! LU with pivoting.
        integer, intent(out) :: flag
            !! LINALG status; nonzero when the matrix cannot be factored.
        character(:), allocatable :: matrix_type
        type(sparse_direct_solver) :: candidate
        type(sparse_direct_diagnostics) :: current, other
        integer :: candidate_flag

        flag = LA_MATRIX_FORMAT_ERROR
        ! LINALG reports a format error when the pattern has changed.
        if (this%solver%is_analyzed()) call this%solver%factor(matrix,flag)
        if (flag /= LA_MATRIX_FORMAT_ERROR) return
        matrix_type = 'general'
        if (positive_definite) matrix_type = 'positive_definite'
        call this%solver%analyze(matrix,flag,ordering='rcm', &
            matrix_type=matrix_type)
        if (flag /= LA_NO_ERROR) return
        ! The better ordering depends on the mesh. Cholesky reports its fill
        ! before factoring, so nested dissection is kept only if it helps.
        if (positive_definite) then
            call candidate%analyze(matrix,candidate_flag,ordering='mlnd', &
                matrix_type=matrix_type)
            if (candidate_flag == LA_NO_ERROR) then
                current = this%solver%get_diagnostics()
                other = candidate%get_diagnostics()
                if (other%factor_entries < current%factor_entries) &
                    this%solver = candidate
            end if
        end if
        if (flag == LA_NO_ERROR) call this%solver%factor(matrix,flag)
    end subroutine
! ------------------------------------------------------------------------------
    subroutine solve(this, rhs, x, flag)
        !! Solve one system with the current factors.
        class(sparse_factors), intent(in) :: this
            !! Prepared factors.
        real(real64), intent(in) :: rhs(:)
            !! Right-hand side.
        real(real64), intent(out) :: x(:)
            !! Solution; must not overlap RHS.
        integer, intent(out) :: flag
            !! LINALG status.

        call this%solver%solve(rhs,x,flag)
    end subroutine
end module
