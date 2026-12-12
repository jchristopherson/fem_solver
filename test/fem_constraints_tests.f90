! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program fem_constraints_tests
    !! Verify affine constraint initialization and reductions.
    use iso_fortran_env, only : real64
    use linalg_sparse, only : csr_matrix, csr_to_dense, dense_to_csr
    use fem_kernel, only : constraint_manager
    implicit none
    type(constraint_manager) :: manager, general, empty, mixed
    type(csr_matrix) :: tangent, reduced, equations
    real(real64), allocatable, dimension(:) :: q, x, r
    real(real64), allocatable, dimension(:,:) :: dense
    real(real64) :: c(3,4), target(4), f(4), a(4,4)
    real(real64) :: transform(4,2)
    character(:), allocatable :: error

    ! u1=1+2*u2, u2=2+3*u3, u4=-1.
    call manager%initialize_relations(4, [1,2,4], [1d0,2d0,-1d0], &
        [1,2,3,3], [2,3], [2d0,3d0], error)
    call require(error == '', 'initialize chained constraints: ' // error)
    call require(manager%size() == 4 .and. manager%free_size() == 1, &
        'free DOF count')
    call manager%expand([2d0], x, error)
    call require(error == '' .and. all(abs(x-[17d0,8d0,2d0,-1d0]) < 1d-12), &
        'expand chained relations')
    call manager%coordinates(x, q, error)
    call require(error == '' .and. all(abs(q-[2d0]) < 1d-12), &
        'extract free coordinate')
    f = [1d0,2d0,3d0,4d0]
    call manager%reduce_vector(f, r, error)
    call require(error == '' .and. abs(r(1)-15d0) < 1d-12, &
        'reduce residual including slave forces')
    a = 0d0
    a(1,1) = 1d0
    a(2,2) = 2d0
    a(3,3) = 3d0
    a(4,4) = 4d0
    tangent = dense_to_csr(a)
    call manager%reduce_matrix(tangent, reduced, error)
    call require(error == '', 'reduce tangent: ' // error)
    dense = csr_to_dense(reduced)
    call require(abs(dense(1,1)-57d0) < 1d-12, 'reduce tangent by T^T A T')
    call manager%initialize_relations(4, [1,2], [0d0,0d0], &
        [1,2,3], [2,1], [1d0,1d0], error)
    call require(len(error) > 0, 'reject cyclic constraints')
    call manager%expand([2d0], x, error)
    call require(error == '' .and. abs(x(1)-17d0) < 1d-12, &
        'failed initialization preserves manager')
    call manager%initialize_relations(4, [1,1], [0d0,0d0], &
        [1,1,1], [integer ::], [real(real64) ::], error)
    call require(len(error) > 0, 'reject duplicate slaves')

    ! Exercise multiple independent DOFs and a nonsymmetric tangent.
    call mixed%initialize_relations(4, [1,4], [1d0,0d0], &
        [1,3,5], [2,3,2,3], [2d0,-1d0,0.5d0,1d0], error)
    call require(error == '', 'initialize mixed multipoint constraints')
    transform = reshape([2d0,1d0,0d0,0.5d0, &
        -1d0,0d0,1d0,1d0], [4,2])
    a = reshape([2d0,1d0,0d0,4d0, 3d0,5d0,-2d0,0d0, &
        1d0,0d0,6d0,2d0, 0d0,1d0,4d0,7d0], [4,4])
    tangent = dense_to_csr(a)
    call mixed%reduce_matrix(tangent, reduced, error)
    call require(error == '', 'reduce nonsymmetric tangent')
    dense = csr_to_dense(reduced)
    call require(maxval(abs(dense-matmul(transpose(transform), &
        matmul(a,transform)))) < 1d-12, 'nonsymmetric sparse reduction')
    call mixed%reduce_vector(f, r, error)
    call require(error == '' .and. &
        maxval(abs(r-matmul(transpose(transform),f))) < 1d-12, &
        'multi-coordinate residual reduction')
    a = 0d0
    a(1,1) = 1d0
    a(2,2) = 2d0
    a(3,3) = 3d0
    a(4,4) = 4d0
    tangent = dense_to_csr(a)

    c = 0d0
    c(1,:) = [1d0,-2d0,0d0,0d0]
    c(2,:) = [0d0,1d0,-3d0,0d0]
    c(3,:) = [0d0,0d0,0d0,1d0]
    equations = dense_to_csr(c)
    call general%initialize_equations(equations, [1d0,2d0,-1d0], error)
    call require(error == '', 'initialize general equations: ' // error)
    target = [17d0,8d0,2d0,-1d0]
    call general%coordinates(target, q, error)
    call require(error == '', 'extract general coordinates')
    call general%expand(q, x, error)
    call require(error == '' .and. maxval(abs(x-target)) < 1d-11, &
        'general affine expansion')
    call general%reduce_vector(f, r, error)
    call require(error == '', 'reduce general residual')
    call general%reduce_matrix(tangent, reduced, error)
    call require(error == '', 'reduce general tangent')
    dense = csr_to_dense(reduced)
    call general%expand(q+1d0, x, error)
    x = x-target
    call require(abs(r(1)-dot_product(x,f)) < 1d-11, &
        'general residual virtual work')
    call require(abs(dense(1,1)-dot_product(x,matmul(a,x))) < 1d-11, &
        'general reduced tangent energy')
    c(2,:) = 2d0*c(1,:)
    equations = dense_to_csr(c)
    call general%initialize_equations(equations, [1d0,2d0,-1d0], error)
    call require(len(error) > 0, 'reject dependent equations')
    call general%expand(q, x, error)
    call require(error == '' .and. maxval(abs(x-target)) < 1d-11, &
        'failed general initialization preserves manager')

    call empty%initialize_relations(2, [integer ::], [real(real64) ::], &
        [1], [integer ::], [real(real64) ::], error)
    call require(error == '', 'initialize unconstrained manager')
    call empty%expand([2d0,3d0], x, error)
    call require(error == '' .and. all(x == [2d0,3d0]), &
        'unconstrained identity transform')
    call empty%initialize_relations(2, [1,2], [2d0,3d0], &
        [1,1,1], [integer ::], [real(real64) ::], error)
    call require(error == '' .and. empty%free_size() == 0, &
        'initialize fully constrained manager')
    call empty%expand([real(real64) ::], x, error)
    call require(error == '' .and. all(x == [2d0,3d0]), &
        'fully constrained expansion')
contains
    subroutine require(condition, message)
        !! Report and terminate on a failed test assertion.
        logical, intent(in) :: condition
            !! True when the assertion passes.
        character(*), intent(in) :: message
            !! Description of the failed assertion.
        if (.not. condition) then
            write(*, '(a)') 'FAIL: ' // message
            error stop 1
        end if
    end subroutine
end program
