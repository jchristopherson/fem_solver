! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program mixed_hyperelastic
    !! Solve a body-loaded, nearly incompressible Mooney--Rivlin triangle.
    use iso_fortran_env, only : real64, int64
    use fem_kernel, only : cell_triangle6, constraint_manager, &
        csr_gmres_solver, newton_solver, nonlinear_solver_info
    use fem_physics, only : mixed_hyperelastic_problem, &
        mixed_hyperelastic_dofs, plane_strain
    implicit none
    type(mixed_hyperelastic_problem) :: problem
    type(constraint_manager) :: constraints
    type(csr_gmres_solver) :: linear
    type(newton_solver) :: newton
    type(nonlinear_solver_info) :: info
    integer, allocatable :: pressure_dofs(:), masters(:), row_ptr(:)
    real(real64), allocatable :: x(:), weights(:)
    integer :: n, i
    integer, parameter :: fixed(6) = [1,2,3,4,7,8]
    real(real64), parameter :: offsets(6) = 0d0
    character(:), allocatable :: error

    allocate(problem%model%coordinates(3,6),problem%model%node_ids(6))
    allocate(problem%model%cell_ids(1),problem%model%cell_types(1))
    allocate(problem%model%offsets(2),problem%model%connectivity(6))
    problem%model%coordinates = reshape([ &
        0d0,0d0,0d0, 1d0,0d0,0d0, 0d0,1d0,0d0, &
        0.5d0,0d0,0d0, 0.5d0,0.5d0,0d0, 0d0,0.5d0,0d0],[3,6])
    problem%model%node_ids = [(int(i,int64),i=1,6)]
    problem%model%cell_ids = 1_int64
    problem%model%cell_types = cell_triangle6
    problem%model%offsets = [1,7]
    problem%model%connectivity = [1,2,3,4,5,6]
    problem%dimension = 2
    problem%formulation = plane_strain
    problem%pressure_scale = 2d0
    problem%body_force = [0.05d0,0d0,0d0]
    allocate(problem%materials(1))
    problem%materials(1)%c10 = 0.8d0
    problem%materials(1)%c01 = 0.2d0
    problem%materials(1)%bulk_modulus = 2000d0
    call mixed_hyperelastic_dofs(problem%model,2,pressure_dofs,n,error)
    if (len(error) /= 0) error stop error
    allocate(x(n),row_ptr(size(fixed)+1),masters(0),weights(0))
    x = 0d0
    row_ptr = 1
    call constraints%initialize_relations( &
        n, &
        fixed, &
        offsets, &
        row_ptr, &
        masters, &
        weights, &
        error &
    )
    if (len(error) /= 0) error stop error
    call newton%solve(problem,linear,constraints,x,info,error)
    if (len(error) /= 0) error stop error
    print '(a,es12.4)', 'Maximum displacement component: ', &
        maxval(abs(x(:12)))
    print '(a,es12.4)', 'Maximum pressure magnitude: ', &
        problem%pressure_scale*maxval(abs(x(13:)))
end program
