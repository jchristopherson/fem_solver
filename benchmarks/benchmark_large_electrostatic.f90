! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program benchmark_large_electrostatic
    !! Benchmark a large Q4 capacitor and its reduced GMRES matrix operator.
    use iso_fortran_env, only : real64
    use omp_lib, only : omp_get_num_threads
    use linalg_sparse, only : csr_matrix, matmul
    use linalg_iterative_solvers, only : csr_operator
    use fem_kernel, only : constraint_manager, csr_gmres_solver, &
        iterative_solver_info, cell_quadrilateral
    use fem_physics, only : electrostatic_problem, constant_diffusion_data, &
        assemble_electrostatic_potential
    use benchmark_common
    implicit none
    integer, parameter :: repetitions = 200
    type(electrostatic_problem) :: problem
    type(constraint_manager) :: constraints
    type(csr_gmres_solver) :: solver
    type(iterative_solver_info) :: info
    type(csr_matrix) :: matrix, reduced
    type(csr_operator) :: operator
    real(real64), allocatable :: rhs(:), values(:), zero(:), offset(:)
    real(real64), allocatable :: reduced_rhs(:), coordinates(:), potential(:)
    real(real64), allocatable :: x(:), y(:), expected(:)
    logical, allocatable :: mask(:)
    real(real64) :: t, assembly, reduction, solve, expansion, products
    real(real64) :: potential_error, product_error
    character(:), allocatable :: error
    integer :: n, nf, i, p, iteration, team_size

    n = benchmark_size(320,1024)
    if (n < 2) error stop 'Large electrostatic benchmark requires size >= 2'
    call make_grid(problem%model,n,n,1,cell_quadrilateral)
    problem%field_name = 'potential'
    allocate(problem%permittivity,source=constant_diffusion_data(1d0))
    allocate(problem%charge_density,source=constant_diffusion_data(0d0))
    mask = problem%model%coordinates(1,:) == 0d0 .or. &
        problem%model%coordinates(1,:) == 1d0
    values = problem%model%coordinates(1,:)
    call fixed_constraints(mask,values,constraints)
    nf = constraints%free_size()
    solver%relative_tolerance = 1d-11
    solver%max_matvecs = 5000
    solver%use_ilut = .true.
    call print_header('large_electrostatic',n,size(problem%model%node_ids), &
        size(problem%model%cell_ids))
    team_size = 1
    !$omp parallel
    !$omp single
    team_size = omp_get_num_threads()
    !$omp end single
    !$omp end parallel
    write(*,'(a,i0)') 'omp_probe_team_size=',team_size
    t = timestamp()
    call assemble_electrostatic_potential(problem,0d0,matrix,rhs,error)
    call check(error)
    assembly = timestamp()-t
    t = timestamp()
    allocate(zero(nf),source=0d0)
    call constraints%expand(zero,offset,error)
    call check(error)
    call constraints%reduce_matrix(matrix,reduced,error)
    call check(error)
    call constraints%reduce_vector(rhs-matmul(matrix,offset),reduced_rhs,error)
    call check(error)
    reduction = timestamp()-t

    operator = csr_operator(reduced)
    allocate(x(nf),y(nf),expected(nf))
    do i = 1, nf
        x(i) = 1d0 + 0.1d0*sin(real(i,real64))
        expected(i) = 0d0
        do p = reduced%row_indices(i), reduced%row_indices(i+1)-1
            expected(i) = expected(i) + reduced%values(p)* &
                (1d0 + 0.1d0*sin(real(reduced%column_indices(p),real64)))
        end do
    end do
    call operator%apply(x,y)
    t = timestamp()
    do iteration = 1, repetitions
        call operator%apply(x,y)
    end do
    products = timestamp()-t
    product_error = maxval(abs(y-expected))
    call require(product_error < 1d-12, 'CSR operator check failed')

    t = timestamp()
    call solver%solve(reduced,reduced_rhs,coordinates,info,error)
    call check(error)
    solve = timestamp()-t
    t = timestamp()
    call constraints%expand(coordinates,potential,error)
    call check(error)
    expansion = timestamp()-t
    potential_error = maxval(abs(potential-values))
    call require(potential_error < 1d-7, &
        'Large electrostatic benchmark failed analytical solution check')
    call print_time('assembly_including_finalize',assembly)
    call print_time('constraint_reduction',reduction)
    call print_time('operator_products',products)
    call print_time('solver_including_ilut_setup',solve)
    call print_time('solution_expansion',expansion)
    write(*,'(a,i0)') 'free_equations=',nf
    write(*,'(a,i0)') 'full_nnz=',size(matrix%values)
    write(*,'(a,i0)') 'reduced_nnz=',size(reduced%values)
    write(*,'(a,i0)') 'operator_repetitions=',repetitions
    write(*,'(a,i0)') 'solver_matvecs=',info%matvecs
    write(*,'(a,es16.8)') 'solver_residual_norm=',info%residual_norm
    write(*,'(a,es16.8)') 'max_operator_error=',product_error
    write(*,'(a,es16.8)') 'max_potential_error=',potential_error
end program
