! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module example_nonlinear_material
    !! A memoryless conductivity k(u)=2+u for the nonlinear example.
    use iso_fortran_env, only : real64, int64
    use fem_physics, only : nonlinear_diffusion_data
    implicit none
    type, extends(nonlinear_diffusion_data) :: conductivity
        !! State-dependent isotropic conductivity.
    contains
        procedure :: evaluate => evaluate_conductivity
    end type
contains
    subroutine evaluate_conductivity(this, position, time, cell_index, &
        cell_id, state, value, derivative, error)
        !! Evaluate k and its derivative at a trial quadrature point.
        class(conductivity), intent(in) :: this
            !! Material object; this example needs no stored parameters.
        real(real64), intent(in) :: position(3)
            !! Physical position, unused by this material.
        real(real64), intent(in) :: time
            !! Evaluation time, unused by this material.
        integer, intent(in) :: cell_index
            !! Mesh cell position, unused by this material.
        integer(int64), intent(in) :: cell_id
            !! External cell ID, unused by this material.
        real(real64), intent(in) :: state
            !! Interpolated trial value of u.
        real(real64), intent(out) :: value
            !! Conductivity k(u).
        real(real64), intent(out) :: derivative
            !! Exact derivative dk/du used by Newton's method.
        character(:), allocatable, intent(out) :: error
            !! Empty on success.

        ! The solver may evaluate rejected line-search trials, so evaluating
        ! the material must not commit or mutate material state.
        value = 2d0+state
        derivative = 1d0
        error = ''
    end subroutine
end module

program nonlinear_diffusion
    !! Solve -div((2+u) grad u)=-1 on the unit square.
    !! With u=0 at x=0, u=1 at x=1 and zero flux on the other sides,
    !! the exact solution is u=x.
    use iso_fortran_env, only : real64, int64
    use fem_kernel, only : mesh, cell_triangle, constraint_manager, &
        csr_gmres_solver, newton_solver, nonlinear_solver_info, &
        nodal_field, vtu_writer
    use fem_physics, only : nonlinear_diffusion_problem, &
        constant_diffusion_data
    use example_nonlinear_material, only : conductivity
    implicit none
    type(nonlinear_diffusion_problem) :: problem
    type(constant_diffusion_data) :: source
    type(conductivity) :: material
    type(constraint_manager) :: constraints
    type(csr_gmres_solver) :: linear
    type(newton_solver) :: newton
    type(nonlinear_solver_info) :: info
    type(nodal_field) :: fields(1)
    type(vtu_writer) :: writer
    real(real64) :: solution(9)
    integer :: i, j, c, p, a, arg_status
    character(1024) :: filename
    character(:), allocatable :: error

    ! Build a 2-by-2 triangular mesh. Node numbers here are both array
    ! positions and external IDs; connectivity always uses array positions.
    allocate(problem%model%coordinates(3,9))
    do j = 0, 2
        do i = 0, 2
            a = 1+i+3*j
            problem%model%coordinates(:,a) = [i/2d0,j/2d0,0d0]
        end do
    end do
    problem%model%node_ids = [(int(i,int64),i=1,9)]
    problem%model%cell_ids = [(int(i,int64),i=1,8)]
    problem%model%cell_types = [(cell_triangle,i=1,8)]
    allocate(problem%model%offsets(9),problem%model%connectivity(24))
    c = 0
    p = 1
    do j = 0, 1
        do i = 0, 1
            a = 1+i+3*j
            c = c+1
            problem%model%offsets(c) = p
            problem%model%connectivity(p:p+2) = [a,a+1,a+4]
            p = p+3
            c = c+1
            problem%model%offsets(c) = p
            problem%model%connectivity(p:p+2) = [a,a+4,a+3]
            p = p+3
        end do
    end do
    problem%model%offsets(9) = p

    ! The problem owns copies of its material and source. No natural
    ! conditions are specified, so the top and bottom have zero natural flux.
    source%value = -1d0
    allocate(problem%conductivity,source=material)
    allocate(problem%source,source=source)
    problem%field_name = 'u'

    ! Fix the six nodes on x=0 and x=1. Each relation has no master DOFs:
    ! the repeated row offsets encode an empty list for each fixed value.
    call constraints%initialize_relations(9,[1,3,4,6,7,9], &
        [0d0,1d0,0d0,1d0,0d0,1d0],[1,1,1,1,1,1,1], &
        [integer ::],[real(real64) ::],error)
    call check(error)

    ! Newton projects this initial guess onto the prescribed values.
    ! Line search is enabled by default; GMRES solves each tangent system.
    solution = 0d0
    linear%relative_tolerance = 1d-12
    call newton%solve(problem,linear,constraints,solution,info,error)
    call check(error)
    if (.not. info%converged .or. &
        maxval(abs(solution-problem%model%coordinates(1,:))) > 1d-8) &
        error stop 'Nonlinear solution is incorrect'

    ! Write the nodal solution for visualization. The optional argument
    ! selects the output path; the writer replaces an existing file there.
    fields(1)%name = 'u'
    fields(1)%values = solution
    filename = 'nonlinear_diffusion.vtu'
    if (command_argument_count() > 0) then
        call get_command_argument(1,filename,status=arg_status)
        if (arg_status /= 0 .or. len_trim(filename) == 0) &
            error stop 'Invalid output file argument'
    end if
    call writer%write(trim(filename),problem%model,error,fields)
    call check(error)
    write(*,'(a,a)') 'Wrote ',trim(filename)
contains
! ------------------------------------------------------------------------------
    subroutine check(message)
        !! Stop the example if an API call reports an error.
        character(*), intent(in) :: message
            !! Empty on success, otherwise a diagnostic.
        if (len(message) /= 0) error stop message
    end subroutine
end program
