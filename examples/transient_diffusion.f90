! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program transient_diffusion
    !! Decay of a single free nodal value on a unit square.
    use iso_fortran_env, only : real64, int64
    use diffeq, only : bdf
    use fem_kernel, only : cell_quadrilateral, constraint_manager
    use fem_physics, only : transient_diffusion_problem, &
        solve_transient_diffusion, constant_diffusion_data
    implicit none
    type(transient_diffusion_problem) :: problem
    type(constraint_manager) :: constraints
    type(bdf) :: integrator
    real(real64), allocatable :: times(:), values(:,:)
    character(:), allocatable :: error
    integer :: i

    ! Unit square Q1 cell. External IDs differ from connectivity positions.
    problem%model%coordinates = reshape([0d0,0d0,0d0, 1d0,0d0,0d0, &
        1d0,1d0,0d0, 0d0,1d0,0d0],[3,4])
    problem%model%node_ids = [10_int64,20_int64,30_int64,40_int64]
    problem%model%cell_ids = [100_int64]
    problem%model%cell_types = [cell_quadrilateral]
    problem%model%offsets = [1,5]
    problem%model%connectivity = [1,2,3,4]
    problem%field_name = 'temperature'
    allocate(problem%capacity,source=constant_diffusion_data(1d0))
    allocate(problem%conductivity,source=constant_diffusion_data(1d0))
    allocate(problem%source,source=constant_diffusion_data(0d0))

    ! Fix three nodes at zero; the remaining independent value begins at one.
    call constraints%initialize_relations(4,[2,3,4],[0d0,0d0,0d0], &
        [1,1,1,1],[integer ::],[real(real64) ::],error)
    call check(error)
    call integrator%set_relative_tolerance(1d-8)
    call integrator%set_absolute_tolerance(1d-9)

    ! More than two times request interpolation exactly at these points.
    ! Two endpoints instead return every accepted BDF integration point.
    call solve_transient_diffusion(problem,constraints, &
        [0d0,0.05d0,0.1d0,0.2d0],[1d0,0d0,0d0,0d0],integrator, &
        times,values,error)
    call check(error)
    do i = 1, size(times)
        ! For this mesh the reduced capacity is 1/9 and stiffness is 2/3.
        if (abs(values(1,i)-exp(-6d0*times(i))) > 3d-5) &
            error stop 'Transient solution does not match the analytical decay'
        write(*,'(2(es16.8,1x))') times(i),values(1,i)
    end do
contains
    subroutine check(message)
        !! Stop if an operation reports an error.
        character(*), intent(in) :: message
            !! Empty on success.
        if (len(message) /= 0) error stop message
    end subroutine
end program
