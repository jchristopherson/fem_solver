! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
program fem_shell_mass_tests
    !! Verify physical shell inertia and reject invalid director geometry.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use linalg_sparse, only : csr_matrix, csr_to_dense, dense_to_csr
    use diffeq, only : bdf
    use fem_kernel, only : mesh, cell_quadrilateral8, reference_element, &
        create_element, constraint_manager, csr_gmres_solver, newton_solver, &
        generalized_alpha_options, generalized_alpha_info, &
        integrate_generalized_alpha, integrate_bdf_dynamics
    use fem_physics, only : assemble_shell_mass_3d, beam_dynamic_problem
    implicit none
    type(mesh) :: model
    type(csr_matrix) :: mass
    class(reference_element), allocatable :: element
    real(real64), allocatable :: nodes(:,:), dense(:,:)
    real(real64) :: directors(3,8), velocity(48), expected, h, rho, c, s, a
    character(:), allocatable :: error
    integer :: i, axis, p

    call create_element(cell_quadrilateral8,element,error)
    call require(error == '', 'create shell reference element')
    call element%reference_nodes(nodes)
    allocate(model%coordinates(3,8))
    do i = 1, 8
        model%coordinates(:,i) = &
            [nodes(1,i),nodes(2,i),0.5d0*nodes(1,i)**2]
    end do
    model%node_ids = [(int(i,int64),i=1,8)]
    model%cell_ids = [1_int64]
    model%cell_types = [cell_quadrilateral8]
    model%offsets = [1,9]
    model%connectivity = [(i,i=1,8)]
    do i = 1, 8
        directors(:,i) = [0d0,0d0,1d0]
    end do
    h = 0.2d0
    rho = 3d0
    call assemble_shell_mass_3d(model,directors,[h],[rho],mass,error)
    call require(error == '', 'assemble curved shell inertia: '//error)
    dense = csr_to_dense(mass)
    call require(maxval(abs(dense-transpose(dense))) < 1d-12, &
        'shell consistent mass is symmetric')
    do axis = 1, 3
        velocity = 0d0
        do i = 1, 8
            velocity(6*(i-1)+axis) = 1d0
        end do
        expected = 4d0*rho*h
        call require(abs(dot_product(velocity,matmul(dense,velocity))- &
            expected) < 1d-12, 'rigid translation recovers physical mass')
    end do
    velocity = 0d0
    do i = 1, 8
        p = 6*(i-1)
        velocity(p+1) = model%coordinates(3,i)
        velocity(p+3) = -model%coordinates(1,i)
        velocity(p+5) = 1d0
    end do
    expected = rho*h*(4d0/3d0+1d0/5d0+h*h/3d0)
    call require(abs(dot_product(velocity,matmul(dense,velocity))- &
        expected) < 1d-12, 'curved shell rigid rotation includes rotary inertia')
    velocity = 0d0
    do i = 1, 8
        velocity(6*i) = 1d0
    end do
    call require(maxval(abs(matmul(dense,velocity))) < 1d-14, &
        'physical drilling rotation has no inertia')
    call test_mass_rank(dense)
    call test_massless_dynamics(mass,dense(1,1))
    call test_frame_indifference(model,directors,h,rho,dense)

    c = 0.8d0
    s = 0.6d0
    a = c-1d0
    do i = 1, 8
        model%coordinates(:,i) = [nodes(1,i),nodes(2,i),0d0]
        directors(:,i) = [0d0,s*nodes(1,i),1d0+a*nodes(1,i)**2]
    end do
    call assemble_shell_mass_3d(model,directors,[h],[rho],mass,error)
    call require(error == '', 'assemble varying-director inertia: '//error)
    dense = csr_to_dense(mass)
    velocity = 0d0
    do i = 1, 8
        velocity(6*(i-1)+1) = 1d0
    end do
    expected = rho*h*4d0*(2d0+c)/3d0
    call require(abs(dot_product(velocity,matmul(dense,velocity))- &
        expected) < 1d-12, 'varying directors set physical volume')
    velocity = 0d0
    do i = 1, 8
        velocity(6*(i-1)+4) = 1d0
    end do
    expected = rho*h**3/12d0*4d0*(1d0+(3d0*a+s*s)/3d0+ &
        (3d0*a*a+a*s*s)/5d0+a**3/7d0)
    call require(abs(dot_product(velocity,matmul(dense,velocity))- &
        expected) < 1d-12, 'varying directors give physical rotary inertia')
    velocity = 0d0
    do i = 1, 8
        velocity(6*(i-1)+4:6*i) = directors(:,i)
    end do
    call require(maxval(abs(matmul(dense,velocity))) < 1d-14, &
        'each nodal director defines a massless drilling direction')

    do i = 1, 8
        directors(:,i) = [-s*nodes(1,i),0d0,1d0+a*nodes(1,i)**2]
    end do
    call assemble_shell_mass_3d(model,directors,[5d0],[rho],mass,error)
    call require(index(error,'inverted') > 0, &
        'reject inversion through thickness despite valid midsurface')
    do i = 1, 8
        directors(:,i) = [0d0,s*nodes(1,i),1d0+a*nodes(1,i)**2]
    end do
    directors = -directors
    call assemble_shell_mass_3d(model,directors,[h],[rho],mass,error)
    call require(index(error,'inverted') > 0, 'reject reversed directors')
    directors(:,1) = 0d0
    call assemble_shell_mass_3d(model,directors,[h],[rho],mass,error)
    call require(index(error,'unit') > 0, 'reject non-unit directors')
    directors(:,1) = -[0d0,s*nodes(1,1),1d0+a*nodes(1,1)**2]
    call assemble_shell_mass_3d(model,directors,[0d0],[rho],mass,error)
    call require(index(error,'positive') > 0, 'reject zero thickness')
    call assemble_shell_mass_3d(model,directors,[h],[-rho],mass,error)
    call require(index(error,'positive') > 0, 'reject negative density')
    directors(1,1) = ieee_value(0d0,ieee_quiet_nan)
    call assemble_shell_mass_3d(model,directors,[h],[rho],mass,error)
    call require(index(error,'finite') > 0, 'reject nonfinite directors')
    call test_multiple_cells(nodes)
contains
! ------------------------------------------------------------------------------
    subroutine test_frame_indifference(original, directors, thickness, density, &
        original_mass)
        !! Check shell inertia after a rigid rotation and translation of geometry.
        type(mesh), intent(in) :: original
            !! Curved reference shell mesh.
        real(real64), intent(in) :: directors(:,:)
            !! Original unit nodal directors.
        real(real64), intent(in) :: thickness
            !! Uniform shell thickness.
        real(real64), intent(in) :: density
            !! Uniform shell density.
        real(real64), intent(in) :: original_mass(:,:)
            !! Original consistent mass matrix.
        type(mesh) :: rotated
        type(csr_matrix) :: matrix
        real(real64) :: rotation(3,3), transformed(3,3), dirs(3,8)
        real(real64), allocatable :: actual(:,:)
        character(:), allocatable :: message
        integer :: i, j

        rotation = reshape([-10d0,10d0,5d0, 2d0,-5d0,14d0, &
            11d0,10d0,2d0],[3,3])/15d0
        rotated = original
        do i = 1, 8
            rotated%coordinates(:,i) = &
                matmul(rotation,original%coordinates(:,i))+[1000d0,-2000d0,3000d0]
            dirs(:,i) = matmul(rotation,directors(:,i))
        end do
        call assemble_shell_mass_3d(rotated,dirs,[thickness],[density],matrix,message)
        call require(message == '', 'rotated shell inertia: '//message)
        actual = csr_to_dense(matrix)
        do i = 0, 15
            do j = 0, 15
                transformed = matmul(rotation,matmul( &
                    original_mass(3*i+1:3*i+3,3*j+1:3*j+3),transpose(rotation)))
                call require(maxval(abs(actual(3*i+1:3*i+3,3*j+1:3*j+3)- &
                    transformed)) < 1d-11, 'shell mass frame invariance')
            end do
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_mass_rank(matrix)
        !! Check that only the eight flat-shell drilling modes lack inertia.
        real(real64), intent(in) :: matrix(:,:)
            !! Consistent mass for a shell with parallel z directors.
        real(real64) :: factor(40,40), value, scale
        integer :: active(40), i, j, k, node, component, count

        count = 0
        do node = 1, 8
            call require(maxval(abs(matrix(:,6*node))) < 1d-14, &
                'each drilling column has zero physical mass')
            do component = 1, 5
                count = count+1
                active(count) = 6*(node-1)+component
            end do
        end do
        scale = maxval(abs(matrix))
        factor = 0d0
        do i = 1, count
            do j = 1, i
                value = matrix(active(i),active(j))/scale
                do k = 1, j-1
                    value = value-factor(i,k)*factor(j,k)
                end do
                if (i == j) then
                    call require(value > 1d-14, &
                        'non-drilling mass is positive definite')
                    factor(i,j) = sqrt(value)
                else
                    factor(i,j) = value/factor(j,j)
                end if
            end do
        end do
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_massless_dynamics(shell_mass, translational_mass)
        !! Exercise physical shell mass with an analytical massless-coordinate DAE.
        !! The spring matrix here is synthetic; it is not shell stiffness.
        type(csr_matrix), intent(in) :: shell_mass
            !! Consistent shell mass, with a massless sixth coordinate.
        real(real64), intent(in) :: translational_mass
            !! First diagonal entry of the full mass matrix.
        type(beam_dynamic_problem) :: spring
        type(constraint_manager) :: constraints
        type(csr_gmres_solver) :: linear
        type(newton_solver) :: newton
        type(generalized_alpha_options) :: options
        type(generalized_alpha_info) :: info
        type(bdf) :: solver
        real(real64) :: stiffness(48,48), u(48), v(48), a0(48), omega, coupling
        real(real64), allocatable :: times(:), us(:,:), vs(:,:), acc(:,:)
        integer :: i, slaves(47), row_ptr(48)
        real(real64) :: offsets(47)
        character(:), allocatable :: message

        call require(translational_mass > 0d0, 'positive active shell mass')
        omega = 2d0
        coupling = 0.5d0
        stiffness = 0d0
        stiffness(1,1) = translational_mass*omega**2+coupling**2
        stiffness(1,6) = -coupling
        stiffness(6,1) = -coupling
        stiffness(6,6) = 1d0
        spring%stiffness = dense_to_csr(stiffness)
        allocate(spring%load(48),source=0d0)
        slaves = [(i,i=2,5),6,(i,i=7,48)]
        offsets = 0d0
        row_ptr = 2
        row_ptr(:5) = 1
        row_ptr(48) = 2
        call constraints%initialize_relations(48,slaves,offsets,row_ptr,[1], &
            [coupling],message)
        call require(message == '', 'shell DAE constraints: '//message)
        u = 0d0
        v = 0d0
        a0 = 0d0
        u(1) = 1d0
        u(6) = coupling
        a0(1) = -omega**2
        a0(6) = coupling*a0(1)
        linear%relative_tolerance = 1d-12
        newton%absolute_tolerance = 1d-11
        options%adaptive = .false.
        options%step = 1d0/256d0
        call integrate_generalized_alpha(spring,shell_mass,constraints,linear, &
            newton,options,[0d0,0.5d0],u,v,a0,times,us,vs,acc,info,message)
        call require(message == '', 'massless generalized-alpha: '//message)
        call require(abs(us(1,size(times))-cos(1d0)) < 1d-5 .and. &
            maxval(abs(us(6,:)-coupling*us(1,:))) < 1d-10, &
            'generalized-alpha massless-coordinate trajectory')
        call solver%set_absolute_tolerance(1d-10)
        call solver%set_relative_tolerance(1d-9)
        call integrate_bdf_dynamics(spring,shell_mass,constraints,solver, &
            [0d0,0.5d0],u,v,times,us,vs,message)
        call require(message == '', 'massless BDF: '//message)
        call require(abs(us(1,size(times))-cos(1d0)) < 1d-6 .and. &
            maxval(abs(us(6,:)-coupling*us(1,:))) < 1d-8, &
            'BDF massless-coordinate trajectory')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine test_multiple_cells(reference_nodes)
        !! Check assembly and per-cell inertia on disconnected shell cells.
        real(real64), intent(in) :: reference_nodes(:,:)
            !! Q8 reference coordinates in connectivity order.
        type(mesh) :: cells
        type(csr_matrix) :: matrix
        real(real64) :: dirs(3,16), velocity(96)
        real(real64), allocatable :: result(:,:)
        character(:), allocatable :: message
        integer :: i, cell, node

        allocate(cells%coordinates(3,16))
        do cell = 1, 2
            do i = 1, 8
                node = (cell-1)*8+i
                cells%coordinates(:,node) = &
                    [reference_nodes(1,i)+3d0*(cell-1),reference_nodes(2,i),0d0]
                dirs(:,node) = [0d0,0d0,1d0]
            end do
        end do
        cells%node_ids = [(int(i,int64),i=1,16)]
        cells%cell_ids = [1_int64,2_int64]
        cells%cell_types = [cell_quadrilateral8,cell_quadrilateral8]
        cells%offsets = [1,9,17]
        cells%connectivity = [(i,i=1,16)]
        call assemble_shell_mass_3d(cells,dirs,[0.1d0,0.2d0], &
            [2d0,3d0],matrix,message)
        call require(message == '', 'assemble per-cell shell mass: '//message)
        result = csr_to_dense(matrix)
        do cell = 1, 2
            velocity = 0d0
            do i = 1, 8
                velocity(6*((cell-1)*8+i-1)+1) = 1d0
            end do
            if (cell == 1) then
                call require(abs(dot_product(velocity,matmul(result,velocity))- &
                    0.8d0) < 1d-12, 'first shell cell mass')
            else
                call require(abs(dot_product(velocity,matmul(result,velocity))- &
                    2.4d0) < 1d-12, 'second shell cell mass')
            end if
        end do
        call assemble_shell_mass_3d(cells,dirs,[0.1d0,0.2d0,0.3d0], &
            [2d0],matrix,message)
        call require(index(message,'per cell') > 0, &
            'reject inconsistent per-cell properties')
    end subroutine
! ------------------------------------------------------------------------------
    subroutine require(condition, message)
        !! Fail the test with a diagnostic when a condition is false.
        logical, intent(in) :: condition
            !! Test assertion.
        character(*), intent(in) :: message
            !! Failure description.
        if (.not. condition) then
            write(*,'(a)') 'FAIL: '//message
            error stop 1
        end if
    end subroutine
end program
