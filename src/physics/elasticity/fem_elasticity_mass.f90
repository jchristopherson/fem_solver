! Copyright (c) 2026 Jason Christopherson
! SPDX-License-Identifier: MIT
module fem_elasticity_mass
    !! Consistent vector-valued reference mass for structural dynamics.
    use iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use linalg_sparse, only : csr_matrix, create_empty_csr_matrix, size
    use fem_mesh, only : mesh, cell_dimension
    use fem_diffusion, only : scalar_diffusion_data, assemble_diffusion_capacity
    implicit none
    private
    public :: assemble_elasticity_mass
contains
! ------------------------------------------------------------------------------
    subroutine assemble_elasticity_mass(model, density, dimension, time, &
        matrix, error, thickness, volume_degree)
        !! Assemble integral(rho*N_i*N_j) for each displacement component.
        type(mesh), intent(in) :: model
            !! Supported reference planar or solid mesh.
        class(scalar_diffusion_data), intent(in) :: density
            !! Positive finite mass density per reference volume.
        integer, intent(in) :: dimension
            !! Number of displacement components, either two or three.
        real(real64), intent(in) :: time
            !! Time passed to the density evaluator.
        type(csr_matrix), intent(out) :: matrix
            !! Unconstrained consistent mass matrix; empty on failure.
        character(:), allocatable, intent(out) :: error
            !! Empty on success, otherwise a diagnostic.
        real(real64), optional, intent(in) :: thickness
            !! Positive reference thickness in 2D; defaults to one.
        integer, optional, intent(in) :: volume_degree
            !! Volume quadrature degree, as for diffusion capacity.
        type(csr_matrix) :: scalar, result
        real(real64) :: scale
        integer :: i, j, p, k, row, n, topological_dimension
        integer(int64) :: count

        error = ''
        if (dimension /= 2 .and. dimension /= 3) then
            error = 'Elasticity mass dimension must be 2 or 3'
            return
        end if
        scale = 1d0
        if (present(thickness)) then
            if (dimension /= 2) then
                error = 'Thickness applies only to planar elasticity'
                return
            end if
            scale = thickness
        end if
        if (.not. ieee_is_finite(scale) .or. scale <= 0d0) then
            error = 'Elasticity mass thickness must be finite and positive'
            return
        end if
        call model%validate(error)
        if (len(error) /= 0) return
        topological_dimension = 0
        do i = 1, size(model%cell_types)
            topological_dimension = max(topological_dimension, &
                cell_dimension(model%cell_types(i)))
        end do
        if (topological_dimension /= dimension) then
            error = 'Elasticity mass dimension does not match the mesh'
            return
        end if
        call assemble_diffusion_capacity(model,density,time,scalar,error, &
            volume_degree)
        if (len(error) /= 0) return
        n = size(scalar,1)
        count = int(size(scalar%values),int64)*dimension
        if (n > (huge(n)-1)/dimension .or. count >= int(huge(n),int64)) then
            error = 'Elasticity mass exceeds integer capacity'
            return
        end if
        result = create_empty_csr_matrix(dimension*n,dimension*n,int(count))
        k = 0
        result%row_indices(1) = 1
        do i = 1, n
            do j = 1, dimension
                row = dimension*(i-1)+j
                do p = scalar%row_indices(i),scalar%row_indices(i+1)-1
                    k = k+1
                    result%column_indices(k) = &
                        dimension*(scalar%column_indices(p)-1)+j
                    result%values(k) = scale*scalar%values(p)
                end do
                result%row_indices(row+1) = k+1
            end do
        end do
        if (.not. all(ieee_is_finite(result%values))) then
            error = 'Elasticity mass entries are not finite'
            return
        end if
        matrix = result
    end subroutine
end module
