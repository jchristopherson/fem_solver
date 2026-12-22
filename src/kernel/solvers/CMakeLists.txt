# PARDISO is far faster than LINALG's portable factorization for solid meshes,
# but LINALG builds it only on request.
if(LINALG_ENABLE_MKL_PARDISO)
    set(FEM_SPARSE_FACTORS fem_sparse_factors_pardiso.f90)
else()
    set(FEM_SPARSE_FACTORS fem_sparse_factors_native.f90)
endif()

set(FEM_KERNEL_SOLVERS_SOURCES
    ${CMAKE_CURRENT_SOURCE_DIR}/fem_linear_solvers.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/fem_modal.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/fem_nonlinear_solvers.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/fem_generalized_alpha.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/fem_bdf_dynamics.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/${FEM_SPARSE_FACTORS}
    ${CMAKE_CURRENT_SOURCE_DIR}/fem_iteration_factors.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/fem_direct_solver.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/fem_structural_bdf_solver.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/fem_direct_ode_solver.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/fem_ggl_dynamics.f90
    PARENT_SCOPE
)
