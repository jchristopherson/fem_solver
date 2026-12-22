set(FEM_KERNEL_CONSTRAINTS_SOURCES
    ${CMAKE_CURRENT_SOURCE_DIR}/fem_boundary_conditions.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/fem_dirichlet.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/fem_constraints.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/fem_ties.f90
    PARENT_SCOPE
)
