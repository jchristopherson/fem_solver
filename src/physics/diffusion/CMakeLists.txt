set(FEM_PHYSICS_DIFFUSION_SOURCES
    ${CMAKE_CURRENT_SOURCE_DIR}/fem_diffusion.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/fem_diffusion_nonlinear.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/fem_diffusion_transient.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/fem_diffusion_neumann.f90
    PARENT_SCOPE
)
