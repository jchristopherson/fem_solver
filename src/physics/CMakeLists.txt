set(FEM_PHYSICS_SOURCES
    ${CMAKE_CURRENT_SOURCE_DIR}/diffusion/fem_diffusion.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/diffusion/fem_diffusion_nonlinear.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/diffusion/fem_diffusion_neumann.f90
    ${CMAKE_CURRENT_SOURCE_DIR}/fem_physics.f90
    PARENT_SCOPE
)