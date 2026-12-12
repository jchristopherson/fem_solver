add_subdirectory(heat_transfer)
add_subdirectory(electrical)
add_subdirectory(diffusion)
add_subdirectory(elasticity)

set(FEM_PHYSICS_SOURCES
    ${FEM_PHYSICS_HEAT_TRANSFER_SOURCES}
    ${FEM_PHYSICS_ELECTRICAL_SOURCES}
    ${FEM_PHYSICS_DIFFUSION_SOURCES}
    ${FEM_PHYSICS_ELASTICITY_SOURCES}
    ${CMAKE_CURRENT_SOURCE_DIR}/fem_physics.f90
    PARENT_SCOPE
)
