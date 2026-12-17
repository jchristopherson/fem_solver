add_subdirectory(electrostatics)
add_subdirectory(electrical)
add_subdirectory(thermal)
add_subdirectory(structural)

set(FEM_POST_PROCESSING_APPLICATION_SOURCES
    ${CMAKE_CURRENT_SOURCE_DIR}/fem_post_processing.f90
    ${FEM_ELECTROSTATICS_POST_PROCESSING_SOURCES}
    ${FEM_ELECTRICAL_POST_PROCESSING_SOURCES}
    ${FEM_THERMAL_POST_PROCESSING_SOURCES}
    ${FEM_STRUCTURAL_POST_PROCESSING_SOURCES}
    PARENT_SCOPE
)
