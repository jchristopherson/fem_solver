add_subdirectory(electrostatics)
add_subdirectory(structural)
add_subdirectory(thermal)

set(FEM_APPLICATION_SOURCES
    ${CMAKE_CURRENT_SOURCE_DIR}/fem_linear_analysis.f90
    ${FEM_ELECTROSTATICS_APPLICATION_SOURCES}
    ${FEM_STRUCTURAL_APPLICATION_SOURCES}
    ${FEM_THERMAL_APPLICATION_SOURCES}
    ${CMAKE_CURRENT_SOURCE_DIR}/fem_application.f90
    PARENT_SCOPE
)