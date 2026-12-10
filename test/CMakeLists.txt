add_executable(fem_mesh_io_tests fem_mesh_io_tests.f90)
target_link_libraries(fem_mesh_io_tests PRIVATE ${PROJECT_NAME})
add_test(
    NAME fem_mesh_io
    COMMAND fem_mesh_io_tests ${CMAKE_CURRENT_SOURCE_DIR}/data/mixed.msh
)
add_executable(fem_boundary_conditions_tests fem_boundary_conditions_tests.f90)
target_link_libraries(fem_boundary_conditions_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_boundary_conditions COMMAND fem_boundary_conditions_tests)

add_executable(fem_elements_quadrature_tests fem_elements_quadrature_tests.f90)
target_link_libraries(fem_elements_quadrature_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_elements_quadrature COMMAND fem_elements_quadrature_tests)
set_tests_properties(fem_mesh_io fem_boundary_conditions
    fem_elements_quadrature PROPERTIES
    ENVIRONMENT_MODIFICATION
    "PATH=path_list_prepend:$<TARGET_FILE_DIR:${PROJECT_NAME}>;PATH=path_list_prepend:$<TARGET_FILE_DIR:autodiff::autodiff>"
)