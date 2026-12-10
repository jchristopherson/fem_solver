add_executable(fem_mesh_io_tests fem_mesh_io_tests.f90)
target_link_libraries(fem_mesh_io_tests PRIVATE ${PROJECT_NAME})
add_test(
    NAME fem_mesh_io
    COMMAND fem_mesh_io_tests ${CMAKE_CURRENT_SOURCE_DIR}/data/mixed.msh
)
set_tests_properties(fem_mesh_io PROPERTIES
    ENVIRONMENT_MODIFICATION
    "PATH=path_list_prepend:$<TARGET_FILE_DIR:${PROJECT_NAME}>"
)

add_executable(fem_boundary_conditions_tests fem_boundary_conditions_tests.f90)
target_link_libraries(fem_boundary_conditions_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_boundary_conditions COMMAND fem_boundary_conditions_tests)
set_tests_properties(fem_boundary_conditions PROPERTIES
    ENVIRONMENT_MODIFICATION
    "PATH=path_list_prepend:$<TARGET_FILE_DIR:${PROJECT_NAME}>"
)