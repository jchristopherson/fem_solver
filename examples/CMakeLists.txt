add_executable(steady_diffusion steady_diffusion.f90)
target_link_libraries(steady_diffusion PRIVATE ${PROJECT_NAME})
add_executable(piecewise_diffusion piecewise_diffusion.f90)
target_link_libraries(piecewise_diffusion PRIVATE ${PROJECT_NAME})
add_executable(neumann_tensor_diffusion neumann_tensor_diffusion.f90)
target_link_libraries(neumann_tensor_diffusion PRIVATE ${PROJECT_NAME})

# Avoid loading stale DLLs copied into the parent examples build directory.
set_target_properties(steady_diffusion piecewise_diffusion
    neumann_tensor_diffusion PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/bin"
)

if(BUILD_TESTING)
    add_test(NAME fem_steady_diffusion_example
        COMMAND steady_diffusion steady_diffusion_example.vtu)
    add_test(NAME fem_piecewise_diffusion_example
        COMMAND piecewise_diffusion piecewise_diffusion_example.vtu)
    add_test(NAME fem_neumann_tensor_diffusion_example
        COMMAND neumann_tensor_diffusion neumann_tensor_diffusion_example.vtu)
    set_tests_properties(fem_steady_diffusion_example
        fem_piecewise_diffusion_example fem_neumann_tensor_diffusion_example
        PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/bin"
        ENVIRONMENT_MODIFICATION
        "PATH=path_list_prepend:$<TARGET_FILE_DIR:${PROJECT_NAME}>;PATH=path_list_prepend:$<TARGET_FILE_DIR:autodiff::autodiff>;PATH=path_list_prepend:$<TARGET_FILE_DIR:linalg::linalg>"
    )
    if(TARGET arpack)
        set_property(TEST fem_steady_diffusion_example
            fem_piecewise_diffusion_example fem_neumann_tensor_diffusion_example
            APPEND PROPERTY
            ENVIRONMENT_MODIFICATION
            "PATH=path_list_prepend:$<TARGET_FILE_DIR:arpack>"
        )
    endif()
endif()

if (${BUILD_SHARED_LIBS} AND WIN32)
    add_custom_command(
        TARGET steady_diffusion
        POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy 
        $<TARGET_RUNTIME_DLLS:steady_diffusion> 
        $<TARGET_FILE_DIR:steady_diffusion>
        COMMAND_EXPAND_LISTS
    )
endif()