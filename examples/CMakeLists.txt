add_executable(steady_diffusion steady_diffusion.f90)
target_link_libraries(steady_diffusion PRIVATE ${PROJECT_NAME})

if(BUILD_TESTING)
    add_test(NAME fem_steady_diffusion_example
        COMMAND steady_diffusion steady_diffusion_example.vtu)
    set_tests_properties(fem_steady_diffusion_example PROPERTIES
        ENVIRONMENT_MODIFICATION
        "PATH=path_list_prepend:$<TARGET_FILE_DIR:${PROJECT_NAME}>;PATH=path_list_prepend:$<TARGET_FILE_DIR:autodiff::autodiff>;PATH=path_list_prepend:$<TARGET_FILE_DIR:linalg::linalg>"
    )
    if(TARGET arpack)
        set_property(TEST fem_steady_diffusion_example APPEND PROPERTY
            ENVIRONMENT_MODIFICATION
            "PATH=path_list_prepend:$<TARGET_FILE_DIR:arpack>"
        )
    endif()
endif()