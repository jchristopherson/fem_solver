add_library(fem_benchmark_common STATIC benchmark_common.f90)
target_link_libraries(fem_benchmark_common PUBLIC ${PROJECT_NAME})
set_target_properties(fem_benchmark_common PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/modules")
target_include_directories(fem_benchmark_common PUBLIC
    "${CMAKE_CURRENT_BINARY_DIR}/modules")

foreach(name electrostatic thermal structural mixed large_electrostatic
    transient_beam transient_thermal thermal_integrators)
    add_executable(benchmark_${name} benchmark_${name}.f90)
    target_link_libraries(benchmark_${name} PRIVATE fem_benchmark_common)
    set_target_properties(benchmark_${name} PROPERTIES
        RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/${name}")
    if(BUILD_SHARED_LIBS AND WIN32)
        add_custom_command(TARGET benchmark_${name} POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy
            $<TARGET_RUNTIME_DLLS:benchmark_${name}>
            $<TARGET_FILE_DIR:benchmark_${name}>
            COMMAND_EXPAND_LISTS)
    endif()
    if(BUILD_TESTING)
        add_test(NAME benchmark_${name}_smoke COMMAND benchmark_${name} 2)
        set_tests_properties(benchmark_${name}_smoke PROPERTIES
            ENVIRONMENT "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1")
    endif()
endforeach()

if(BUILD_TESTING)
    add_test(NAME benchmark_large_electrostatic_invalid_size
        COMMAND benchmark_large_electrostatic 1025)
    add_test(NAME benchmark_transient_beam_invalid_size
        COMMAND benchmark_transient_beam 1)
    set_tests_properties(benchmark_large_electrostatic_invalid_size
        benchmark_transient_beam_invalid_size PROPERTIES WILL_FAIL TRUE)
endif()