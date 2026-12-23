add_executable(steady_diffusion steady_diffusion.f90)
target_link_libraries(steady_diffusion PRIVATE ${PROJECT_NAME})
add_executable(piecewise_diffusion piecewise_diffusion.f90)
target_link_libraries(piecewise_diffusion PRIVATE ${PROJECT_NAME})
add_executable(neumann_tensor_diffusion neumann_tensor_diffusion.f90)
target_link_libraries(neumann_tensor_diffusion PRIVATE ${PROJECT_NAME})
add_executable(tetrahedral_diffusion tetrahedral_diffusion.f90)
target_link_libraries(tetrahedral_diffusion PRIVATE ${PROJECT_NAME})
add_executable(quadratic_hexahedral_diffusion
    quadratic_hexahedral_diffusion.f90)
target_link_libraries(quadratic_hexahedral_diffusion PRIVATE ${PROJECT_NAME})
add_executable(nonlinear_diffusion nonlinear_diffusion.f90)
target_link_libraries(nonlinear_diffusion PRIVATE ${PROJECT_NAME})
add_executable(planar_elasticity planar_elasticity.f90)
target_link_libraries(planar_elasticity PRIVATE ${PROJECT_NAME})
add_executable(solid_thermal_expansion solid_thermal_expansion.f90)
target_link_libraries(solid_thermal_expansion PRIVATE ${PROJECT_NAME})
add_executable(solid_bracket solid_bracket.f90)
target_link_libraries(solid_bracket PRIVATE ${PROJECT_NAME})
add_executable(coupling elasticity/coupling.f90)
target_link_libraries(coupling PRIVATE ${PROJECT_NAME})
add_executable(finite_strain_elasticity finite_strain_elasticity.f90)
target_link_libraries(finite_strain_elasticity PRIVATE ${PROJECT_NAME})
add_executable(mixed_hyperelastic mixed_hyperelastic.f90)
target_link_libraries(mixed_hyperelastic PRIVATE ${PROJECT_NAME})
add_executable(transient_diffusion transient_diffusion.f90)
target_link_libraries(transient_diffusion PRIVATE ${PROJECT_NAME})
add_executable(transient_elasticity transient_elasticity.f90)
target_link_libraries(transient_elasticity PRIVATE ${PROJECT_NAME})
add_executable(modal_elasticity modal_elasticity.f90)
target_link_libraries(modal_elasticity PRIVATE ${PROJECT_NAME})
add_executable(cable_stayed_bridge modal/cable_stayed_bridge.f90)
target_link_libraries(cable_stayed_bridge PRIVATE ${PROJECT_NAME})
add_executable(joule_heating joule_heating.f90)
target_link_libraries(joule_heating PRIVATE ${PROJECT_NAME})
add_executable(steady_thermal steady_thermal.f90)
target_link_libraries(steady_thermal PRIVATE ${PROJECT_NAME})
add_executable(electrostatics electrostatics.f90)
target_link_libraries(electrostatics PRIVATE ${PROJECT_NAME})
add_executable(quadrupole_lens electrostatics/quadrupole_lens.f90)
target_link_libraries(quadrupole_lens PRIVATE ${PROJECT_NAME})
add_executable(beam_cantilever beam_cantilever.f90)
target_link_libraries(beam_cantilever PRIVATE ${PROJECT_NAME})
add_executable(beam_dynamics beam_dynamics.f90)
target_link_libraries(beam_dynamics PRIVATE ${PROJECT_NAME})
add_executable(shell_dynamics shell_dynamics.f90)
target_link_libraries(shell_dynamics PRIVATE ${PROJECT_NAME})
# This example takes minutes and writes large files, so it is not a test.
add_executable(mems_actuator coupled/mems_actuator.f90)
target_link_libraries(mems_actuator PRIVATE ${PROJECT_NAME})

# The bellows factors its saddle-point tangents with LINALG's interface to
# oneMKL PARDISO, which LINALG builds only on request.
if(LINALG_ENABLE_MKL_PARDISO)
    add_executable(bellows hyperelasticity/bellows.f90)
    target_link_libraries(bellows PRIVATE ${PROJECT_NAME})
    set_target_properties(bellows PROPERTIES
        RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/bin"
    )
else()
    message(STATUS
        "LINALG_ENABLE_MKL_PARDISO is off. Skipping the bellows example.")
endif()
# Keep executables with their runtime DLLs, away from older build-tree copies.
set_target_properties(steady_diffusion piecewise_diffusion
    neumann_tensor_diffusion tetrahedral_diffusion
    quadratic_hexahedral_diffusion nonlinear_diffusion
    planar_elasticity solid_thermal_expansion solid_bracket coupling
    finite_strain_elasticity
    mixed_hyperelastic transient_diffusion transient_elasticity modal_elasticity joule_heating
    steady_thermal electrostatics quadrupole_lens beam_cantilever beam_dynamics shell_dynamics
    mems_actuator cable_stayed_bridge
    PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/bin"
)

if(BUILD_TESTING)
    add_test(NAME fem_steady_diffusion_example
        COMMAND steady_diffusion steady_diffusion_example.vtu)
    add_test(NAME fem_piecewise_diffusion_example
        COMMAND piecewise_diffusion piecewise_diffusion_example.vtu)
    add_test(NAME fem_neumann_tensor_diffusion_example
        COMMAND neumann_tensor_diffusion neumann_tensor_diffusion_example.vtu)
    add_test(NAME fem_tetrahedral_diffusion_example
        COMMAND tetrahedral_diffusion tetrahedral_diffusion_example.vtu)
    add_test(NAME fem_quadratic_hexahedral_diffusion_example
        COMMAND quadratic_hexahedral_diffusion
        quadratic_hexahedral_diffusion_example.vtu)
    add_test(NAME fem_nonlinear_diffusion_example
        COMMAND nonlinear_diffusion nonlinear_diffusion_example.vtu)
    add_test(NAME fem_planar_elasticity_example
        COMMAND planar_elasticity planar_elasticity_example.vtu)
    add_test(NAME fem_solid_thermal_expansion_example
        COMMAND solid_thermal_expansion solid_thermal_expansion_example.vtu)
    add_test(NAME fem_solid_bracket_example
        COMMAND solid_bracket "${CMAKE_CURRENT_SOURCE_DIR}/solid_bracket.msh"
        solid_bracket_example.vtu)
    add_test(NAME fem_coupling_example
        COMMAND coupling "${CMAKE_CURRENT_SOURCE_DIR}/elasticity/Coupling"
        coupling_example.vtu)
    add_test(NAME fem_finite_strain_elasticity_example
        COMMAND finite_strain_elasticity)
    add_test(NAME fem_mixed_hyperelastic_example COMMAND mixed_hyperelastic)
    add_test(NAME fem_transient_diffusion_example COMMAND transient_diffusion)
    add_test(NAME fem_transient_elasticity_example COMMAND transient_elasticity)
    add_test(NAME fem_modal_elasticity_example COMMAND modal_elasticity)
    add_test(NAME fem_joule_heating_example
        COMMAND joule_heating joule_heating_example.vtu)
    add_test(NAME fem_steady_thermal_example
        COMMAND steady_thermal steady_thermal_example.vtu)
    add_test(NAME fem_electrostatics_example
        COMMAND electrostatics electrostatics_example.vtu)
    add_test(NAME fem_beam_cantilever_example COMMAND beam_cantilever)
    add_test(NAME fem_beam_dynamics_example COMMAND beam_dynamics)
    add_test(NAME fem_shell_dynamics_example COMMAND shell_dynamics)
    set_tests_properties(fem_steady_diffusion_example
        fem_piecewise_diffusion_example fem_neumann_tensor_diffusion_example
        fem_tetrahedral_diffusion_example
        fem_quadratic_hexahedral_diffusion_example fem_nonlinear_diffusion_example
        fem_planar_elasticity_example fem_solid_thermal_expansion_example
        fem_solid_bracket_example fem_coupling_example
        fem_finite_strain_elasticity_example fem_mixed_hyperelastic_example
        fem_transient_diffusion_example fem_transient_elasticity_example
        fem_modal_elasticity_example
        fem_joule_heating_example
        fem_steady_thermal_example
        fem_electrostatics_example
        fem_beam_cantilever_example
        fem_beam_dynamics_example
        fem_shell_dynamics_example
        PROPERTIES
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/bin"
        ENVIRONMENT_MODIFICATION
        "PATH=path_list_prepend:$<TARGET_FILE_DIR:${PROJECT_NAME}>;PATH=path_list_prepend:$<TARGET_FILE_DIR:autodiff::autodiff>;PATH=path_list_prepend:$<TARGET_FILE_DIR:linalg::linalg>;PATH=path_list_prepend:$<TARGET_FILE_DIR:diffeq::diffeq>"
    )
    set_tests_properties(fem_finite_strain_elasticity_example PROPERTIES
        WORKING_DIRECTORY "$<TARGET_FILE_DIR:finite_strain_elasticity>"
    )
    set_tests_properties(fem_transient_diffusion_example PROPERTIES
        WORKING_DIRECTORY "$<TARGET_FILE_DIR:transient_diffusion>"
    )
    set_tests_properties(fem_transient_elasticity_example PROPERTIES
        WORKING_DIRECTORY "$<TARGET_FILE_DIR:transient_elasticity>"
    )
    if(TARGET arpack)
        set_property(TEST fem_steady_diffusion_example
            fem_piecewise_diffusion_example fem_neumann_tensor_diffusion_example
            fem_tetrahedral_diffusion_example
            fem_quadratic_hexahedral_diffusion_example fem_nonlinear_diffusion_example
            fem_planar_elasticity_example fem_solid_thermal_expansion_example
            fem_solid_bracket_example fem_coupling_example
            fem_finite_strain_elasticity_example fem_mixed_hyperelastic_example
            fem_transient_diffusion_example fem_transient_elasticity_example
            fem_modal_elasticity_example
            fem_joule_heating_example
            fem_steady_thermal_example
            fem_electrostatics_example
            fem_beam_cantilever_example
            fem_beam_dynamics_example
            fem_shell_dynamics_example
            APPEND PROPERTY
            ENVIRONMENT_MODIFICATION
            "PATH=path_list_prepend:$<TARGET_FILE_DIR:arpack>"
        )
    endif()
endif()

if (${BUILD_SHARED_LIBS} AND WIN32)
    foreach(example_target
        steady_diffusion piecewise_diffusion neumann_tensor_diffusion
        tetrahedral_diffusion quadratic_hexahedral_diffusion nonlinear_diffusion
        planar_elasticity solid_thermal_expansion solid_bracket coupling
        finite_strain_elasticity
        mixed_hyperelastic transient_diffusion transient_elasticity
        modal_elasticity joule_heating steady_thermal electrostatics quadrupole_lens
        beam_cantilever beam_dynamics shell_dynamics mems_actuator bellows
        cable_stayed_bridge)
        if(NOT TARGET ${example_target})
            continue()
        endif()
        add_custom_command(
            TARGET ${example_target}
            POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
            $<TARGET_RUNTIME_DLLS:${example_target}>
            $<TARGET_FILE_DIR:${example_target}>
            COMMAND_EXPAND_LISTS
        )
    endforeach()
endif()