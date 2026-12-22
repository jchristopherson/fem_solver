add_executable(fem_mesh_io_tests fem_mesh_io_tests.f90)
target_link_libraries(fem_mesh_io_tests PRIVATE ${PROJECT_NAME})
add_test(
    NAME fem_mesh_io
    COMMAND fem_mesh_io_tests ${CMAKE_CURRENT_SOURCE_DIR}/data/mixed.msh
        ${CMAKE_CURRENT_SOURCE_DIR}/data/physical_groups.msh
        ${CMAKE_CURRENT_SOURCE_DIR}/data/bad_physical_group.msh
        ${CMAKE_CURRENT_SOURCE_DIR}/data/missing_entities.msh
        ${CMAKE_CURRENT_SOURCE_DIR}/data/unknown_entity.msh
)
add_executable(fem_boundary_conditions_tests fem_boundary_conditions_tests.f90)
target_link_libraries(fem_boundary_conditions_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_boundary_conditions COMMAND fem_boundary_conditions_tests)

add_executable(fem_elements_quadrature_tests fem_elements_quadrature_tests.f90)
target_link_libraries(fem_elements_quadrature_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_elements_quadrature COMMAND fem_elements_quadrature_tests)

add_executable(fem_mapping_tests fem_mapping_tests.f90)
target_link_libraries(fem_mapping_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_mapping COMMAND fem_mapping_tests)

add_executable(fem_diffusion_tests fem_diffusion_tests.f90)
target_link_libraries(fem_diffusion_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_diffusion COMMAND fem_diffusion_tests
    ${CMAKE_CURRENT_SOURCE_DIR}/data/two_materials.msh)
add_executable(fem_transient_diffusion_tests fem_transient_diffusion_tests.f90)
target_link_libraries(fem_transient_diffusion_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_transient_diffusion COMMAND fem_transient_diffusion_tests)
add_executable(fem_thermal_electrical_tests fem_thermal_electrical_tests.f90)
target_link_libraries(fem_thermal_electrical_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_thermal_electrical COMMAND fem_thermal_electrical_tests)
add_executable(fem_electrostatic_analysis_tests
    fem_electrostatic_analysis_tests.f90)
target_link_libraries(fem_electrostatic_analysis_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_electrostatic_analysis
    COMMAND fem_electrostatic_analysis_tests)
add_executable(fem_structural_analysis_tests
    fem_structural_analysis_tests.f90)
target_link_libraries(fem_structural_analysis_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_structural_analysis COMMAND fem_structural_analysis_tests)
add_executable(fem_beam_shell_analysis_tests
    fem_beam_shell_analysis_tests.f90)
target_link_libraries(fem_beam_shell_analysis_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_beam_shell_analysis COMMAND fem_beam_shell_analysis_tests)
add_executable(fem_thermal_analysis_tests fem_thermal_analysis_tests.f90)
target_link_libraries(fem_thermal_analysis_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_thermal_analysis COMMAND fem_thermal_analysis_tests)
add_executable(fem_temperature_transfer_tests fem_temperature_transfer_tests.f90)
target_link_libraries(fem_temperature_transfer_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_temperature_transfer COMMAND fem_temperature_transfer_tests)

add_executable(fem_elasticity_tests fem_elasticity_tests.f90)
target_link_libraries(fem_elasticity_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_elasticity COMMAND fem_elasticity_tests
    ${CMAKE_CURRENT_SOURCE_DIR}/data/two_materials.msh)
add_executable(fem_thermoelasticity_tests fem_thermoelasticity_tests.f90)
target_link_libraries(fem_thermoelasticity_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_thermoelasticity COMMAND fem_thermoelasticity_tests)
add_executable(fem_beam_tests fem_beam_tests.f90)
target_link_libraries(fem_beam_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_beam COMMAND fem_beam_tests)
add_executable(fem_shell_mass_tests fem_shell_mass_tests.f90)
target_link_libraries(fem_shell_mass_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_shell_mass COMMAND fem_shell_mass_tests)
add_executable(fem_shell_tests fem_shell_tests.f90)
target_link_libraries(fem_shell_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_shell COMMAND fem_shell_tests)
add_executable(fem_finite_strain_tests fem_finite_strain_tests.f90)
target_link_libraries(fem_finite_strain_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_finite_strain COMMAND fem_finite_strain_tests)
add_executable(fem_mixed_hyperelastic_tests fem_mixed_hyperelastic_tests.f90)
target_link_libraries(fem_mixed_hyperelastic_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_mixed_hyperelastic COMMAND fem_mixed_hyperelastic_tests)

add_executable(fem_assembly_tests fem_assembly_tests.f90)
target_link_libraries(fem_assembly_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_assembly COMMAND fem_assembly_tests)

add_executable(fem_linear_solvers_tests fem_linear_solvers_tests.f90)
target_link_libraries(fem_linear_solvers_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_linear_solvers COMMAND fem_linear_solvers_tests)

add_executable(fem_modal_tests fem_modal_tests.f90)
target_link_libraries(fem_modal_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_modal COMMAND fem_modal_tests)

add_executable(fem_constraints_tests fem_constraints_tests.f90)
target_link_libraries(fem_constraints_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_constraints COMMAND fem_constraints_tests)
add_executable(fem_ties_tests fem_ties_tests.f90)
target_link_libraries(fem_ties_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_ties COMMAND fem_ties_tests)

add_executable(fem_nonlinear_solvers_tests fem_nonlinear_solvers_tests.f90)
target_link_libraries(fem_nonlinear_solvers_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_nonlinear_solvers COMMAND fem_nonlinear_solvers_tests)
add_executable(fem_generalized_alpha_tests fem_generalized_alpha_tests.f90)
target_link_libraries(fem_generalized_alpha_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_generalized_alpha COMMAND fem_generalized_alpha_tests)
add_executable(fem_ggl_dynamics_tests fem_ggl_dynamics_tests.f90)
target_link_libraries(fem_ggl_dynamics_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_ggl_dynamics COMMAND fem_ggl_dynamics_tests)
add_executable(fem_structural_bdf_solver_tests
    fem_structural_bdf_solver_tests.f90)
target_link_libraries(fem_structural_bdf_solver_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_structural_bdf_solver
    COMMAND fem_structural_bdf_solver_tests)
add_executable(fem_direct_ode_solver_tests
    fem_direct_ode_solver_tests.f90)
target_link_libraries(fem_direct_ode_solver_tests PRIVATE ${PROJECT_NAME})
add_test(NAME fem_direct_ode_solver
    COMMAND fem_direct_ode_solver_tests)

set_tests_properties(fem_mesh_io fem_boundary_conditions
    fem_elements_quadrature fem_assembly fem_linear_solvers fem_modal fem_constraints fem_ties
    fem_nonlinear_solvers fem_generalized_alpha fem_ggl_dynamics
    fem_structural_bdf_solver fem_direct_ode_solver
    fem_mapping fem_diffusion
    fem_transient_diffusion
    fem_thermal_electrical fem_temperature_transfer
    fem_electrostatic_analysis
    fem_structural_analysis
    fem_beam_shell_analysis
    fem_thermal_analysis
    fem_elasticity
    fem_thermoelasticity fem_beam fem_shell_mass fem_shell fem_finite_strain fem_mixed_hyperelastic PROPERTIES
    ENVIRONMENT_MODIFICATION
    "PATH=path_list_prepend:$<TARGET_FILE_DIR:${PROJECT_NAME}>;PATH=path_list_prepend:$<TARGET_FILE_DIR:autodiff::autodiff>;PATH=path_list_prepend:$<TARGET_FILE_DIR:linalg::linalg>;PATH=path_list_prepend:$<TARGET_FILE_DIR:diffeq::diffeq>"
)
if(TARGET arpack)
    set_property(TEST fem_mesh_io fem_boundary_conditions
        fem_elements_quadrature fem_assembly fem_linear_solvers fem_modal fem_constraints fem_ties
        fem_nonlinear_solvers fem_generalized_alpha fem_ggl_dynamics
        fem_structural_bdf_solver fem_direct_ode_solver
        fem_mapping fem_diffusion
        fem_transient_diffusion
        fem_thermal_electrical fem_temperature_transfer
        fem_electrostatic_analysis
        fem_structural_analysis
        fem_beam_shell_analysis
        fem_thermal_analysis
        fem_elasticity
        fem_thermoelasticity fem_beam fem_shell_mass fem_shell fem_finite_strain fem_mixed_hyperelastic
        APPEND PROPERTY
        ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<TARGET_FILE_DIR:arpack>"
    )
endif()