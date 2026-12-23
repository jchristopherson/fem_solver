module fem_application
    !! An umbrella module for the FEM_SOLVER application code.
    use fem_linear_analysis
    use fem_electrostatic_analysis
    use fem_modal_participation
    use fem_frequency_response
    use fem_structural_analysis
    use fem_beam_shell_analysis
    use fem_thermal_analysis
    use fem_post_processing
    use fem_electrostatic_post
    use fem_electrical_post
    use fem_thermal_post
    use fem_structural_post
end module