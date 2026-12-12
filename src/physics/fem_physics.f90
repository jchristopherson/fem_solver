module fem_physics
    !! An umbrella module for the FEM_SOLVER physics functionallity.,
    use fem_thermal
    use fem_electrical
    use fem_diffusion
    use fem_diffusion_nonlinear
    use fem_diffusion_transient
    use fem_diffusion_neumann
    use fem_elasticity
    use fem_beam
    use fem_beam_dynamic
    use fem_elasticity_mass
    use fem_elasticity_3d
    use fem_finite_strain_problem
    use fem_elasticity_dynamic
    use fem_hyperelastic_material
    use fem_mixed_hyperelastic
end module