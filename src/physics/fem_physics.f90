module fem_physics
    !! An umbrella module for the FEM_SOLVER physics functionallity.,
    use fem_diffusion, only : assemble_diffusion, &
        assemble_diffusion_with_fields, &
        scalar_diffusion_data, constant_diffusion_data, cell_diffusion_data
end module