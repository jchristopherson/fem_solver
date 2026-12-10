module fem_kernel
    !! An umbrella module for the FEM_SOLVER kernel functionallity.
    use fem_mesh
    use fem_mesh_io
    use fem_regions
    use fem_gmsh
    use fem_vtu
    use fem_csv
    use fem_boundary_conditions
    use fem_elements
    use fem_mapping
    use fem_quadrature
    use fem_assembly
    use fem_dirichlet
    use fem_constraints
    use fem_linear_solvers
    use fem_nonlinear_solvers
end module