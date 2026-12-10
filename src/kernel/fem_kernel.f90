module fem_kernel
    !! An umbrella module for the FEM_SOLVER kernel functionallity.
    use fem_mesh, only : mesh, nodal_field, physical_group, &
        cell_point, cell_line, &
        cell_triangle, cell_quadrilateral, cell_tetrahedron, cell_hexahedron, &
        cell_wedge, cell_pyramid, cell_line3, cell_triangle6, &
        cell_quadrilateral8, cell_quadrilateral9, cell_tetrahedron10
    use fem_mesh_io, only : mesh_reader, mesh_writer
    use fem_regions, only : collect_physical_group
    use fem_gmsh, only : gmsh_reader
    use fem_vtu, only : vtu_writer
    use fem_csv, only : csv_writer
    use fem_boundary_conditions, only : boundary_value, &
        constant_boundary_value, boundary_condition, dirichlet_condition, &
        neumann_condition, robin_condition
    use fem_elements, only : reference_element, create_element
    use fem_mapping, only : map_gradients_2d
    use fem_quadrature, only : quadrature_rule, create_quadrature
    use fem_assembly, only : nodal_dof_map, assembly_target, csr_assembler
    use fem_dirichlet, only : collect_dirichlet_dofs, apply_dirichlet_dofs
    use fem_constraints, only : constraint_manager
    use fem_linear_solvers, only : linear_system_solver, csr_gmres_solver, &
        iterative_solver_info
    use fem_nonlinear_solvers, only : nonlinear_problem, newton_solver, &
        nonlinear_solver_info, nonlinear_ok, nonlinear_retry, nonlinear_error
end module