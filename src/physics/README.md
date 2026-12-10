# Physics

## Steady scalar diffusion

`assemble_diffusion` assembles the weak form of
$-\nabla\cdot(k\nabla u)=f$ for a constant positive isotropic conductivity
$k$ and constant source $f$. It uses one nodal DOF per mesh node and linear
triangles in the global XY plane with counterclockwise connectivity and
exactly zero z coordinates. It rejects inverted or numerically singular
triangles, unused nodes, and cells other than linear triangles, linear lines,
and points. Lines and points do not contribute unless a line is targeted by
a natural boundary condition.

The outward natural quantity is **$q=n\cdot(k\nabla u)$**, not the outward
physical flux $-n\cdot(k\nabla u)$. A Neumann condition adds
$\int_{\Gamma}qv\,ds$ to the right-hand side. Robin data $a u+b q=g$
adds $\int_{\Gamma}(a/b)uv\,ds$ to the matrix and
$\int_{\Gamma}(g/b)v\,ds$ to the right-hand side. The evaluated $b$ must
be nonzero, and all values and ratios must be finite. Boundary data may
vary with position and the supplied evaluation time. Line quadrature defaults
to degree 2; specify `boundary_degree` from 2 to 13 as needed for varying
data. Quadrature of nonpolynomial data is approximate.

Natural conditions target explicit `mesh%cell_ids` for linear line cells
whose endpoints form an edge of exactly one triangle. Repeated IDs within
one condition are deduplicated; multiple descriptions or different line
cells targeting the same geometric edge are rejected. Missing, ambiguous,
interior and non-line targets are errors. Field names must match the supplied
name and the scalar component must be 1. Unspecified boundary edges carry
zero natural flux. Gmsh physical groups are not used to select boundaries.

The routine returns the unmodified matrix and RHS; use the kernel's
`collect_dirichlet_dofs` and `apply_dirichlet_dofs` to impose essential
conditions and a kernel linear solver to solve. The caller must ensure the
problem is well posed: for example, a pure Neumann problem has a constant
nullspace and requires compatibility and a separate gauge constraint.
No automatic constraint, stabilization, or material-state update is applied.

The [steady diffusion example](../../examples/steady_diffusion.f90) assembles
and solves a mixed Dirichlet/Neumann unit-square problem, checks its exact
linear solution, and writes a VTU file. Build with
`BUILD_FEM_SOLVER_EXAMPLES=ON`; run `steady_diffusion` with an optional output
path (default `steady_diffusion.vtu`).