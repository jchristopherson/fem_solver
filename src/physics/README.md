# Physics

## Steady scalar diffusion

`assemble_diffusion` assembles the weak form of
$-\nabla\cdot(k\nabla u)=f$ for a constant positive isotropic conductivity
$k$ and constant source $f$. `assemble_diffusion_with_fields` accepts
spatially varying, time-dependent, or per-cell scalar data for both $k$ and
$f$. Both entry points use one nodal DOF per mesh node and linear
triangles in the global XY plane with counterclockwise connectivity and
exactly zero z coordinates. It rejects inverted or numerically singular
triangles, unused nodes, and cells other than linear triangles, linear lines,
and points. Lines and points do not contribute unless a line is targeted by
a natural boundary condition.

For imported Gmsh meshes, kernel physical groups can supply boundary cell
IDs or Dirichlet node IDs via `collect_physical_group`; see the kernel mesh
documentation. Cell indices in a physical group may also be used to populate
per-cell material data.

### Volume data

For `assemble_diffusion_with_fields`, provide a `scalar_diffusion_data`
implementation for each of conductivity and source. `constant_diffusion_data`
stores a constant. `cell_diffusion_data%values` stores one value per
**mesh cell array position**, not per external cell ID. Positions of point
and line cells still count, even though their values are never evaluated;
entries through every triangle's position must exist. This allows different
materials on adjacent cells without interpolation across their shared edge.
Material discontinuities must align with cell boundaries.

To supply a formula or other data source, extend `scalar_diffusion_data`
and implement its `evaluate` subroutine. It receives the physical
three-component quadrature position, evaluation time, one-based mesh cell
index, and external `mesh%cell_ids` value. Return a scalar and an allocated,
empty error string on success; return a nonempty error on failure. The
assembler propagates evaluator errors and identifies the cell. Conductivity
must be finite and positive, and the source must be finite, **at every
sampled quadrature point**. The caller is responsible for ensuring that
these requirements also hold between quadrature points.

For example, this evaluator defines a conductivity $k=1+x$:

```fortran
module analytic_data
    !! Example spatially varying conductivity.
    use iso_fortran_env, only : real64, int64
    use fem_physics, only : scalar_diffusion_data
    implicit none
    type, extends(scalar_diffusion_data) :: conductivity_data
        !! Conductivity k=1+x, to be used where it remains positive.
    contains
        procedure :: evaluate => evaluate_conductivity
    end type
contains
    subroutine evaluate_conductivity(this, position, time, cell_index, &
        cell_id, value, error)
        !! Evaluate the conductivity at one volume quadrature point.
        class(conductivity_data), intent(in) :: this
            !! Conductivity data object.
        real(real64), intent(in) :: position(3)
            !! Physical coordinates, including zero z for this planar model.
        real(real64), intent(in) :: time
            !! Evaluation time; unused by this formula.
        integer, intent(in) :: cell_index
            !! One-based mesh cell index; unused by this formula.
        integer(int64), intent(in) :: cell_id
            !! External mesh cell ID; unused by this formula.
        real(real64), intent(out) :: value
            !! Conductivity at the quadrature point.
        character(:), allocatable, intent(out) :: error
            !! Empty because this formula is defined for all finite positions.

        ! This particular formula does not depend on time or the cell.
        value = 1d0 + position(1)
        error = ''
    end subroutine
end module
```

Pass an instance of `conductivity_data` as the conductivity argument and,
for example, `constant_diffusion_data(0d0)` as the source argument to
`assemble_diffusion_with_fields`. The data must remain valid during assembly.

Volume quadrature defaults to degree 2; `volume_degree` may be set from 2
to 13. For linear triangles, this integrates a linear source and a linear
conductivity exactly. Higher-order or nonpolynomial data may need a higher
degree, and nonpolynomial quadrature remains approximate. For the original
constant entry point, the existing constant-coefficient integration is
unchanged.

For anisotropic planar diffusion, `assemble_diffusion_with_tensor` accepts a
`tensor_diffusion_data` conductivity and the same scalar source data.
`constant_tensor_diffusion_data` stores one global XY tensor and
`cell_tensor_diffusion_data%values` stores tensors with shape `(2,2,n)` in
mesh cell order. Extend `tensor_diffusion_data` for position- or time-varying
conductivity; its evaluator receives the same point, time, cell index and ID
as scalar data and returns a `(2,2)` tensor and an error status. Tensors must
be finite, symmetric and positive definite at every sampled point. Symmetry is
checked relative to the tensor's largest entry, with a tolerance of 64 machine
epsilons; values within that tolerance are symmetrized. This requirement and
quadrature accuracy between sampled points remain the caller's responsibility.
The PDE is $-\nabla\cdot(K\nabla u)=f$, and its natural quantity is
$q=n\cdot(K\nabla u)$.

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

The assembly routines return the unmodified matrix and RHS; use the kernel's
`collect_dirichlet_dofs` and `apply_dirichlet_dofs` to impose essential
conditions and a kernel linear solver to solve. Assembly does not impose
constraints or update material state.

For an unconstrained **pure-Neumann** system, call
`solve_diffusion_neumann` with the original matrix and RHS and a kernel
linear solver. It checks load compatibility separately on each connected
component, temporarily pins one node per component, and by default shifts
each solution to zero **area-weighted finite-element mean**. To override
the default, pass both `gauge_node_ids` and `gauge_values`, with exactly one
unique node ID per component. The routine checks for the constant nullspace
and rejects cross-component matrix couplings; it is not intended for systems
with Dirichlet or Robin contributions. Compatibility uses
`abs(sum(rhs_component)) <= tolerance * sum(abs(rhs_component))`; the
optional `compatibility_tolerance` defaults to `1d-10`. The underlying
linear-solver diagnostics describe the temporarily pinned system.

The [steady diffusion example](../../examples/steady_diffusion.f90) assembles
and solves a mixed Dirichlet/Neumann unit-square problem, checks its exact
linear solution, and writes a VTU file. Build with
`BUILD_FEM_SOLVER_EXAMPLES=ON`; run `steady_diffusion` with an optional output
path (default `steady_diffusion.vtu`).

The [piecewise diffusion example](../../examples/piecewise_diffusion.f90)
uses the field-based entry point with two per-cell materials and a constant
source, checks the exact interface solution, and writes a VTU file.

The [Neumann tensor example](../../examples/neumann_tensor_diffusion.f90)
demonstrates anisotropic conductivity, compatible natural boundary fluxes,
and the default zero-mean gauge.