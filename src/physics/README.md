# Physics

## Steady scalar diffusion

`assemble_diffusion` assembles the weak form of
$-\nabla\cdot(k\nabla u)=f$ for a constant positive isotropic conductivity
$k$ and constant source $f$. `assemble_diffusion_with_fields` accepts
spatially varying, time-dependent, or per-cell scalar data for both $k$ and
$f$. Both entry points use one nodal DOF per mesh node. Planar meshes support
3- and 6-node triangles and 4-, 8-, and 9-node quadrilaterals in the global
XY plane, with exactly zero z coordinates. Spatial meshes support 4- and
10-node tetrahedra and 8- and 20-node hexahedra. Planar meshes may also
contain point and 2- or 3-node line cells; spatial meshes may contain points,
lines, 3- or 6-node triangle faces, and 4- or 8-node quadrilateral faces.
The routines reject unused nodes, unsupported cells, and mappings that are
inverted or numerically singular at an integration point. Higher-order
geometry is isoparametric, and validity between sampled points is the
caller's responsibility.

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
entries through every volume cell's position must exist. This allows different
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

For field-based assembly, volume quadrature defaults to degree 2 for linear
cells and degree 4 for quadratic cells. `volume_degree` may be set from 2 to
13, with a minimum of 4 for quadratic cells. Constant-coefficient
assembly uses degree 1 for linear triangles and tetrahedra, degree 2 for
bilinear quadrilaterals and trilinear hexahedra, and degree 4 for quadratic
cells. Distorted or curved isoparametric mappings can make the integrands
nonpolynomial, so quadrature is approximate even for constant data; increase
the field-based `volume_degree` when needed.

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

For 3D meshes use `assemble_diffusion_with_tensor_3d` and
`tensor_diffusion_data_3d`. Its supplied implementations are
`constant_tensor_diffusion_data_3d` and `cell_tensor_diffusion_data_3d`,
whose tensors have shapes `(3,3)` and `(3,3,n)`, respectively, in global
XYZ coordinates. Custom implementations receive the same point, time, cell
index and ID as the planar tensor interface. The same finiteness, symmetry
and positive-definiteness requirements apply at sampled points. The existing
`(2,2)` tensor interface is planar-only; a mismatched mesh is rejected.

The outward natural quantity is **$q=n\cdot(k\nabla u)$**, not the outward
physical flux $-n\cdot(k\nabla u)$. A Neumann condition adds
$\int_{\Gamma}qv\,ds$ to the right-hand side. Robin data $a u+b q=g$
adds $\int_{\Gamma}(a/b)uv\,ds$ to the matrix and
$\int_{\Gamma}(g/b)v\,ds$ to the right-hand side. The evaluated $b$ must
be nonzero, and all values and ratios must be finite. Boundary data may
vary with position and the supplied evaluation time. Boundary quadrature
defaults to degree 2, or degree 4 for quadratic cells. Specify
`boundary_degree` from 2 to 13; targeted quadratic edges or faces require 4.
Quadrature of curved geometry and nonpolynomial data is approximate.

Natural conditions target explicit `mesh%cell_ids` for line cells on an
exterior planar edge, or triangle/quadrilateral cells on an exterior solid
face. The target must match the volume cell's full edge connectivity, including
the midpoint of a quadratic edge or every edge of a quadratic face. Adjacent
cells must agree on shared edge or face midpoint nodes; nonconforming
connections are rejected. Repeated IDs within one condition are deduplicated;
overlapping descriptions or distinct
boundary cells on the same edge or face are rejected. Missing, ambiguous,
interior and wrong-type targets are errors. Field names must match and the
scalar component must be 1. Unspecified boundaries carry zero natural flux.

The assembly routines return the unmodified matrix and RHS; use the kernel's
`collect_dirichlet_dofs` and `apply_dirichlet_dofs` to impose essential
conditions and a kernel linear solver to solve. Assembly does not impose
constraints or update material state.

### Capacity matrix

`assemble_diffusion_capacity` assembles the consistent matrix
$M_{ij}=\int_\Omega cN_iN_j\,d\Omega$ for a transient diffusion formulation.
Pass a `scalar_diffusion_data` coefficient and an evaluation time. Its
sampled values must be finite and positive. The mesh and coefficient rules
match field-based diffusion assembly; no essential constraints are applied.
`volume_degree` defaults to 2 for linear cells and 4 for quadratic cells and
may be increased to 13. As with other isoparametric integrals, variable
coefficients or distorted geometry can require higher quadrature degrees.
This routine assembles the matrix only; it does not integrate in time.

### State-dependent scalar conductivity

`assemble_nonlinear_diffusion` assembles the full residual and consistent
tangent for $-\nabla\cdot(k(u)\nabla u)=f$. Extend
`nonlinear_diffusion_data` to evaluate a positive finite scalar conductivity
and its finite derivative $dk/du$ at the interpolated trial state and
quadrature point. Evaluators also receive position, time, cell position and
external cell ID; return an allocated empty error string on success or a
diagnostic on failure. Evaluation must not commit material state.

The source and boundary data are state-independent and use the same
interfaces and quadrature rules as field-based assembly. The residual
includes Neumann and Robin contributions and retains constrained-node
reactions; no essential constraints are applied. The tangent contains the
$dk/du$ contribution and is generally nonsymmetric.

`nonlinear_diffusion_problem` adapts these routines to the kernel
`newton_solver`. Set its `model`, `field_name`, and allocatable `conductivity`
and `source` components; optionally set `neumann`, `robin`,
`boundary_degree`, `volume_degree`, and `time`. The problem owns its data.
Supply a kernel `constraint_manager` for essential constraints and a linear
solver suitable for a nonsymmetric tangent. Newton's line search evaluates
trials through `assemble_nonlinear_diffusion_residual`, which does not build
a global tangent. A nonpositive trial conductivity is retryable when both
the conductivity and its derivative are finite; errors returned by a
material callback are fatal. The residual-only routine
is also available directly, with an optional `retry` output. Material
evaluators must not commit state during trial evaluations. History-dependent
materials and nonlinear tensor conductivity are not yet supported.

### Fluxes and conservation

`report_diffusion` evaluates physical volume fluxes and weak-form boundary
balances for an existing nodal state. Supply exactly one of `conductivity`,
`tensor`, `tensor_3d`, or `nonlinear`, along with the same source, natural
conditions, time, and quadrature degrees used for assembly. The scalar and
tensor arguments use the field-based data types described above. Supply
`fixed_dofs` as unique one-based mesh/node DOF positions, not external IDs;
pass an empty array for a pure-Neumann problem. Include all fixed DOFs for
a meaningful complete balance.

The returned `diffusion_report` contains `cell_ids`, `positions(3,:)`,
physical `weights`, and `fluxes(3,:)` at volume quadrature points. The flux
is $-K\nabla u$; for a planar problem its z component is zero. Integrals
over selected cells can be computed from the cell IDs and weights.
`boundary_ids` and `boundary_fluxes` give one integrated **outward physical
flux** per explicitly targeted natural boundary cell. Neumann fluxes use
the prescribed data; Robin fluxes use $-(g-au)/b$ evaluated with the supplied
state. Unspecified natural boundaries have zero flux and are omitted.

`reaction_node_ids` and `reactions` give the negative unconstrained residual
at each requested fixed DOF, interpreted as an outward physical flux
reaction. These are nodal weak reactions, not pointwise boundary fluxes.
Sum reactions by node ID to report a Dirichlet region; shared corner nodes
must be assigned consistently and counted only once. `source` is the
integrated volume source, and `balance` is source minus natural outward
flux minus reaction outward flux. A converged constrained solution should
have a small balance relative to the problem scale. The global balance
alone does not establish local flux accuracy or solver convergence.
Evaluator and target errors follow assembly rules; on failure the report's
allocatable arrays are unallocated.

For an unconstrained **pure-Neumann** system, call
`solve_diffusion_neumann` with the original matrix and RHS and a kernel
linear solver. It checks load compatibility separately on each connected
component, temporarily pins one node per component, and by default shifts
each solution to zero **area- or volume-weighted finite-element mean**. The
mean uses degree-1 integration for linear simplices and degree-6 integration
for other cells, which may be approximate for curved geometry. Quadratic
shape-function weights may be zero or negative. To override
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

The [nonlinear diffusion example](../../examples/nonlinear_diffusion.f90)
defines $k(u)=2+u$, solves a manufactured problem with Newton and line search,
and writes a VTU file. Its optional argument selects the output path.

The [Neumann tensor example](../../examples/neumann_tensor_diffusion.f90)
demonstrates anisotropic conductivity, compatible natural boundary fluxes,
and the default zero-mean gauge.

The [tetrahedral example](../../examples/tetrahedral_diffusion.f90) assembles
an anisotropic 3D pure-Neumann problem using triangular boundary faces,
checks its exact solution, and writes a VTU file.

The [quadratic hexahedral example](../../examples/quadratic_hexahedral_diffusion.f90)
uses a 20-node cube and an 8-node boundary face to recover a quadratic
manufactured solution.