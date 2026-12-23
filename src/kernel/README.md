# FEM kernel

## Mesh and output

The kernel provides a mesh representation, an abstract `mesh_reader` and an
abstract `mesh_writer`. Concrete implementations can be replaced without
changing the mesh representation. `gmsh_reader` reads ASCII Gmsh MSH 4.1;
`vtu_writer` writes ASCII VTK XML unstructured grids for ParaView, and
`csv_writer` writes one row per node. Neither Gmsh nor ParaView is a runtime
dependency.

The reader supports linear point, line, triangle, quadrilateral, tetrahedron,
hexahedron, wedge, and pyramid cells, plus quadratic lines, triangles, 8- and
9-node quadrilaterals, 10-node tetrahedra, and 20-node hexahedra, including
mixed-dimensional meshes. Other higher-order cells, binary files and
parametric nodes are reported as errors. Nodes must precede elements. Physical
names and entity
physical tags are retained, including overlapping, unnamed and empty
groups; other unrecognized MSH sections are ignored. Original node and
element tags are retained.
Coordinates have three components even in 2D. Connectivity uses one-based node
indices, library `cell_*` type identifiers, and VTK-compatible node ordering.
The Gmsh reader converts node ordering where necessary.

Each `mesh%physical_groups` entry has a dimension, positive tag, optional
name, and cell indices into the mesh. Use `collect_physical_group` to
resolve a dimension and either a tag or a name into external cell IDs and
deduplicated node IDs, in mesh order. These IDs can be assigned directly to
Neumann/Robin or Dirichlet targets, respectively. A missing group, duplicate
name within a dimension, or invalid selector reports an error. Empty groups
return empty arrays. If elements and physical names are present, an
`Entities` section is required to resolve their membership.

```fortran
use iso_fortran_env, only : int64
use fem_kernel, only : mesh, collect_physical_group
type(mesh) :: model
integer(int64), allocatable :: cells(:), nodes(:)
character(:), allocatable :: error

! Populate model with a reader before selecting a named curve.
call collect_physical_group(model, 1, cells, nodes, error, name='boundary')
if (len(error) /= 0) error stop error
```

Writers accept optional scalar nodal fields. VTU includes mesh topology and
fields; CSV contains node IDs, coordinates and fields, but not cell topology.
All I/O methods return an empty allocatable error string on success or a
nonempty message on failure. Writers replace the specified output file.

```fortran
use iso_fortran_env, only : real64
use fem_kernel, only : mesh, nodal_field, gmsh_reader, vtu_writer, csv_writer
implicit none
type(mesh) :: model
type(nodal_field) :: temperature(1)
type(gmsh_reader) :: reader
type(vtu_writer) :: vtk
type(csv_writer) :: csv
character(:), allocatable :: error

call reader%read('model.msh', model, error)
if (len(error) /= 0) error stop error
temperature(1)%name = 'temperature'
allocate(temperature(1)%values(size(model%node_ids)))
temperature(1)%values = 0.0_real64
call vtk%write('model.vtu', model, error, temperature)
if (len(error) /= 0) error stop error
call csv%write('nodes.csv', model, error, temperature)
if (len(error) /= 0) error stop error
```

For vector point data, use `vtu_writer%write_with_vectors` with optional scalar
`fields` and an array of `nodal_vector_field` objects. Each vector's `values`
has shape `(2,number of nodes)` or `(3,number of nodes)`. Two-component input
is padded with a zero Z component. For a vector named `displacement`, the VTU
contains the three-component `displacement` array and scalar arrays
`displacement_x`, `displacement_y`, `displacement_z`, and
`displacement_magnitude`. Values and magnitudes must be finite; all generated
point-data names must be distinct from each other and from scalar names.
Multiple vectors can hold separate mode shapes in the same file. Use ParaView's
Warp By Vector filter and select the desired mode. A mode shape's sign and
amplitude depend on its normalization; its deformation scale is not a
physical displacement unless explicitly specified.

The same method accepts optional `cell_fields` and `cell_vectors` arrays of
`cell_field` and `cell_vector_field`, respectively, in mesh cell order. Cell
vectors also produce component and magnitude arrays; their names must be
unique within the cell-data namespace, independently of point-data names.
Cell field values must be finite.

Optional `metadata` accepts `vtu_scalar_metadata` entries, written as VTU
dataset field data. For example, a scalar named `frequency_mode_001_Hz` can
record the frequency associated with a vector named `mode_001`. The caller
supplies mode shapes, frequencies and normalization; the writer does not
perform modal analysis.

## Structural modes

`solve_modes` computes the eigenpairs nearest a real shift from assembled
symmetric stiffness and mass matrices. It applies the constraint transform
to both matrices, expands modes with homogeneous constraints, and mass
normalizes them. Negative eigenvalues are retained; only positive eigenvalues
have real natural frequencies `sqrt(lambda)/(2*pi)`.

```fortran
use iso_fortran_env, only : real64
use fem_kernel, only : modal_options, modal_info, solve_modes
type(modal_options) :: options
type(modal_info) :: info
real(real64), allocatable :: eigenvalues(:), modes(:,:)
character(:), allocatable :: error

! Assemble stiffness and mass and initialize constraints before this call.
options%count = 3
options%shift = -1.0d0
call solve_modes(stiffness, mass, constraints, options, eigenvalues, modes, info, error)
if (len(error) /= 0) error stop error
```

The shift must make `K - shift*M` nonsingular. A negative shift can avoid
rigid-body zero modes when the stiffness is positive semidefinite. The caller
is responsible for symmetric stiffness and positive semidefinite mass, and
for selecting an equilibrium state before assembling a finite-strain solid
tangent. Beam and shell stiffnesses are currently small-strain and do not
include geometric prestress; thermal loads alone do not add prestress to
those stiffnesses. Consistent shell mass retains massless drilling rotations.
For singular mass, `options%basis_size` may need to be smaller than its default
and no larger than the effective mass rank. By default, the shifted system
uses ILUT-preconditioned GMRES. Set `options%use_sparse_direct = .true.` to
factor the shifted stiffness once and reuse the sparse factors in each
Lanczos iteration, as in the
[cable-stayed bridge example](../../examples/modal/cable_stayed_bridge.f90).
Factorization, shifted solve, and ARPACK failures are reported through
`error` and `info`; no drilling mass is added.
Eigenpair residuals are checked against the Frobenius-norm backward error
using `options%residual_tolerance`.
The [modal elasticity example](../../examples/modal_elasticity.f90) exports
three mode vectors and their frequencies to a single VTU file.

For transient output, write one VTU per output time and call
`write_pvd_collection(filename, times, files, error)`. `times` must be finite,
nonempty and strictly increasing. Each corresponding filename is interpreted
relative to the PVD file's directory; the caller must create those VTUs and
keep the references valid. The collection writer does not write or check the
referenced files. Open the PVD in ParaView to animate the actual physical
times. Use consistent field names and mesh topology across snapshots. The
[transient elasticity example](../../examples/transient_elasticity.f90)
writes displacement and velocity vectors and a PVD collection.

## Boundary condition descriptions

`dirichlet_condition`, `neumann_condition`, and `robin_condition` extend the
abstract `boundary_condition` type. Each describes one field component,
identified by a field name and a one-based component number. Dirichlet targets
are node IDs; Neumann and Robin targets are IDs of boundary cells (edges in 2D
or faces in 3D). IDs refer to `mesh%node_ids` and `mesh%cell_ids`, not array
indices. Repeated IDs denote the same target, not repeated loads. IDs may be
any integers accepted by the mesh; the Gmsh reader itself requires positive IDs.

Dirichlet data prescribes $u$; Neumann data prescribes $q$; Robin data
describes $a u + b q = g$. The outward natural boundary quantity $q$ has
units and a sign convention defined by the physics layer. Use multiple
conditions for different vector components. Boundary values are scalar
`boundary_value` objects evaluated at a three-component position and a time.
`constant_boundary_value` is provided; extend `boundary_value` and implement
`evaluate` for spatially or temporally varying data.

```fortran
use iso_fortran_env, only : int64
use fem_kernel, only : dirichlet_condition, constant_boundary_value
implicit none
type(dirichlet_condition) :: fixed
character(:), allocatable :: error

fixed%field_name = 'temperature'
fixed%target_ids = [10_int64, 20_int64]
fixed%value = constant_boundary_value(300.0d0)
call fixed%validate(error)
if (len(error) /= 0) error stop error
```

`validate` checks the description's required allocations and basic metadata,
not whether IDs exist, cells are actually on the boundary, the field/component
exists, or values are physically meaningful. The physics and solver layers
must perform those checks and apply the conditions; Robin coefficients,
including whether $b$ is nonzero, are not checked. The descriptions do not
assemble or enforce themselves; see the linear-system section for Dirichlet
enforcement.

## Reference elements and quadrature

`create_element` constructs a polymorphic `reference_element` for each
currently supported 1D, 2D and 3D mesh topology: 2- and 3-node lines,
3- and 6-node triangles, 4-, 8-, and 9-node quadrilaterals, 4- and 10-node
tetrahedra, 8- and 20-node hexahedra, 6-node wedges, and 5-node pyramids. The
abstract type can be extended for
other element families. `reference_nodes` returns coordinates in mesh
connectivity order. `evaluate` returns shape values and, optionally,
derivatives with respect to reference coordinates. Derivatives use the
autodiff dependency.

Lines use $[-1,1]$ with endpoints followed by the midpoint for a 3-node line.
The reference triangle and tetrahedron have nonnegative coordinates whose sum
is at most one. Quadrilaterals and hexahedra use $[-1,1]$ in each coordinate.
The 20-node hexahedron uses VTK ordering: eight corners, four bottom edges,
four top edges, then four vertical edges. It uses quadratic serendipity
interpolation, without face-center or interior nodes.
The wedge uses the reference triangle times $[-1,1]$; its first three nodes
are $(0,0,-1)$, $(0,1,-1)$, $(1,0,-1)$, matching the kernel's mesh
ordering. The pyramid uses $0 \le z \le 1$ and
$\lvert x\rvert,\lvert y\rvert \le 1-z$, with its apex at $(0,0,1)$.
Pyramid shape values are defined at the apex, but gradients there are
path-dependent and evaluation returns an error when they are requested.
All element evaluations permit extrapolation except at singular pyramid
positions; nonfinite inputs and results return errors.

`create_quadrature` generates reference rules for these element types and for
linear and quadratic lines. Its degree parameter ranges from 0 to 13 and
guarantees exact integration of reference-domain polynomials of that **total**
degree or less. Rules use tensor-product Gauss-Legendre integration and
coordinate transformations, so they are not necessarily minimal-point rules.
Pyramid shape functions, distorted-element mappings, and physical integrands
can be nonpolynomial; polynomial exactness does not guarantee their exact
integration. Choosing an adequate rule remains the caller's responsibility.

```fortran
use iso_fortran_env, only : real64
use fem_kernel, only : reference_element, create_element, &
    quadrature_rule, create_quadrature, cell_triangle6
implicit none
class(reference_element), allocatable :: element
type(quadrature_rule) :: rule
real(real64), allocatable :: values(:), gradients(:,:)
character(:), allocatable :: error

call create_element(cell_triangle6, element, error)
if (len(error) /= 0) error stop error
call create_quadrature(cell_triangle6, 4, rule, error)
if (len(error) /= 0) error stop error
call element%evaluate(rule%points(:,1), values, error, gradients)
if (len(error) /= 0) error stop error
```

### Physical mapping

`map_gradients_2d` maps reference derivatives of a partition-of-unity
interpolation to physical XY derivatives. It takes coordinates with shape
`(2, node_count)` and reference gradients with shape `(node_count, 2)` and
returns gradients in that same shape and the positive Jacobian determinant.
The caller selects the reference point and performs quadrature. The routine
rejects nonfinite inputs, inconsistent dimensions, inverted or numerically
singular mappings, and unrepresentable outputs. It does not apply any
axisymmetric measure.

`map_gradients_surface` maps reference derivatives for a surface embedded in
3D. It returns Cartesian tangential gradients, the two reference tangents,
their oriented unit normal and the positive surface integration factor.
The normal direction follows the cross product of the first tangent with the
second; unlike a solid Jacobian, its orientation cannot be judged without
an external reference direction. Degenerate and numerically singular
surfaces are rejected at the supplied point; the caller must check geometry
and consistent orientation throughout the element. This mapping alone does
not implement shell mechanics.

`map_gradients_3d` provides the corresponding mapping for solid cells, with
coordinate shape `(3, node_count)` and gradient shape `(node_count, 3)`.
It validates positive orientation and nonsingularity at the supplied point.

## Assembly

`nodal_dof_map` assigns a uniform positive number of DOFs per node in mesh
node order. With $c$ components per node, one-based node index $i$ and
component index $j$ map to global DOF $(i-1)c+j$. `cell_dofs` returns
indices in connectivity order, with components within each node. It uses
cell array indices, not external cell IDs. The map copies the mesh
connectivity at initialization; rebuild it after changing the mesh.
All nodes are numbered, including isolated nodes and nodes used only by
boundary cells; callers must manage any unused DOFs.

`assembly_target` is an extensible interface for accumulating local
contributions. `csr_assembler` implements it using sparse triplets and
returns an `linalg_sparse` CSR matrix and a global vector. Local matrices
and vectors are supplied by the caller; either or both may be added.
Matrices may be nonsymmetric, and repeated local-to-global indices are
summed. `finalize` returns a snapshot with sorted, unique CSR columns,
retaining explicit zeros created by cancellation. It does not reset the
accumulator. Reinitialization clears it. Additions and reinitializations
with invalid input leave existing contributions unchanged. The accumulator
is not thread-safe.

```fortran
use iso_fortran_env, only : real64
use fem_kernel, only : mesh, nodal_dof_map, csr_assembler
use linalg_sparse, only : csr_matrix
implicit none
type(mesh) :: model
type(nodal_dof_map) :: map
type(csr_assembler) :: assembler
type(csr_matrix) :: matrix
integer, allocatable :: dofs(:)
real(real64), allocatable :: local_matrix(:,:), local_vector(:), rhs(:)
character(:), allocatable :: error

! Populate model and compute local_matrix and local_vector in physics code.
call map%initialize(model, 1, error)
if (len(error) /= 0) error stop error
call assembler%initialize(map%size(), error)
if (len(error) /= 0) error stop error
call map%cell_dofs(1, dofs, error)
if (len(error) /= 0) error stop error
call assembler%add(dofs, error, matrix=local_matrix, vector=local_vector)
if (len(error) /= 0) error stop error
call assembler%finalize(matrix, rhs, error)
if (len(error) /= 0) error stop error
```

### Reusing the sparsity pattern and threaded assembly

A Newton iteration changes matrix values but not the positions of the
nonzeros. `csr_pattern` holds those positions, so that later assemblies need
not store and sort triplets. `update_pattern` constructs it from the cells of
one topological dimension and returns at once if they have not changed:

```fortran
type(csr_pattern) :: pattern    ! Keep this between iterations.

call map%update_pattern(model, 3, pattern, error)
if (len(error) /= 0) error stop error
call assembler%initialize_with_pattern(pattern, error)
if (len(error) /= 0) error stop error
! Add cells and finalize as above.
```

Every pattern entry is retained, including zeros, so the matrix structure is
constant and a direct solver can keep its symbolic analysis. Adding a nonzero
entry outside the pattern is an error. For other DOF layouts, call
`pattern%update(ndof, offsets, dofs, error)` with the global DOFs of each cell.
`pattern%revision()` changes whenever the structure is rebuilt.

The pattern also colors the cells so that no two cells of a color share a DOF.
Threads can then add the cells of one color without locks, and the values do
not depend on the number of threads:

```fortran
matrix = pattern%create_matrix()
do color = 1, pattern%color_count()
    call pattern%color_range(color, first, last)
    !$omp parallel do private(cell, dofs, local_matrix, valid)
    do k = first, last
        cell = pattern%colored_cell(k)
        ! Compute dofs and local_matrix for this cell with thread-safe code.
        call pattern%scatter(dofs, local_matrix, matrix%values, valid)
    end do
    !$omp end parallel do
end do
```

Here `cell` counts only the cells supplied to the pattern, so it differs from
the mesh index when the mesh also contains boundary cells. `valid` is false if
an entry is outside the pattern. `scatter` does not check for overflow; check
that the finished values are finite.

The nodal map does not model variable DOF counts, constraints, or named
fields. Callers with other layouts may supply their own global indices
directly to an `assembly_target`. Assembly does not compute local
contributions or apply boundary conditions.

## Linear systems and prescribed DOFs

`collect_dirichlet_dofs` translates Dirichlet descriptions for one named
nodal field into global DOFs and evaluated values. The caller supplies the
mesh, its `nodal_dof_map`, the field name, the conditions, and the evaluation
time. The map must have been initialized for that mesh's current node order;
the routine checks the node count but cannot verify that ordering. Target IDs
must each identify exactly one mesh node. Components must exist in the map.
Duplicate prescriptions are coalesced if their values agree exactly;
conflicting values are errors. Values, target coordinates, and time must be
finite. An open-addressed index maps mesh IDs to nodes.

`apply_dirichlet_dofs` accepts those arrays, or directly supplied global DOFs,
and produces an independent CSR system. It subtracts prescribed-column
contributions from free rows, removes constrained columns and rows, and sets
each constrained row to an identity equation. Nonzero prescribed values and
nonsymmetric matrices are supported; a symmetric matrix remains symmetric.
Duplicate DOFs must have exactly equal values. Empty constraint lists are
allowed. The original matrix and RHS are unchanged, allowing reactions to be
computed from `A*x - rhs` after the solve. Outputs are unallocated on failure.
This enforces essential constraints only; Neumann and Robin contributions
still need physics-specific assembly.

`linear_system_solver` defines the sparse linear solve interface;
`csr_gmres_solver` implements restarted GMRES through `linalg`. It starts
from zero and defaults to no preconditioner; set `use_ilut` for an ILUT
right preconditioner. Its controls are `relative_tolerance`,
`absolute_tolerance`, `restart` (zero selects the linalg default),
`max_matvecs`, and `drop_tolerance`. Convergence requires the true residual
to satisfy `norm2(rhs - A*x) <= relative_tolerance*norm2(rhs) +
absolute_tolerance`. The matvec budget counts backend-requested products,
not the final true-residual check. `iterative_solver_info` reports the
backend status, convergence, counts, and residual norms. Invalid input,
ILUT breakdown, and failure to converge return a nonempty error and an
unallocated solution; no preconditioner fallback is attempted. A small
residual does not prove that the matrix is nonsingular or the solution unique.

`csr_direct_solver` factors the matrix instead of iterating. Prefer it when
GMRES converges slowly, as it does for thin solids, or when one matrix serves
several right-hand sides. It uses Cholesky for a symmetric positive definite
matrix and pivoted LU otherwise, and needs more memory than GMRES for a large
3D mesh. It extends `linear_system_solver`, so it can replace GMRES anywhere;
that route factors on every call. To reuse the factors:

```fortran
type(csr_direct_solver) :: solver

call solver%factor(reduced_matrix,error)
do i = 1, load_count
    call solver%solve_factored(loads(:,i),x,error)
end do
```

A solution whose relative residual stays above `relative_tolerance`, 1e-10 by
default, is returned as an error.

The following block continues the assembly example above:

```fortran
block
    use fem_kernel, only : dirichlet_condition, constant_boundary_value, &
        collect_dirichlet_dofs, apply_dirichlet_dofs, csr_gmres_solver, &
        iterative_solver_info
    type(dirichlet_condition) :: condition, conditions(1)
    type(csr_matrix) :: constrained
    type(csr_gmres_solver) :: solver
    type(iterative_solver_info) :: info
    integer, allocatable :: fixed_dofs(:)
    real(real64), allocatable :: fixed_values(:), constrained_rhs(:), solution(:)

    ! Use an actual node ID from model and the field represented by map.
    condition%field_name = 'temperature'
    condition%target_ids = [model%node_ids(1)]
    condition%value = constant_boundary_value(300.0d0)
    conditions(1) = condition
    call collect_dirichlet_dofs(model, map, 'temperature', conditions, 0.0d0, &
        fixed_dofs, fixed_values, error)
    if (len(error) /= 0) error stop error
    call apply_dirichlet_dofs(matrix, rhs, fixed_dofs, fixed_values, &
        constrained, constrained_rhs, error)
    if (len(error) /= 0) error stop error
    call solver%solve(constrained, constrained_rhs, solution, info, error)
    if (len(error) /= 0) error stop error
end block
```

With the tested Windows MinGW gfortran 15.2 shared build, assigning a
polymorphic boundary value directly to an element of a condition array can
produce an invalid dispatch table. Initialize a scalar condition and copy it
into the array as shown above.

## Multipoint constraints

`constraint_manager` represents fixed affine constraints as
`u = offset + T*q`, where `u` contains all DOFs and `q` contains independent
DOFs. `coordinates` extracts independent DOFs from a full vector, and
`expand` projects those coordinates onto the constraint manifold.
Pass `homogeneous=.true.` to `expand` to form `T*q` without the offset,
for example when expanding velocities for fixed affine constraints.
`reduce_vector` computes `T^T*r` and `reduce_matrix` computes `T^T*K*T`.
Therefore the reduced residual includes the virtual work of dependent DOFs;
it is not generally just the residual entries at the independent DOFs.

`initialize_relations` accepts sparse slave–master relations
`u(slave) = offset + sum(weight*u(master))`. Its `row_ptr`, `masters`, and
`weights` arrays describe one CSR-style row per slave. DOFs and row pointers
are one-based. Slaves must be unique; a master cannot repeat within a row.
Nonzero dependencies may be chained but must not form a cycle. Zero weights
do not create dependencies. A prescribed DOF is a relation with no masters;
an empty slave list describes an unconstrained system. This path expands
relations in dependency order and stores a sparse transform. Prescribed-only
systems use direct extraction instead of sparse matrix products.

```fortran
use iso_fortran_env, only : real64
use fem_kernel, only : constraint_manager
type(constraint_manager) :: constraints
real(real64), allocatable :: full(:)
character(:), allocatable :: error

! u(1) = 1 + 2*u(2); u(2) = 2 + 3*u(3); u(4) = -1.
call constraints%initialize_relations(4, [1,2,4], [1d0,2d0,-1d0], &
    [1,2,3,3], [2,3], [2d0,3d0], error)
if (len(error) /= 0) error stop error
call constraints%expand([2d0], full, error)
if (len(error) /= 0) error stop error
! full is [17, 8, 2, -1].
```

For general equations, `initialize_equations` accepts a finite, nonempty
`linalg` CSR matrix `C` and right-hand side `d` for `C*u = d`. It scales
equation rows and uses column-pivoted QR to select independent DOFs. It
rejects dependent or numerically rank-deficient equations, including
consistent redundant equations. This general path densifies `C` and can
produce a dense transform; use the sparse relations path for large
slave–master systems. Either initializer leaves the previous manager intact
on a reported error. A manager remains fixed during a solve; rebuild it when
constraint coefficients or prescribed values change.

### Bonded bodies with separate meshes

A bonded tie joins bodies whose meshes touch but share no nodes. The nodes of
one surface, the **slaves**, are projected onto the faces of the other, the
**masters**. Each slave DOF then follows the master shape functions at that
point:

`u(slave) = sum(N(master)*u(master))`

A tie is therefore a set of multipoint constraints, with no penalty stiffness
to choose and no extra unknowns. It applies equally to displacement,
temperature or electric potential. The mesh may contain any number of bodies
and ties.

```fortran
use fem_kernel, only : bonded_tie, create_bonded_tie, &
    initialize_tied_constraints, collect_physical_group
type(bonded_tie) :: ties(1)

call collect_physical_group(model, 2, master_cells, master_nodes, error, &
    name='Coarse_Body_Surface')
if (len(error) /= 0) error stop error
call collect_physical_group(model, 2, slave_cells, slave_nodes, error, &
    name='Fine_Body_Surface')
if (len(error) /= 0) error stop error
call create_bonded_tie(model, master_cells, slave_nodes, 1d-6, ties(1), error)
if (len(error) /= 0) error stop error
! DOF_MAP numbers the field; DOFS and VALUES are its prescribed DOFs.
call initialize_tied_constraints(constraints, dof_map, ties, dofs, values, &
    error)
```

The same `ties` serve every field on the mesh. Master faces are surface cells,
or line cells for a planar mesh.

- **Make the finer mesh the slave.** Only slave nodes are tied. If a slave
  face spans many master faces, most of the interface goes unconnected.
- **Tolerance** is the largest distance that is bonded. Nodes farther away stay
  free and are listed in `untied`, so the surfaces may overlap only partly.
  Keep it small: a displacement tie across a real gap does not follow
  rotation. An interface with nothing to tie is an error.
- **Prescribed values win.** A prescribed DOF at a slave node drops its tie; the
  optional `overridden` argument counts them.
- A node may be a slave in only one tie. A master of one tie may be a slave in
  another as long as the ties do not form a loop.
- **Accuracy.** Rigid motion and uniform fields are always transferred exactly.
  Fields with a gradient across the interface are exact only if the slave mesh
  subdivides the master mesh. Otherwise the error is confined to the interface
  and falls in proportion to the element size, so do not rely on local fluxes
  or stresses at the bond.

For uniform heat flow through two tied blocks, with an exact flow of 2:

| Master divisions | Slave divisions | Largest temperature error | Heat flow |
|---:|---:|---:|---:|
| 2 | 4 | 1e-15 | 2.0000 |
| 4 | 6 | 0.022 | 1.9976 |
| 8 | 12 | 0.011 | 1.9988 |
| 12 | 8 | 0.027 | 1.992 |
| 8 | 2 | 0.50 | 1.164 |

The last row shows the cost of making the much coarser mesh the slave.

## Nonlinear systems

Extend `nonlinear_problem` to provide the full residual and its consistent
CSR tangent. Both callbacks may update temporary workspace but **must not
commit material history**. Every residual and tangent evaluation, including
rejected line-search trials, must be derived from the caller's committed
state. The caller commits the final material state only after convergence;
the solver never commits or rolls it back.

The residual callback returns an allocated error string and one of:

- `nonlinear_ok`: finite residual available and an empty error string.
- `nonlinear_retry`: trial is outside the evaluation domain; line search may
  reduce the step. The diagnostic may be empty. This status is fatal for the
  initial evaluation or when line search is disabled.
- `nonlinear_error`: fatal error; return a diagnostic.

An unallocated error string, a fatal or unknown status, a nonfinite residual,
or a tangent error stops the solve. The tangent callback returns an empty
error on success and a diagnostic on failure.

`newton_solver%solve` projects the initial full vector using a
`constraint_manager`, evaluates the full residual, and solves
`(T^T*K*T)*dq = -T^T*r` through a supplied `linear_system_solver`. Each
line-search trial evaluates only the residual, not the tangent. The default
Armijo backtracking uses `0.5*norm2(T^T*r)**2` as the merit function and the
actual directional derivative, including for inexact linear corrections.
The solver rejects a non-descent direction. `use_line_search` can be disabled
for full Newton steps. `backtrack_factor`, `armijo_factor`, and
`max_backtracks` control backtracking.

Convergence requires `norm2(T^T*r) <= max(absolute_tolerance,
relative_tolerance*initial_norm)`; a small step alone is not convergence.
`max_iterations` limits accepted updates. `nonlinear_solver_info` contains
the residual and tangent evaluation counts, rejected trials, norms, and
the most recent linear-solve diagnostics. On failure, the error is nonempty
and the input/output vector retains its last accepted feasible iterate.
The optional full residual output is allocated only on success and includes
reactions; recover it before committing history if needed. Convergence does
not prove uniqueness or guarantee that the solution is physically stable.

The complete callback and solve example in
[`fem_nonlinear_solvers_tests.f90`](../../test/fem_nonlinear_solvers_tests.f90)
also exercises recoverable trials and multipoint constraints.

## Second-order dynamics

`dynamic_problem` supplies the full internal-minus-external force and its
displacement tangent at a given time. `integrate_generalized_alpha` solves
`M*a + C*v + force(t,u) = 0` in the free coordinates of a fixed affine
`constraint_manager`. Mass and optional viscous damping are constant CSR
matrices. The caller must supply a displacement satisfying the constraints,
velocity and acceleration satisfying their homogeneous form, and an initial
acceleration satisfying reduced equilibrium. The solver checks constraint
compatibility but does not calculate or check initial equilibrium.

`generalized_alpha_options%adaptive` chooses between fixed stepping and
step doubling. The adaptive controller compares one full step with two half
steps using displacement and velocity tolerances, and accepts the two-half
step state. Accepted adaptive output points do not include the intermediate
half steps. `rho_infinity` controls high-frequency dissipation and defaults to
one; the reported acceleration is the generalized-alpha algorithmic state,
not necessarily an independently equilibrated end-point acceleration.
Changing step sizes forfeits the fixed-step method's usual spectral guarantees.

Two input times return the initial state and every accepted end point. Three
or more input times return only those requested states, without interpolation.
Fixed-step requested times, including the final time, must align with the
configured step. Adaptive steps must respect `min_step` and `max_step`, so a
requested time closer than `min_step` can cause an error. On failure, result
arrays are unallocated; `generalized_alpha_info` retains progress diagnostics.

As with Newton, callbacks must not commit material history. In particular,
adaptive stepping discards the full-step trial and any rejected half-step
paths. A force failure reported as `nonlinear_retry` can trigger a smaller
adaptive step after Newton's line search is exhausted; fatal callback errors,
tangent errors, and other Newton failures terminate integration. Automatic
retry for Newton nonconvergence is not implemented.
Time-dependent constraint relations and material trial/commit/rollback
management are not implemented. See the
[structural dynamics example](../../examples/transient_elasticity.f90).

`integrate_bdf_dynamics` is an alternative DIFFEQ BDF path for the same
force interface, constant mass and optional damping. It eliminates fixed
affine constraints and integrates reduced displacement and velocity as a
first-order system, using a sparse analytical Jacobian. Unlike
generalized-alpha, it needs no initial acceleration. Initial displacement
and velocity must satisfy the affine and homogeneous constraints, and at
least one free coordinate is required. The reduced mass must be suitable
for the BDF solve. A caller-configured `bdf` instance controls tolerances;
its output buffer is cleared at the start of the solve.

Two times return accepted BDF points; a longer grid returns the requested
times. Output arrays are unallocated on failure. Force callback statuses
and tangent errors propagate through DIFFEQ. This reduced path does not
implement general nonlinear holonomic constraints.

By default, DIFFEQ solves the linear systems of a large model with ILUT-
preconditioned GMRES. Beam models, and stiff models in general, can need so
many iterations that a direct solver is far faster. One is available for
this formulation:

```fortran
type(bdf) :: integrator

call use_structural_bdf_solver(integrator)
call integrate_bdf_dynamics(problem,mass,constraints,integrator,times, &
    displacement,velocity,output_times,us,vs,error)
```

It uses `v = du/dt` to eliminate velocity exactly, leaving one system with
half the unknowns, `K + c0*(c0*M + C)`, where `c0` is the leading BDF
coefficient. That matrix is factored by sparse Cholesky, or by LU when it is
not symmetric positive definite. The symbolic analysis is reused while the
sparsity pattern stays the same, and every solution is checked against the
full system. It is meant only for `integrate_bdf_dynamics`; other equations
make the integration fail with an error.

The factorization is oneMKL PARDISO when LINALG is built with
`LINALG_ENABLE_MKL_PARDISO`, and LINALG's portable one otherwise. With LINALG
4.2, this solver was faster than the default with either factorization in every
beam and solid measured. Factors of solid meshes fill in much more than those
of beams, so its advantage shrinks and its memory use grows for large solids.
See the [measured times](../../benchmarks/BASELINE.md#condensed-bdf-solver).

`use_direct_ode_solver` is the counterpart for first-order equations
`M*dq/dt = f(t,q)`, such as transient diffusion and heat transfer. It factors
DIFFEQ's iteration matrix `c0*M - df/dq` by the same methods, keeps the
symbolic analysis while the sparsity pattern is unchanged, and checks every
solution against the original matrix. Call it on a `bdf` or `rosenbrock`
instance before the integration:

```fortran
call use_direct_ode_solver(integrator)
```

It suits meshes up to tens of thousands of free 3D equations. Beyond that, the
memory for the factors grows faster than the mesh, so compare it with the
default. See the
[measured times](../../benchmarks/BASELINE.md#transient-heat-conduction).

`integrate_bdf_ggl` instead uses DIFFEQ's stabilized index-1 GGL formulation
for autonomous holonomic constraints `g(u)=0`. Extend
`holonomic_constraints` to provide the constraint residual, its Jacobian
`G = dg/du`, and curvature `DG(u)[direction]*velocity`. These callbacks
use the same `nonlinear_ok`, `nonlinear_retry`, and `nonlinear_error`
statuses as force evaluations. They must accept off-manifold trials and
must not commit history. Constraints depending explicitly on time are not
supported.

Supply the full constant mass, optional constant damping, independent
constraint count, and initial displacement and physical velocity. The
initial state must satisfy both `g(u)=0` and `G*v=0` within the supplied
absolute constraint tolerance. The solver computes initial multipliers;
no initial acceleration is needed. A nonsingular physical mass and
independent constraints are required; symmetric positive-definite mass
is sufficient for the required constraint systems to be nonsingular.
Optional `alpha` and `beta` set the nonnegative stabilization rates.

The output includes force multipliers `lambda` and kinematic multipliers
`mu`: the equations use `M*a = -force - C*v - G^T*lambda` and
`u_dot = v + G^T*mu`. Two times return accepted BDF points; a longer grid
returns interpolated states at the requested times. Neither accepted nor
interpolated states are projected onto the constraint manifold, so monitor
constraint drift. All output arrays are unallocated on failure. Callback
statuses and DIFFEQ numerical failures propagate to the caller.

The GGL path currently uses a dense finite-difference Jacobian of the full
augmented system, with serial callback evaluations and sparse physical-mass
solves. It can therefore be expensive for large FEM models; use the sparse
reduced-coordinate path above for fixed affine constraints when suitable.
The [GGL tests](../../test/fem_ggl_dynamics_tests.f90) show a nonlinear
constraint and multiplier usage.