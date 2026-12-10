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
9-node quadrilaterals, and 10-node tetrahedra, including mixed-dimensional
meshes. Other higher-order cells, binary files and parametric nodes are
reported as errors. Nodes must precede elements. Other MSH sections,
including physical groups and entity metadata, are ignored and are not
available for boundary conditions. Original node and element tags are retained.
Coordinates have three components even in 2D. Connectivity uses one-based node
indices, library `cell_*` type identifiers, and VTK-compatible node ordering.
The Gmsh reader converts node ordering where necessary.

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
including whether $b$ is nonzero, are not checked. Boundary conditions are
descriptions only, not assembled or enforced.

## Reference elements and quadrature

`create_element` constructs a polymorphic `reference_element` for each
currently supported 2D and 3D mesh topology: 3- and 6-node triangles, 4-,
8-, and 9-node quadrilaterals, 4- and 10-node tetrahedra, 8-node hexahedra,
6-node wedges, and 5-node pyramids. The abstract type can be extended for
other element families. `reference_nodes` returns coordinates in mesh
connectivity order. `evaluate` returns shape values and, optionally,
derivatives with respect to reference coordinates. Derivatives use the
autodiff dependency. Physical mappings and physical gradients are not yet
implemented.

The reference triangle and tetrahedron have nonnegative coordinates whose sum
is at most one. Quadrilaterals and hexahedra use $[-1,1]$ in each coordinate.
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

The nodal map does not model variable DOF counts, constraints, or named
fields. Callers with other layouts may supply their own global indices
directly to an `assembly_target`. Assembly does not compute local
contributions or apply boundary conditions; solvers are not yet implemented.