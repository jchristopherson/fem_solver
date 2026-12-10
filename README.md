# fem_solver

A finite element library organized into a format-independent kernel, a physics
tier, and an application tier. The latter two tiers are currently placeholders.

## Kernel mesh and output

The kernel currently provides a mesh representation, an abstract `mesh_reader`
and an abstract `mesh_writer`. Concrete implementations can be replaced without
changing the mesh representation. `gmsh_reader` reads ASCII Gmsh MSH 4.1;
`vtu_writer` writes ASCII VTK XML unstructured grids for ParaView, and
`csv_writer` writes one row per node. Neither Gmsh nor ParaView is a runtime
dependency.

The initial reader supports linear point, line, triangle, quadrilateral,
tetrahedron, hexahedron, wedge, and pyramid cells, plus quadratic lines,
triangles, 8- and 9-node quadrilaterals, and 10-node tetrahedra, including
mixed-dimensional meshes. Other higher-order cells, binary files and
parametric nodes are reported
as errors. Nodes must precede elements. Other MSH sections, including physical
groups and entity metadata, are ignored and are not available for boundary
conditions; they will require additional mesh metadata support. Original node
and element tags are retained. Coordinates have three components even in 2D.
Connectivity uses one-based node indices, library `cell_*` type identifiers,
and VTK-compatible node ordering. The Gmsh reader converts node ordering where
necessary.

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

Assembly, boundary conditions, elements, quadrature and solvers are not yet
implemented. The existing autodiff dependency is available for future
element-level differentiation; the mesh and I/O layer does not depend on it.
