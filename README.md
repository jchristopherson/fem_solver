# fem_solver

`fem_solver` is a Fortran 2018 finite element library organized in three
layers: a reusable numerical kernel, physics-specific formulations, and
application workflows that assemble and solve common analyses. Mesh topology,
materials, boundary data, and solver choices are supplied by the caller.

## Project structure

| Tier | Purpose | Start here |
|---|---|---|
| Kernel | Mesh and field I/O, reference elements and quadrature, mappings, sparse assembly, boundary conditions, constraints, linear/nonlinear solvers, modal and time integration. | [`src/kernel/`](src/kernel/) · [kernel guide](src/kernel/README.md) |
| Physics | Diffusion, thermal and electrical conduction, dielectric electrostatics, and structural formulations built on the kernel. | [`src/physics/`](src/physics/) · [physics guide](src/physics/README.md) |
| Application | Ready-to-use analysis workflows that connect physics assembly, constraints, solvers, and result recovery. | [`src/application/`](src/application/) · [application guide](src/application/README.md) |

## Capabilities

| Analysis area | Available capabilities |
|---|---|
| Diffusion and heat transfer | Steady, nonlinear, and transient diffusion; steady and transient thermal conduction with scalar or tensor conductivity, volumetric sources, Neumann and Robin data. |
| Electrical | Electrical conduction and conservative Joule-heating source evaluation for transfer into a separate thermal solve. Electrical and thermal analyses remain independently usable. |
| Dielectric electrostatics | Planar and spatial potential solves with dielectric materials, charge sources, and recovered electric fields and displacement. |
| Structures | Planar and 3D small-strain elasticity, finite-strain and mixed hyperelastic formulations, and thermal expansion. |
| Beams and shells | Small-strain beam and Q8 shell static/modal workflows, mixed beam-shell static/modal analysis, and beam/shell dynamics. |

The application tier currently includes:

| Workflow | Entry point |
|---|---|
| Affine-constrained sparse linear system | `solve_constrained_linear_system` |
| Dielectric electrostatics and field recovery | `solve_electrostatics` |
| Steady thermal solve and heat-flux reporting | `solve_steady_thermal` |
| Beam, shell, and mixed beam-shell static/modal analysis | `solve_*_static`, `solve_*_modes` |

For implementation details and supported element/data restrictions, use the
guide for the relevant tier. The kernel supports ASCII Gmsh MSH 4.1 input and
VTK XML output; neither Gmsh nor ParaView is a runtime dependency.

## Getting started

1. Choose the highest-level workflow that fits your problem. Start with the
   [application guide](src/application/README.md) for a complete analysis
   workflow; use the [physics guide](src/physics/README.md) when you need to
   control assembly directly; use the [kernel guide](src/kernel/README.md) for
   mesh, element, constraint, or solver APIs.
2. Browse [`examples/`](examples/) for runnable Fortran programs. For example,
   [quadratic_hexahedral_diffusion.f90](examples/quadratic_hexahedral_diffusion.f90)
   demonstrates a steady 3D thermal solve using the application workflow,
   while [electrostatics.f90](examples/electrostatics.f90) and
   [beam_cantilever.f90](examples/beam_cantilever.f90) demonstrate other
   application areas.
3. Configure the mesh and material data, apply boundary conditions using mesh
   node/cell IDs, initialize the needed constraints, and select a solver.
   The examples and tier guides show the expected data ordering and units.

## Dependencies

- CMake 3.24 or newer.
- A Fortran 2018 compiler, a C compiler, and OpenMP support for Fortran.
- `linalg` 4.1.0 or newer, `autodiff` 1.1 or newer, and `diffeq` 3.6.0 or
  newer. CMake uses installed packages when available and fetches compatible
  sources otherwise; fetching requires network access.
- BLAS and LAPACK for the numerical backends. ARPACK can be used when
  available; `linalg` provides a reference fallback.

## Build, test, and examples

Configure with tests and examples enabled, then build and run the test suite:

```sh
cmake -S . -B build -DBUILD_TESTING=ON -DBUILD_FEM_SOLVER_EXAMPLES=ON
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

Both options are disabled unless requested. To build just the library, omit
`-DBUILD_TESTING=ON` and `-DBUILD_FEM_SOLVER_EXAMPLES=ON`. With a
multi-configuration generator such as Visual Studio, add `--config Debug` or
`--config Release` to the build command and `-C Debug` or `-C Release` to
`ctest`.

Compiler-specific CMake presets are provided in
[`CMakePresets.json`](CMakePresets.json). See [STYLE_GUIDE.md](STYLE_GUIDE.md)
for contribution and formatting conventions.

### 3D perforated cantilever example

[`solid_bracket.f90`](examples/solid_bracket.f90) imports a Gmsh mesh of a
240 x 80 x 20 mm cantilever with a 24 mm through-hole. It clamps the x=0
face and applies a uniform -1 MPa y-traction to the opposite face. The
aluminum-like material has Young's modulus 70 GPa and Poisson's ratio 0.33.
The model uses small-strain linear elasticity, quadratic tetrahedra, and SI
units. It demonstrates physical groups, sparse assembly, constraints,
iterative solution, equilibrium checks, and stress recovery.

For example, after building with the `gfortran-debug-shared` preset, run
from the repository root on Windows:

```powershell
cmake --preset gfortran-debug-shared
cmake --build --preset gfortran-debug-shared --target solid_bracket
.\build\gfortran-debug-shared\examples\bin\solid_bracket.exe `
    examples\solid_bracket.msh solid_bracket.vtu
```

The first argument is the mesh path; the optional second argument is the
VTU output path, which is replaced if it already exists. The example reports
the area-averaged loaded-face deflection, applied force, support reaction,
and free-DOF residual. The applied force and reaction should be approximately
-1600 N and +1600 N in y, respectively; the supplied mesh gives an
area-mean y deflection of approximately -0.135 mm. The broad deflection
check is a regression check, not an analytical reference. These checks do
not establish mesh convergence or validate a particular stress peak.

Open the VTU in ParaView. Use **Warp By Vector** with `displacement` and a
visually useful scale factor (for example 100); the enlargement is only for
display. Color by point `stress_von_mises` in Pa or by
`displacement_magnitude` in meters. The file also contains the clamp and
load surface elements: their cell stress values have
`recovered_field_valid = 0` because recovery is performed on volume cells.
To view only solid cells, apply **Threshold** to the *cell* array
`recovered_field_valid`, selecting 1, before warping and coloring.
Recovered tensors are averaged before principal and von Mises stresses are
calculated; nodal averaging smooths gradients. The clamp edges can also
produce stress singularities, so do not treat the largest displayed value as
a mesh-independent design stress.

The checked-in mesh requires neither Gmsh nor Python to run. To regenerate it
or perform a refinement study, install the Gmsh Python package separately and
run [`bracket_mesh.py`](examples/bracket_mesh.py). For example:

```powershell
python -m pip install gmsh
python examples\bracket_mesh.py
python examples\bracket_mesh.py --size 0.009 --output bracket_fine.msh
.\build\gfortran-debug-shared\examples\bin\solid_bracket.exe `
    bracket_fine.msh bracket_fine.vtu
```

The first mesh command replaces `examples\solid_bracket.msh`. `--size` is an
approximate far-field element size in meters (default 0.012); the mesh is
refined near the hole. Compare deflections and stresses away from singular
edges on successively finer meshes before drawing engineering conclusions.

### Imported 3D aluminum example

[`butt_stock.f90`](examples/butt_stock.f90) imports
[`Butt Stock.msh`](examples/Butt%20Stock.msh), fixes all translations on
physical surface 582, and applies a uniform positive X traction on surface
581 with a total resultant of 1 kN. It assumes millimetres and an isotropic
aluminum material with E = 70,000 MPa and Poisson's ratio 0.33. Displacements
are in mm and stresses are in MPa. The supplied mesh uses linear tetrahedra;
these can be stiff in bending, so perform a mesh-convergence study before
using results for design decisions. The example uses GMRES with LINALG's
elasticity-aware algebraic multigrid preconditioner and checks the free-DOF
residual and support reactions.

After enabling examples, build `butt_stock` and run, for example on Windows:

```powershell
cmake --build --preset gfortran-debug-shared --target butt_stock
.\build\gfortran-debug-shared\examples\bin\butt_stock.exe `
    "examples\Butt Stock.msh" butt_stock.vtu
```

In ParaView, use **Warp By Vector** with `displacement` and color by point
`stress_von_mises`. Increase the warp scale for visualization only. The VTU
contains boundary cells, which do not have recovered volume stress: use a
cell-data **Threshold** of 1 on `recovered_field_valid` to show the solid
cells. Stress averaging smooths gradients, and the ideal fixed boundary can
produce singular peaks. Force balance and solver convergence are checked, but
do not establish mesh convergence or validate peak stress.

Opt-in performance benchmarks and measurement guidance are described in the
[benchmark guide](benchmarks/README.md).
