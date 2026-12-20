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

Opt-in performance benchmarks and measurement guidance are described in the
[benchmark guide](benchmarks/README.md).
