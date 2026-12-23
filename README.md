# fem_solver

**Finite element analysis in modern Fortran—from reusable numerical building
blocks to ready-to-use analysis workflows.**

`fem_solver` is a Fortran 2018 library for building and solving finite element
models. It includes formulations for thermal, electrical, electrostatic, and
structural problems, backed by shared mesh, assembly, constraint, and solver
tools. Choose a high-level workflow for a common analysis, or work directly
with the physics and kernel APIs when you need more control.

## Build Status
[![CMake](https://github.com/jchristopherson/fem_solver/actions/workflows/cmake.yml/badge.svg)](https://github.com/jchristopherson/fem_solver/actions/workflows/cmake.yml)

## Architecture at a glance

| Tier | Purpose | Start here |
|---|---|---|
| Kernel | Mesh and field I/O, reference elements and quadrature, mappings, sparse assembly, boundary conditions, constraints, bonded ties between separately meshed bodies, linear/nonlinear solvers, modal and time integration. | [`src/kernel/`](src/kernel/) · [kernel guide](src/kernel/README.md) |
| Physics | Diffusion, thermal and electrical conduction, dielectric electrostatics, and structural formulations built on the kernel. | [`src/physics/`](src/physics/) · [physics guide](src/physics/README.md) |
| Application | Ready-to-use analysis workflows that connect physics assembly, constraints, solvers, and result recovery. | [`src/application/`](src/application/) · [application guide](src/application/README.md) |

## What can it solve?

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
VTK XML output. Gmsh and ParaView are optional tools, not runtime dependencies.

## Getting started

1. Pick your level of control: use the [application guide](src/application/README.md)
   for complete analysis workflows, the [physics guide](src/physics/README.md)
   to control formulation and assembly, or the [kernel guide](src/kernel/README.md)
   for mesh, element, constraint, and solver APIs.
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
- `linalg` 4.2.1 or newer, `autodiff` 1.1 or newer, and `diffeq` 3.6.0 or
  newer. CMake uses installed packages when available and fetches compatible
  sources otherwise; fetching requires network access.
- BLAS and LAPACK for the numerical backends. ARPACK can be used when
  available; `linalg` provides a reference fallback.

## OpenMP and threading

OpenMP is required to build and link the library, but that does not mean every
analysis automatically uses multiple cores. Mixed hyperelastic problems share
their element calculations between threads, with results that do not depend on
the thread count. Other physics assemblers are serial, partly because they can
call user-supplied functions that may not be thread-safe. A `csr_assembler`
instance is not thread-safe; do not add contributions to the same assembler
concurrently. The kernel's
[`csr_pattern`](src/kernel/README.md#reusing-the-sparsity-pattern-and-threaded-assembly)
supports threaded assembly in your own code. LINALG, which provides the
sparse and iterative solvers, does use OpenMP in size-dependent operations
such as sparse matrix-vector products, Krylov dot products and norms, and
some preconditioner work. It uses work thresholds to avoid parallel-region
overhead when there is too little work to share; for example, triangular
preconditioner solves estimate work at each dependency level, so some levels
may run serially even in a large solve. The actual parallelism therefore
depends on both problem size and structure, and more threads are not
guaranteed to speed up every solve.

Set `OMP_NUM_THREADS` before starting the program to limit the OpenMP team
used for assembly and by LINALG (for example, `$env:OMP_NUM_THREADS = "4"` in PowerShell or
`OMP_NUM_THREADS=4` in a POSIX shell). Benchmark realistic problem sizes and
thread counts. If the linked BLAS is also threaded, configure its thread
limit as well to avoid oversubscription. For concurrent independent solves,
use separate mutable solver and assembly objects, ensure callbacks are
thread-safe, and avoid creating competing thread pools.

LINALG 4.2.1 is the oldest supported version because earlier ones, when built
with GNU Fortran and oneMKL, leave threads and memory behind after each
portable Cholesky factorization.

## Intel Fortran and large models

Intel Fortran places automatic and temporary arrays on the stack, where those
of a large model overflow it, usually as a crash without a useful message. The
build therefore compiles this library, and the dependencies it fetches, with
`-heap-arrays`, and passes that option on to Fortran targets linking to
`fem_solver`. Dependencies found already installed, and programs built without
CMake, need the same option (`/heap-arrays` on Windows) added by hand.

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

When consuming an installed static build with Intel MKL, enable C or C++ as
well as Fortran in the consuming CMake project. CMake's BLAS finder needs one
of those languages to detect MKL, for example:

```cmake
project(my_project LANGUAGES Fortran C)
find_package(fem_solver CONFIG REQUIRED)
```

Compiler-specific CMake presets are provided in
[`CMakePresets.json`](CMakePresets.json). See [STYLE_GUIDE.md](STYLE_GUIDE.md)
for contribution and formatting conventions.

### Electrostatic quadrupole lens

[`quadrupole_lens.f90`](examples/electrostatics/quadrupole_lens.f90) solves
the potential in the air surrounding four electrodes using the supplied
[Gmsh mesh](examples/electrostatics/Quadrupole%20Lens). The mesh has 223,044
nodes and quadratic tetrahedral volume elements; its millimeter coordinates
are converted to meters for the analysis.

Air is modeled as a homogeneous, charge-free dielectric with relative
permittivity 1.0006. Electrodes 1 and 3 (physical surfaces 25 and 27) are
held at +100 V, and electrodes 2 and 4 (surfaces 26 and 28) at -100 V: a
200 V difference between electrode pairs. The outer air-box boundary is
insulating, not grounded.

The plots show the potential, equipotential surfaces, and electric-field
lines around the lens. Potential is in volts. These are results for the
supplied mesh and idealized boundary conditions; mesh convergence has not
been established.

<table>
<tr>
<td width="50%" align="center">
<img src="examples/electrostatics/Potential.png" alt="Potential and field lines along the quadrupole lens" width="100%">
<br><strong>Potential along the lens</strong><br>
<sub>Potential in V, with electric-field lines.</sub>
</td>
<td width="50%" align="center">
<img src="examples/electrostatics/Potential%20Contours.png" alt="Equipotential surfaces around the quadrupole electrodes" width="100%">
<br><strong>Equipotential surfaces</strong><br>
<sub>Surfaces colored by potential.</sub>
</td>
</tr>
<tr>
<td colspan="2" align="center">
<img src="examples/electrostatics/Potential%20Counters%20w%20Field%20Lines.png" alt="Equipotential surfaces and electric-field lines in the quadrupole lens" width="70%">
<br><strong>Equipotentials and electric-field lines</strong>
</td>
</tr>
</table>

After enabling examples, build and run it from the repository root, for
example with a single-configuration CMake generator on Windows:

```powershell
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_FEM_SOLVER_EXAMPLES=ON
cmake --build build --target quadrupole_lens
.\build\examples\bin\quadrupole_lens.exe `
    "examples\electrostatics\Quadrupole Lens" `
    "examples\electrostatics\quadrupole_lens.vtu"
```

Open the VTU in ParaView to view `potential`, `electric_field` (V/m), and
`electric_displacement` (C/m²). Recovered vectors are averaged over volume
cells and nodes; use `recovered_field_valid` to identify valid values.
See the [example guide](examples/electrostatics/README.md) for more details.

### Flexible coupling under torque and misalignment

[`coupling.f90`](examples/elasticity/coupling.f90) solves the supplied
[Gmsh mesh](examples/elasticity/Coupling) of an aluminum coupling using
3D small-strain elasticity. The mesh is in millimeters; the assumed material
properties are E = 70,000 MPa and Poisson's ratio 0.33.

Physical surface 350 is fixed. Surface 351 is tied to a rigid input shaft
whose reference point lies on the global Z axis at the midpoint of the
input bore. Its X translation is prescribed to +0.08 mm, while its Y and Z
translations and all three rotations are free. A +2 N·m moment is applied
about Z. The rigid-shaft assumption allows the bore to rotate rather than
artificially fixing the X displacement of every bore node. The solver
reports the shaft motion, interface force and moment, fixed-support force,
and reduced equilibrium residual.

On the supplied mesh, the maximum nodal displacement magnitude is about
0.456 mm and the maximum point-averaged von Mises stress is about 539 MPa.
The shaft's free Y translation is about 0.146 mm and its Z rotation is
about 0.0331 rad. These are results of this particular mesh and idealized
boundary condition, not validated design allowables.

<table>
<tr>
<td width="50%" align="center">
<img src="examples/elasticity/Von_Mises_Stress.png" alt="Von Mises stress in the flexible coupling" width="100%">
<br><strong>Von Mises stress</strong><br>
<sub>In MPa; displacement enlarged 5 times.</sub>
</td>
<td width="50%" align="center">
<img src="examples/elasticity/Displacement.png" alt="Displacement magnitude in the flexible coupling" width="100%">
<br><strong>Displacement magnitude</strong><br>
<sub>In mm; displacement enlarged 5 times.</sub>
</td>
</tr>
</table>

After enabling examples, build and run the example, for example on Windows:

```powershell
cmake --preset gfortran-debug-shared
cmake --build --preset gfortran-debug-shared --target coupling
.\build\gfortran-debug-shared\examples\bin\coupling.exe `
    examples\elasticity\Coupling coupling.vtu
```

The second argument is an optional VTU output path. In ParaView, threshold
the cell field `recovered_field_valid` to 1 to isolate the solid, then use
**Warp By Vector** with `displacement` and color by point `stress_von_mises`
or the magnitude of `displacement`. The plots use averaged recovered
stresses. 

### Large-deformation rubber bellows example

[`bellows.f90`](examples/hyperelasticity/bellows.f90) is a commented
introduction to large nonlinear models. It imports
[`Bellows.msh`](examples/hyperelasticity/Bellows.msh), fixes physical surface
51, and moves surface 52 by (5, 5, 10) mm. The rubber is a nearly
incompressible Mooney-Rivlin material in mixed T10/P1 elements. Its constants
are assumed values for a generic 40 Shore A rubber; replace them with fitted
test data for design work. Units are N, mm and MPa.

<table>
<tr>
<td width="50%" align="center">
<img src="examples/hyperelasticity/Displacement_vs_Reference.png" alt="Displacement magnitude of the bellows over its undeformed mesh" width="100%">
<br><strong>Displacement magnitude</strong><br>
<sub>In mm. The black mesh is the undeformed shape.</sub>
</td>
<td width="50%" align="center">
<img src="examples/hyperelasticity/Von_Mises_Stress_vs_Reference.png" alt="Von Mises stress in the bellows over its undeformed mesh" width="100%">
<br><strong>Von Mises stress</strong><br>
<sub>In MPa. The largest values are where the top fold meets the neck.</sub>
</td>
</tr>
</table>

The motion is applied in adaptive increments, each started by a tangent
predictor and solved by Newton iteration with LINALG's interface to the oneMKL
PARDISO direct solver. LINALG builds that interface only when
`LINALG_ENABLE_MKL_PARDISO` is on, which requires oneMKL; otherwise the
example is skipped. An installed LINALG must have been built with the same
option. Intel Fortran (`ifx`) is shown here, from an Intel oneAPI command
prompt:

```bat
cmake -S . -B build\ifx-pardiso -G Ninja -DCMAKE_C_COMPILER=cl ^
    -DCMAKE_Fortran_COMPILER=ifx -DCMAKE_BUILD_TYPE=Release ^
    -DBUILD_SHARED_LIBS=OFF -DLINALG_ENABLE_MKL_PARDISO=ON ^
    -DBUILD_FEM_SOLVER_EXAMPLES=ON
cmake --build build\ifx-pardiso --target bellows
build\ifx-pardiso\examples\bin\bellows.exe ^
    examples\hyperelasticity\Bellows.msh
```

This writes `Bellows.vtu` beside the mesh. In ParaView, use **Warp By Vector**
with `displacement` and a scale factor of 1.

### Cable-stayed bridge modal analysis

[`cable_stayed_bridge.f90`](examples/modal/cable_stayed_bridge.f90) computes
the first ten natural modes of a two-tower bridge with a 144 m main span
and two 72 m side spans. The concrete deck uses 576 quadratic shell
elements, and 900 beam elements model the steel girders, cross-members,
towers, and stays. The tower bases are fixed; the abutments restrain
transverse and vertical translation, with longitudinal movement allowed
at the right abutment.

The plots show the warped mode shapes, colored by normalized translation
magnitude. The warp is for visualization, not a prediction of displacement
under load. The example uses linear elastic stiffness without cable
prestress or sag, and mesh convergence has not been assessed.

<table>
<tr>
<td width="50%" align="center">
<img src="examples/modal/Mode_1.png" alt="Cable-stayed bridge mode 1 at 0.6172 Hz" width="100%">
<br><strong>Mode 1 — 0.6172 Hz</strong>
</td>
<td width="50%" align="center">
<img src="examples/modal/Mode_2.png" alt="Cable-stayed bridge mode 2 at 0.8179 Hz" width="100%">
<br><strong>Mode 2 — 0.8179 Hz</strong>
</td>
</tr>
<tr>
<td width="50%" align="center">
<img src="examples/modal/Mode_3.png" alt="Cable-stayed bridge mode 3 at 0.8539 Hz" width="100%">
<br><strong>Mode 3 — 0.8539 Hz</strong>
</td>
<td width="50%" align="center">
<img src="examples/modal/Mode_4.png" alt="Cable-stayed bridge mode 4 at 1.1093 Hz" width="100%">
<br><strong>Mode 4 — 1.1093 Hz</strong>
</td>
</tr>
<tr>
<td width="50%" align="center">
<img src="examples/modal/Mode_5.png" alt="Cable-stayed bridge mode 5 at 1.2345 Hz" width="100%">
<br><strong>Mode 5 — 1.2345 Hz</strong>
</td>
<td width="50%" align="center">
<img src="examples/modal/Mode_6.png" alt="Cable-stayed bridge mode 6 at 1.4563 Hz" width="100%">
<br><strong>Mode 6 — 1.4563 Hz</strong>
</td>
</tr>
<tr>
<td width="50%" align="center">
<img src="examples/modal/Mode_7.png" alt="Cable-stayed bridge mode 7 at 1.8498 Hz" width="100%">
<br><strong>Mode 7 — 1.8498 Hz</strong>
</td>
<td width="50%" align="center">
<img src="examples/modal/Mode_8.png" alt="Cable-stayed bridge mode 8 at 2.0564 Hz" width="100%">
<br><strong>Mode 8 — 2.0564 Hz</strong>
</td>
</tr>
<tr>
<td width="50%" align="center">
<img src="examples/modal/Mode_9.png" alt="Cable-stayed bridge mode 9 at 2.3349 Hz" width="100%">
<br><strong>Mode 9 — 2.3349 Hz</strong>
</td>
<td width="50%" align="center">
<img src="examples/modal/Mode_10.png" alt="Cable-stayed bridge mode 10 at 2.4350 Hz" width="100%">
<br><strong>Mode 10 — 2.4350 Hz</strong>
</td>
</tr>
</table>

Build and run the example from the repository root, for example on Windows:

```powershell
cmake --preset gfortran-release-shared -DBUILD_FEM_SOLVER_EXAMPLES=ON
cmake --build --preset gfortran-release-shared --target cable_stayed_bridge
.\build\gfortran-release-shared\examples\bin\cable_stayed_bridge.exe `
    examples\modal\cable_stayed_bridge.pvd
```

Open the generated PVD collection in ParaView and apply **Warp By Vector**
with `mode_shape`. Use the time controls to select a mode; each step is
the mode number, not physical time. The
[example guide](examples/modal/README.md) shows how to display the
frequency as a label that updates with the selected mode.

### Thermally actuated MEMS example

[`mems_actuator.f90`](examples/coupled/mems_actuator.f90) solves a silicon
actuator in three one-way steps: steady current flow, transient heating, and
the thermal expansion at each output time. The device and handle layers are
meshed separately and share no nodes.
[Bonded ties](src/kernel/README.md#bonded-bodies-with-separate-meshes) join
them for temperature and displacement. They are left untied for the electric
potential because an unmodeled oxide insulates them.

The example applies 5 V across the actuator, uses a resistivity of
0.01 ohm-cm, and holds the bottom of the handle layer fixed and at ambient
temperature. Every other surface is insulated: cooling through air and by
radiation, the thermal resistance of the oxide, and the change of properties
with temperature are all neglected. Build and run it from the repository root:

```powershell
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_FEM_SOLVER_EXAMPLES=ON
cmake --build build --target mems_actuator
.\build\examples\bin\mems_actuator.exe
```

A run takes two to three minutes and writes `mems_actuator.pvd` and nine
`.vtu` files, about 320 MB in total, to `examples/coupled`. Git ignores them.
In ParaView, open the `.pvd` file and use **Warp By Vector** with
`displacement`; the motion is a few micrometers, so use a large scale factor.

The results at 10 s follow the three steps: the potential drives a current,
the current heats the thin beams, and their expansion pushes the shuttle.

<table>
<tr>
<td width="50%" align="center">
<img src="examples/coupled/Potential_Final.png" alt="Electric potential in the MEMS actuator" width="100%">
<br><strong>Electric potential</strong><br>
<sub>In V. Only the actuator carries current.</sub>
</td>
<td width="50%" align="center">
<img src="examples/coupled/Joule_Heating_Final.png" alt="Joule heating in the MEMS actuator" width="100%">
<br><strong>Joule heating</strong><br>
<sub>In W/m<sup>3</sup>, concentrated in the thin beams.</sub>
</td>
</tr>
<tr>
<td width="50%" align="center">
<img src="examples/coupled/Temperature_Final.png" alt="Temperature of the MEMS device" width="100%">
<br><strong>Temperature</strong><br>
<sub>In K. The handle base is held at ambient.</sub>
</td>
<td width="50%" align="center">
<img src="examples/coupled/Displacement_Final_w_Reference.png" alt="Displacement magnitude of the MEMS device over its undeformed mesh" width="100%">
<br><strong>Displacement magnitude</strong><br>
<sub>In meters, motion enlarged. The black mesh is the undeformed shape.</sub>
</td>
</tr>
</table>

Animations of the transient:
[potential](examples/coupled/Transient_Voltage_Animation.mp4),
[Joule heating](examples/coupled/Transient_Joule_Heating_Animation.mp4),
[temperature](examples/coupled/Transient_Temperature_Animation.mp4), and
[displacement](examples/coupled/Transient_Displacement_Animation.mp4).

To check the ties, the model was also solved on a mesh whose layers share
their interface nodes. Values are at 10 s:

| Mesh | Peak temperature (K) | Actuator X (um) | Front X (um) | Rear X (um) |
|---|---:|---:|---:|---:|
| Separate, tied | 407.98 | -1.576 | -2.650 | -0.515 |
| Shared nodes | 408.83 | -1.593 | -2.676 | -0.523 |

[`mems_mesh.geo`](examples/coupled/mems_mesh.geo) rebuilds the mesh with Gmsh.
Run it in `examples/coupled`:

```powershell
gmsh -3 mems_mesh.geo -o mems_actuator.msh
```

Opt-in performance benchmarks and measurement guidance are described in the
[benchmark guide](benchmarks/README.md).
