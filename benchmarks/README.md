# FEM benchmarks

These opt-in benchmarks create structured meshes in memory, check numerical
results, and print wall-clock times in seconds. They do not write result files.
The optional integer argument controls mesh subdivisions (1 through 80; the
structural benchmark requires at least 2). The large electrostatic case accepts
2 through 1,024; the transient beam accepts 2 through 50,000 beam elements.
Large meshes may require substantial memory and solver time:

| Executable | Model | Default |
|---|---|---:|
| `benchmark_electrostatic` | Unit-square Q4 dielectric capacitor; linear potential and electric field. | 24 x 24 cells |
| `benchmark_thermal` | Unit-cube H20 solid; manufactured `T = x^2` and heat flux. | 4 x 4 x 4 cells |
| `benchmark_structural` | Unit-length Timoshenko beam and Q8 shell strip; static and first modal solution. | 48 beam and 12 shell cells |
| `benchmark_mixed` | Q8 shell strip with a conforming beam stiffener; static and first modal solution. | 12 shell and 24 beam cells |
| `benchmark_large_electrostatic` | Q4 capacitor with a repeated reduced CSR operator workload and an ILUT-preconditioned GMRES solve. | 320 x 320 cells, 102,399 free equations |
| `benchmark_transient_beam` | Clamped Timoshenko beam with an axial vibration; fixed-step generalized-alpha and adaptive structural BDF. | 16,667 beam cells, 100,002 free structural equations |
| `benchmark_transient_thermal` | Unit-cube H20 solid; decay of `sin(pi*x)` with adaptive BDF, using DIFFEQ's default linear solver and the direct solver. | 4 x 4 x 4 cells |
| `benchmark_thermal_integrators` | Unit-cube H20 solid; BDF and Rosenbrock with three heat loads and four tolerances. | 4 x 4 x 4 cells |

The structural and mixed strips are clamped at x=0, with normal rotations
constrained to remove massless drilling DOFs in the modal solve. The mixed
benchmark compares the stiffened response to the shell-only response.
Benchmark coefficients are dimensionless and consistent within each problem.
The scalar benchmarks call the same assembly, constrained-solve, and recovery
operations as the application workflows separately so those phases can be
timed.

Configure a release build, with your Fortran/C compilers and dependencies
available, then build:

```sh
cmake -S . -B build-bench -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_FEM_SOLVER_BENCHMARKS=ON
cmake --build build-bench --parallel
```

For example, run `build-bench/benchmarks/thermal/benchmark_thermal 4`.
Executables have the usual `.exe` suffix on Windows. Set `OMP_NUM_THREADS`
before launching the program; also control the BLAS implementation's thread
count (for example `MKL_NUM_THREADS=1`) to avoid oversubscription. When both
benchmarks and `BUILD_TESTING` are enabled, small smoke cases are registered
with CTest. The printed OpenMP maximum is not a measurement of how many
threads each solver kernel actually used. Timing uses the Fortran 64-bit
system clock; its reported tick rate does not necessarily imply equivalent
measurement accuracy.

For the large case, run `benchmark_large_electrostatic` with no argument to
use the default size, or pass a subdivision count to scale it. Its runtime
OpenMP team-size probe is a separate parallel region and does not prove that a
particular solver kernel used that team. It reports the reduced matrix size
and stored-entry count, 200 warmed-up applications of the same CSR operator
used by GMRES, and the complete solver time including ILUT setup. The product
workload includes the operator's input validation; it excludes operator
construction and correctness checks. It is not a full solve, and repeatedly
using one vector can benefit from caching. The solve and product are checked
against the analytical potential and an independently evaluated CSR product.
The solve uses ILUT-preconditioned GMRES with relative tolerance `1e-11` and
at most 5,000 matrix products. Field recovery is omitted from this case.

The transient beam runs both methods on the same stiffness and consistent mass
matrices. Its initial condition is the discrete fundamental axial mode; each
integrator's final displacement and velocity are checked against that mode's
semidiscrete analytical response. BDF evolves both displacement and velocity
and therefore has twice as many state equations; its linear systems are solved
by the kernel's condensed direct solver (`use_structural_bdf_solver`). Generalized-alpha uses ten
fixed steps of 0.01; BDF uses adaptive stepping with relative tolerance `1e-7`
and absolute tolerance `1e-9`, so their times are not an equal-accuracy or
equal-work comparison. Both integrate from 0 to 0.1. The reported error is
the largest absolute displacement error or velocity error divided by the
modal frequency, over all DOFs at the final time. Assembly and each
integration are timed separately; integrations include their internal matrix
setup, solves, and output processing. Check available memory before increasing
either large benchmark's size, particularly on a shared machine.

The transient thermal case integrates the same problem twice, first with
DIFFEQ's default linear solver and then with `use_direct_ode_solver`. Both use
relative tolerance `1e-6` and absolute tolerance `1e-8` and are checked
against the analytical decay at time 0.1. Each time covers the whole
integration, including assembly. DIFFEQ does not count the factorizations of a
custom solver, so that count is zero for the direct solver.

The thermal integrator case compares DIFFEQ's BDF and Rosenbrock integrators,
both with `use_direct_ode_solver`. It starts from `sin(pi*x)` and applies no
source (`decay`), a source of `10*sin(60*t)` (`smooth`), or a source of 20 for
0.025 <= t < 0.045 and from t = 0.075 (`pulses`). Output is requested every
0.01 up to 0.1, and the absolute tolerance is a tenth of the relative one. The
reported error is the largest nodal difference at any output time from a BDF
solution with relative tolerance `1e-10`, so it excludes the mesh error. The
result is printed as comma-separated values. Computing the reference takes
longer than the runs it checks.

In short, Rosenbrock was faster and more accurate for the pure decay. BDF was
faster for both varying loads, although Rosenbrock was usually the more
accurate of the two at a given tolerance. See
[the measurements](BASELINE.md#bdf-and-rosenbrock).

Assembly timings include element integration, accumulation, and CSR
finalization; the existing APIs do not expose separate phase timings.
Electrostatic and thermal recovery timings include a second assembly performed
by their reporting routines. Constraint-and-solve timings include reduction,
solver setup, solve, and expansion. Mixed workflow timings include all
assembly and solver work; the separately timed shell-only solve is a
correctness reference, not a component of the mixed timing. Mesh creation,
constraint initialization, and correctness checks are outside the timed
phases except for the separately reported mixed node-map time.

For comparisons, use the same release compiler and solver settings, record
hardware, library versions, thread affinity, mesh sizes, and environment,
and compare repeated runs at one and multiple thread counts. Element assembly
in these benchmarks is serial; solver-library threading may still affect solve
times. Performance results are machine- and workload-dependent.
See the [local baseline](BASELINE.md) for a measured example.
