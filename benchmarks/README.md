# FEM benchmarks

These opt-in benchmarks create structured meshes in memory, check numerical
results, and print wall-clock times in seconds. They do not write result files.
The optional integer argument controls mesh subdivisions (1 through 80; the
structural benchmark requires at least 2). Large 3D meshes may require
substantial memory and solver time:

| Executable | Model | Default |
|---|---|---:|
| `benchmark_electrostatic` | Unit-square Q4 dielectric capacitor; linear potential and electric field. | 24 x 24 cells |
| `benchmark_thermal` | Unit-cube H20 solid; manufactured `T = x^2` and heat flux. | 4 x 4 x 4 cells |
| `benchmark_structural` | Unit-length Timoshenko beam and Q8 shell strip; static and first modal solution. | 48 beam and 12 shell cells |
| `benchmark_mixed` | Q8 shell strip with a conforming beam stiffener; static and first modal solution. | 12 shell and 24 beam cells |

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
in this library is currently serial; solver-library threading may still
affect solve times. Performance results are machine- and workload-dependent.
See the [local baseline](BASELINE.md) for a measured example.
