# Benchmark baseline: 2026-12-12

This is a local reference measurement, not a performance guarantee. The machine
was shared and not isolated from background activity.

## Setup

- Intel Core i7-4790K, 4 physical cores / 8 logical processors; Windows 10 Home
  10.0.19045.
- GNU Fortran 15.2.0, CMake/Ninja release build (`-O3`), shared libraries;
  linalg 4.0.3, diffeq 3.4.1, autodiff 1.1.0, ARPACK-NG 3.9.1, Intel oneMKL
  runtime for BLAS/LAPACK.
- `OMP_DYNAMIC=FALSE`, `MKL_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`;
  `OMP_NUM_THREADS` set as shown. No explicit affinity or pinning was set.
- Three separate process runs per case and thread count; the table gives the
  median wall time in seconds. First-use library setup is included in the
  phase where it occurs. Mesh and constraint setup are excluded except for
  the separately reported mixed node-map time.
- The Fortran 64-bit system clock reported 10,000,000 ticks per second.
- Electrostatic: 50 x 50 Q4 cells, 2,601 nodes, 22,801 full-matrix entries.
  Thermal: 6 x 6 x 6 H20 cells, 1,225 nodes, 55,765 full-matrix entries.
  Structural: 96 beam cells and 24 Q8 shell cells (97 and 123 nodes).
  Mixed: 48 beam and 24 Q8 shell cells, 123 union nodes.

## Timings

| Case / phase | 1 thread | 2 threads | 4 threads |
|---|---:|---:|---:|
| Electrostatic assembly, including CSR finalization | 0.106 | 0.110 | 0.105 |
| Electrostatic constraints and solve | 0.131 | 0.135 | 0.120 |
| Electrostatic recovery, including reassembly | 0.122 | 0.097 | 0.097 |
| Thermal assembly, including CSR finalization | 0.070 | 0.070 | 0.078 |
| Thermal constraints and solve | 0.099 | 0.101 | 0.103 |
| Thermal recovery, including reassembly | 0.072 | 0.072 | 0.073 |
| Beam stiffness assembly, including CSR finalization | 0.00039 | 0.00035 | 0.00036 |
| Beam constraints and static solve | 0.00265 | 0.00265 | 0.00267 |
| Beam mass assembly, including CSR finalization | 0.00046 | 0.00044 | 0.00045 |
| Beam modal solve | 0.048 | 0.044 | 0.047 |
| Shell stiffness assembly, including CSR finalization | 0.096 | 0.085 | 0.083 |
| Shell constraints and static solve | 0.095 | 0.092 | 0.099 |
| Shell mass assembly, including CSR finalization | 0.00471 | 0.00456 | 0.00520 |
| Shell modal solve | 1.120 | 1.099 | 1.123 |
| Mixed node map | 0.000017 | 0.000017 | 0.000016 |
| Mixed static workflow | 0.168 | 0.173 | 0.181 |
| Mixed modal workflow | 1.061 | 1.030 | 1.051 |
| Shell-only static reference for mixed case | 0.175 | 0.168 | 0.174 |

Variability was significant: for example, the mixed modal runs ranged from
1.053 to 1.112 seconds at one thread and 0.994 to 1.070 seconds at four
threads. The median difference is therefore not evidence of a reliable
parallel speedup. More repetitions on an isolated machine and larger models
are needed.

## Numerical checks and mesh refinement

Each run checks the manufactured or structural response before reporting
success. A representative one-thread run gave maximum potential and field
errors of `7.3e-10` and `6.7e-9` for the electrostatic case, and temperature
and heat-flux errors of `4.5e-11` and `2.5e-10` for the thermal case. The beam
tip displacement was `-3.64583333`, matching the Timoshenko cantilever
solution. The shell static reduced residual was below `5e-10` in the
refinement cases below. Modal residuals are checked by the kernel solver.

| Shell cells | Shell tip displacement | Shell first eigenvalue | Mixed compliance | Mixed first eigenvalue |
|---:|---:|---:|---:|---:|
| 12 | -39.1543613 | 1.05186921 | 9.47310781 | 3.42972293 |
| 24 | -39.1549619 | 1.05230889 | 9.50408873 | 3.42528064 |
| 48 | -39.1570895 | 1.05241739 | 9.51496469 | 3.42372001 |

The mixed model uses twice as many beam elements as shell cells. These are
mesh-refinement observations, not independent analytical solutions for the
shell and mixed models. The mixed benchmark also verifies that the beam
stiffener reduces compliance relative to the shell-only model.

## Interpretation of the original cases

- There is no consistent, measurable thread-count improvement in these runs.
  This does not establish how larger systems or different hardware scale.
- Assembly and recovery are substantial portions of the scalar cases.
  Recovery includes a second assembly; removing redundant work may be useful
  before introducing parallelism. Current assembly is serial, and its timing
  includes CSR finalization, so this measurement cannot distinguish element
  integration from sparse accumulation/finalization.
- Shell stiffness assembly is more expensive than beam assembly in this
  workload. Shell and mixed modal solves dominate their reported phases, but
  those timings alone do not identify which internal solver operations dominate.
- `linalg` has internal OpenMP thresholds: for example, its CSR matvec uses a
  10,000-stored-entry threshold in this version. The reported counts are for
  full matrices, not necessarily the reduced/shifted matrices actually used
  by each solver. Thread activation and oversubscription must be measured,
  not assumed.

## Larger electrostatic and transient systems

The following measurements used the same machine, build, and thread-control
environment described above. The workloads were run sequentially, without
explicit affinity. These remain exploratory measurements on a shared machine.

The Q4 electrostatic case has 102,400 cells, 103,041 nodes, 102,399 free
equations, and 917,755 entries in the reduced matrix. The reported OpenMP
probe team sizes were 1, 2, and 4 respectively; this separate probe does not
establish the number of threads used inside any particular kernel. Each table
entry is the median of three process runs, in seconds.

| Phase | 1 thread | 2 threads | 4 threads |
|---|---:|---:|---:|
| Assembly including CSR finalization | 3.680 | 3.684 | 3.651 |
| Constraint reduction | 0.0125 | 0.0124 | 0.0130 |
| 200 warmed-up reduced CSR operator products | 0.1754 | 0.1388 | 0.1112 |
| GMRES including ILUT setup | 9.526 | 9.644 | 9.641 |

The 200-product ranges were 0.1673 to 0.1928, 0.1155 to 0.1424, and
0.1107 to 0.1128 seconds, respectively. Their four-thread median was about
1.58 times faster than one thread, but the end-to-end solver did not show a
corresponding improvement. The repeated-product measurement includes input
validation and reuses a single vector, so it is not a complete solver
measurement. All solves used 211 operator products; the potential error
was below `8.5e-9` and the true residual norm below `1.8e-10`.

The BDF times in this and the next two sections used DIFFEQ's built-in linear
solver. The benchmark now uses the [condensed solver](#condensed-bdf-solver).

The transient beam has 16,667 elements, 100,002 free structural equations,
and 200,004 first-order BDF state equations. Each full stiffness and mass
matrix has 500,020 stored entries. The initial condition excites the
fundamental axial mode. The table shows one process run per thread count, in
seconds; unlike the electrostatic table, these are not medians.

| Phase | 1 thread | 2 threads | 4 threads |
|---|---:|---:|---:|
| Stiffness assembly including CSR finalization | 0.047 | 0.049 | 0.051 |
| Mass assembly including CSR finalization | 0.067 | 0.066 | 0.068 |
| Generalized-alpha integration | 4.468 | 4.423 | 4.697 |
| BDF integration | 48.414 | 51.087 | 51.259 |

Generalized-alpha took ten fixed steps and BDF used adaptive steps. Their
accuracy and work differ, so their times are not a direct method comparison.
The maximum final displacement or frequency-scaled velocity error was below
`3.3e-5` for generalized-alpha and `1.5e-8` for BDF. One run per setting
does not establish transient scaling; repeat on an isolated machine and
profile solver setup and integration separately before drawing conclusions.

## Further stress test

These runs used the same build and environment as above. Because the machine
was shared and had limited available memory, processes had a 3 GiB commit
limit and were stopped if system physical or commit headroom fell below
1 GiB. Memory figures below are sampled process private bytes, not guaranteed
peak measurements. Each timing is one run, not a median.

The transient beam used 25,000 elements, 150,000 free structural equations,
and 300,000 BDF state equations:

| Phase | 1 thread | 2 threads | 4 threads |
|---|---:|---:|---:|
| Generalized-alpha integration | 5.486 | 5.565 | 5.347 |
| BDF integration | 72.282 | 73.434 | 72.004 |

Sampled private memory reached about 2.96 GB. The final displacement or
frequency-scaled velocity error was below `3.3e-5` for generalized-alpha and
`1.5e-8` for BDF. These single samples show no compelling thread-count
improvement and are not an equal-accuracy comparison between methods.

A 50,000-element beam attempt (300,000 structural equations) was stopped
after more than ten minutes, before a generalized-alpha timing was printed.
It had not hit the memory limit; no completed integration timing or numerical
result is available for that attempt.

A one-thread electrostatic run with 589,823 free equations completed in
21.560 seconds for assembly, 1.169 seconds for 200 operator products, and
155.973 seconds for the solve including ILUT setup. It used 984 solver
products, reached about 954 MB sampled private memory, and had a maximum
potential error below `3e-8`. This is a different size from the previous
electrostatic table and is not a thread-scaling comparison.

The largest completed electrostatic case used a 1,024 x 1,024 Q4 grid,
1,048,575 free equations, and 9,424,891 reduced-matrix entries:

| Phase | 1 thread | 4 threads |
|---|---:|---:|
| Assembly including CSR finalization | 39.299 | 39.009 |
| Constraint reduction | 0.119 | 0.132 |
| 200 warmed-up reduced CSR operator products | 2.147 | 1.491 |
| GMRES including ILUT setup | 438.557 | 433.556 |

The four-thread operator-product time was about 1.44 times faster in these
single samples, while the complete solver times differed by about 1%.
Further repetitions and profiling are required to establish scaling and
identify the dominant solver costs. The OpenMP team probe reported the
requested team size but does not measure solver-kernel participation. Both
solves used 1,718 matrix products, had a true residual norm below `3.2e-10`,
and had a maximum potential error below `4.6e-8`. Sampled private memory was
about 1.70 GB in each run.

## Transient solver profile

The 25,000-element beam was also profiled using separately instrumented
copies of diffeq and linalg. These are elapsed wall times from single
one-thread runs, with the same memory guard and thread settings as above;
instrumentation and shared-machine activity affect timings. Generalized-alpha
used ten fixed steps of 0.01. BDF used adaptive steps with relative tolerance
`1e-7` and absolute tolerance `1e-9`.

| Measurement | Generalized-alpha | BDF |
|---|---:|---:|
| Integration time | 5.491 s | 72.002 s |
| Accepted steps | 10 | 37 |
| Rejected steps | N/A | 7 |
| Linear solves | 10 | 120 |
| Maximum final displacement or frequency-scaled velocity error | `3.218e-5` | `1.477e-8` |

BDF used modified Newton: all 44 nonlinear attempts used that method, and
none fell back to full Newton. It built and factorized 19 iteration matrices.
The 120 sparse linear solves took 65.308 s, including 2.822 s in PGMRES setup
and 61.543 s in the GMRES core. The core includes 60.262 s in 120 ILUT
preconditioner applications and 0.576 s in sparse matrix products; these
nested times must not be added to their enclosing times. Building the
iteration matrices took 0.893 s, and factorization took 2.840 s.

The time ratio is not an equal-accuracy method comparison. In a separate
one-thread run with BDF tolerances relaxed to `1e-3` relative and `1e-5`
absolute, generalized-alpha took 5.369 s and BDF took 41.064 s. Their
respective final errors were `3.218e-5` and `4.640e-5`; BDF accepted 14
steps, rejected 6, and performed 68 linear solves. Similar final errors in
this metric do not establish equal accuracy throughout the solution.

### Isolated narrow-level experiment

The ILUT triangular solves use dependency levels. In the existing linalg
implementation, an OpenMP parallel loop is entered even for levels below
its 256-row parallel threshold. An experimental linalg copy instead runs
those narrow levels directly as serial loops, retaining the existing
parallel path for wider levels. This is not a change to the library or its
dependencies.

| One-thread measurement | Original instrumented copy | Experimental copy |
|---|---:|---:|
| Generalized-alpha integration | 5.491 s | 1.771 s |
| BDF integration | 72.002 s | 12.737 s |
| BDF ILUT preconditioner applications | 60.262 s | 0.770 s |

The experimental run had the same step, nonlinear-attempt, factorization,
and linear-solve counts and the same final errors to the reported precision.
Its 120 preconditioner applications traversed 12 million dependency levels;
11,999,880 were narrower than 256 rows. These results strongly implicate
the overhead of repeatedly entering serialized OpenMP regions for this
particular beam workload. A four-thread experimental run took 1.796 s for
generalized-alpha and 12.805 s for BDF, with the same solver counts and
similar errors; these single runs do not establish thread scaling.

The experimental copy still spent 2.972 s in BDF PGMRES setup and 2.859 s
in factorization. Avoiding repeated setup where factors and scheduling
remain valid may be worth investigating after validating a narrow-level fix
across other matrices and thread counts.

## Condensed BDF solver

These times compare DIFFEQ's default linear solver with
`use_structural_bdf_solver` in `integrate_bdf_dynamics`. They were measured on
the same machine with diffeq 3.6.0, in static release builds. The beams used
four OpenMP threads and linalg 4.1.0; the solids used eight threads and linalg
4.2.0, whose portable factorization is much faster on solids. "PARDISO" is Intel `ifx` with
`LINALG_ENABLE_MKL_PARDISO`; "portable" is GNU Fortran 15.2.0 with LINALG's own
factorization. Each time is in seconds, from one run for beams and the faster
of two for solids. In each case the two solvers
used the same tolerances and their results agreed.

| Model | BDF states | Default, PARDISO build | Condensed, PARDISO | Default, portable build | Condensed, portable |
|---|---:|---:|---:|---:|---:|
| Beam, 1,000 elements | 12,000 | 103.7 | 0.46 | 199.2 | 0.19 |
| Beam, 16,667 elements | 200,004 | - | 6.6 | - | 3.9 |
| Solid, 4 x 4 x 4 H20 | 2,160 | 2.3 | 1.0 | 1.5 | 0.6 |
| Solid, 6 x 6 x 6 H20 | 6,552 | 12.0 | 5.1 | 9.2 | 3.3 |
| Solid, 8 x 8 x 8 H20 | 14,688 | 41.1 | 15.8 | 30.1 | 12.0 |

The beams are `benchmark_transient_beam`. A dash means not measured. The
solids are a clamped unit cube of a soft material (`E = 100`, density 1),
which is favorable to the default solver; they are not part of the benchmark
programs. The shorter beam elements of a finer mesh, or a stiffer material,
make the default solver's iteration counts grow, while the cost of a direct
solve does not depend on them.

## Transient heat conduction

These times are for `benchmark_transient_thermal` on the same machine, with
eight OpenMP threads, linalg 4.2.0 and diffeq 3.6.0, in static release builds.
Each is the median of three runs in seconds (the faster of two for 20 x 20 x
20). "Before" is the version that assembled the matrices again on every
callback, run with GNU Fortran and DIFFEQ's default linear solver.
"Portable" is GNU Fortran with `MKL_NUM_THREADS=1`; "PARDISO" is Intel `ifx`
with `LINALG_ENABLE_MKL_PARDISO`.

| H20 cells | Free equations | Before | Default, portable build | Direct, portable | Default, PARDISO build | Direct, PARDISO |
|---|---:|---:|---:|---:|---:|---:|
| 4 x 4 x 4 | 295 | 5.0 | 0.16 | 0.06 | 0.15 | 0.18 |
| 8 x 8 x 8 | 2,223 | 36.9 | 1.0 | 0.55 | 1.4 | 0.54 |
| 12 x 12 x 12 | 7,319 | 135.4 | 4.6 | 2.2 | 6.3 | 1.9 |
| 16 x 16 x 16 | 17,119 | - | 12.3 | 6.8 | 14.7 | 5.0 |
| 20 x 20 x 20 | 33,159 | - | 23.6 | 15.4 | 28.7 | 11.7 |

A dash means not measured. All versions took the same number of steps, and
their errors agreed. The data here do not vary with time, which is the best
case for reusing the assembled matrices.

## BDF and Rosenbrock

These are single runs of `benchmark_thermal_integrators` with cube divisions
of 8 and 12, on the same machine with eight OpenMP threads and
`MKL_NUM_THREADS` unset, GNU Fortran 15.2.0 and the portable factorization.
"Error" is the largest difference from the reference solution at the output
times. Times vary by some tens of percent between runs; the errors and step
counts do not.

| Free equations | Load | Tolerance | BDF (s) | Rosenbrock (s) | BDF error | Rosenbrock error | BDF steps | Rosenbrock steps |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 2,223 | decay | 1e-3 | 0.34 | 0.23 | 1.3e-3 | 1.3e-4 | 14 | 3 |
| 2,223 | decay | 1e-4 | 0.47 | 0.26 | 3.1e-4 | 1.7e-5 | 19 | 6 |
| 2,223 | decay | 1e-5 | 0.32 | 0.32 | 1.2e-5 | 1.7e-6 | 20 | 9 |
| 2,223 | decay | 1e-6 | 0.39 | 0.34 | 1.6e-6 | 2.0e-7 | 32 | 14 |
| 2,223 | smooth | 1e-3 | 0.69 | 0.94 | 2.7e-3 | 1.4e-4 | 27 | 10 |
| 2,223 | smooth | 1e-4 | 0.95 | 1.58 | 1.9e-4 | 2.7e-5 | 41 | 19 |
| 2,223 | smooth | 1e-5 | 1.08 | 2.74 | 3.0e-5 | 1.5e-6 | 49 | 33 |
| 2,223 | smooth | 1e-6 | 1.41 | 4.27 | 2.5e-6 | 2.6e-7 | 73 | 57 |
| 2,223 | pulses | 1e-3 | 2.29 | 4.87 | 1.3e-3 | 8.5e-4 | 71 | 35 |
| 2,223 | pulses | 1e-4 | 2.96 | 5.70 | 3.1e-4 | 8.3e-5 | 114 | 49 |
| 2,223 | pulses | 1e-5 | 4.23 | 8.69 | 1.1e-5 | 1.0e-5 | 167 | 82 |
| 2,223 | pulses | 1e-6 | 5.63 | 10.61 | 1.3e-6 | 1.1e-6 | 241 | 107 |
| 7,319 | decay | 1e-3 | 1.32 | 0.65 | 2.4e-3 | 4.8e-5 | 15 | 3 |
| 7,319 | decay | 1e-4 | 1.62 | 0.79 | 3.8e-4 | 1.4e-5 | 19 | 5 |
| 7,319 | decay | 1e-5 | 1.68 | 1.00 | 3.3e-5 | 1.7e-6 | 26 | 8 |
| 7,319 | decay | 1e-6 | 1.85 | 1.46 | 3.0e-6 | 2.0e-7 | 35 | 13 |
| 7,319 | smooth | 1e-3 | 2.98 | 3.62 | 2.6e-3 | 3.3e-4 | 27 | 10 |
| 7,319 | smooth | 1e-4 | 4.08 | 5.85 | 4.4e-4 | 2.3e-5 | 41 | 19 |
| 7,319 | smooth | 1e-5 | 4.70 | 10.12 | 3.2e-5 | 1.7e-6 | 50 | 33 |
| 7,319 | smooth | 1e-6 | 6.38 | 17.20 | 4.1e-7 | 1.5e-7 | 83 | 58 |
| 7,319 | pulses | 1e-3 | 10.37 | 14.96 | 2.7e-3 | 6.6e-4 | 74 | 34 |
| 7,319 | pulses | 1e-4 | 16.50 | 23.68 | 3.8e-4 | 4.7e-5 | 131 | 55 |
| 7,319 | pulses | 1e-5 | 21.28 | 32.48 | 3.3e-5 | 7.9e-6 | 189 | 80 |
| 7,319 | pulses | 1e-6 | 23.91 | 40.65 | 3.3e-6 | 4.9e-7 | 253 | 111 |

- **Constant loads (`decay`).** Rosenbrock took from about half the time of BDF to
  equal time, with errors 7 to 50 times smaller. The advantage in time shrinks
  as the tolerance tightens.
- **Smoothly varying loads.** Rosenbrock took 1.2 to 3 times as long at the same
  tolerance. It was also more accurate, so for equal accuracy the two are
  close at loose tolerances and BDF is ahead at tight ones.
- **Loads switched on and off.** Rosenbrock took 1.4 to 2.1 times as long, with
  errors from about equal to eight times smaller.

Rosenbrock loses its advantage when the loads vary because each of its stages
evaluates the load at a different time, and each of those is a new load
assembly. BDF evaluates it at one time per step. A load that is expensive to
evaluate widens the gap.

See [README.md](README.md) for reproduction and timing boundaries.
