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

## Interpretation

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

See [README.md](README.md) for reproduction and timing boundaries.
