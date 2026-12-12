# fem_solver

A finite element library organized into a format-independent kernel, a physics
tier, and an application tier. The latter two tiers are currently placeholders.
See the [kernel documentation](src/kernel/README.md) for implemented kernel
features and APIs.

## Dependencies

- A Fortran 2018 compiler, a C compiler, and OpenMP for Fortran.
- CMake 3.24 or newer.
- `linalg` 4.0.3 or newer, `autodiff` 1.1 or newer, and `diffeq` 3.4.1 or
  newer. CMake fetches dependencies when suitable packages are not found.
- BLAS, LAPACK, and ARPACK as required by `linalg`.

## Build and test

```sh
cmake -S . -B build -DBUILD_TESTING=ON
cmake --build build
ctest --test-dir build --output-on-failure
```

Compiler-specific CMake configure presets are also provided in
`CMakePresets.json`.
