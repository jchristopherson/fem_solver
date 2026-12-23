# Quadrupole lens

The `quadrupole_lens` example reads the provided ASCII Gmsh 4.1 mesh
`Quadrupole Lens`. It converts its millimetre coordinates to metres and solves
for potential in charge-free air (relative permittivity 1.0006). Physical
surfaces 25 and 27 (electrodes 1 and 3) are held at +100 V; surfaces 26 and
28 (electrodes 2 and 4) are held at -100 V. The outer boundary is insulating,
not grounded. This is a 200 V difference between the two electrode pairs.

Build the `quadrupole_lens` CMake target, then run it with the mesh path and
an optional output path:

```
quadrupole_lens "examples\electrostatics\Quadrupole Lens" "examples\electrostatics\quadrupole_lens.vtu"
```

The VTU contains potential, electric field (V/m), electric displacement (C/m²),
and validity masks. The cell fields are quadrature-weighted averages and the
nodal vectors are further averaged over adjacent volume cells. Mesh convergence
has not been established.
