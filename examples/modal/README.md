# Cable-stayed bridge modal analysis

[`cable_stayed_bridge.f90`](cable_stayed_bridge.f90) models an idealized
two-tower cable-stayed bridge. Its 144 m main span and two 72 m side spans
share an 18 m wide concrete deck. The model has 576 eight-node shell panels
and 900 two-node steel beams for the edge girders, cross-members, tower
legs, and 56 stays. The fine deck grid and closely spaced framing nodes
provide a detailed mesh for visualizing the mode shapes.

The deck and framing share translations and rotations at matching mesh
nodes. Tower bases are fixed. Both abutments restrain transverse and
vertical translation; only the left abutment also restrains longitudinal
translation. The example uses consistent mass and computes the lowest ten
linear modes, reusing a sparse direct factorization during shift-invert
Lanczos iterations. It does not calculate the gravity-loaded equilibrium,
prestress, cable sag, geometric stiffness, or tension-only behavior. Each
stay is a single straight equivalent beam. The geometry and material
properties are illustrative, and mesh convergence has not been assessed.

## Run

From the repository root in PowerShell, with GNU Fortran and Ninja:

```powershell
cmake --preset gfortran-release-shared -DBUILD_FEM_SOLVER_EXAMPLES=ON
cmake --build --preset gfortran-release-shared --target cable_stayed_bridge
.\build\gfortran-release-shared\examples\bin\cable_stayed_bridge.exe `
    examples\modal\cable_stayed_bridge.pvd
```

The argument is optional; by default the collection and its ten VTU
snapshots are written in the current directory. Each snapshot stores
`mode_number` and `frequency_Hz` as field data.
On the supplied discretization the first three are 0.6172, 0.8179, and
0.8539 Hz; the tenth is 2.4350 Hz.

## View in ParaView

1. Open `cable_stayed_bridge.pvd`, not an individual VTU. Apply **Warp By
   Vector**, select `mode_shape`, and adjust the scale factor. Use the time
   controls to step through modes 1–10. The step is the mode number, not
   physical time. The saved vectors have a peak translation of 1 m for
   display; neither the amplitude nor the sign predicts real motion.
2. To show the frequency, add **Python Annotation** to the PVD reader, set
   **Array Association** to **Field Data**, and enter:
   ```python
   "Mode %d: %.4f Hz" % (mode_number, frequency_Hz)
   ```
3. Color by `bridge_part` or use **Threshold** to isolate parts: 1 = shell
   deck, 2 = edge girders, 3 = cross-members, 4 = tower legs, 5 = stays.
   The beam cells are centerlines. For a thicker display, apply **Tube**
   to an extracted beam part after warping it.
