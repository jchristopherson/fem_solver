# Application workflows

The application tier coordinates common analysis steps while leaving the
kernel and physics APIs available for custom workflows. It does not own
element formulations, material laws, or file-format implementations.

## Constrained linear systems

`solve_constrained_linear_system` solves a full sparse system with affine
constraints represented by `constraint_manager`. It forms the reduced system,
solves it with a caller-provided `linear_system_solver`, and expands the result
to full DOF order. If all DOFs are prescribed, it returns the expanded
constraint offset without invoking the solver.

## Dielectric electrostatics

`solve_electrostatics` assembles and solves

$$-\nabla\cdot(\epsilon\nabla\phi)=\rho_f,$$

then returns nodal potential and electric-field and electric-displacement
samples at volume quadrature points. The dielectric permittivity is absolute
permittivity is absolute permittivity in F/m. Free-charge data is in C/m^3;
planar results are per unit depth. The generic Neumann data represents outward electric
displacement flux. Electrostatics is distinct from conductivity-based
electrical conduction and does not compute Joule heating.

The workflow supports planar XY and spatial XYZ meshes accepted by the
diffusion assembly routines. The caller configures the mesh, material data,
constraints, and solver. Field samples are returned as arrays with their cell
IDs, positions, and quadrature weights; no element-to-node averaging is
performed.