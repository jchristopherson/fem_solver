# Physics

## Dielectric electrostatics

`electrostatic_problem` describes linear dielectric electrostatics on planar
XY and spatial XYZ meshes. It uses absolute scalar permittivity in F/m and
free-charge density in C/m^3. Planar models are interpreted per unit depth.
`assemble_electrostatic_potential` assembles the potential equation and
supports natural and generalized Robin boundary data.

The application routine `solve_electrostatics` applies affine constraints,
solves the reduced system using a caller-supplied linear solver, and returns
the nodal potential. Its field report contains electric field and electric
displacement at volume quadrature points, with cell IDs, positions, and
weights. Electric displacement is the outward physical flux convention used
by the diffusion kernel. This dielectric model is separate from
`electrical_conduction_problem`, which uses conductivity and supports
Joule-heating source evaluation.

## Curved small-strain shells

`assemble_shell_3d` assembles unconstrained linear elastic stiffness and
thermal loads for curved eight-node quadrilaterals. The mesh contains only Q8
shell cells and every node must belong to one. DOFs are global
`ux, uy, uz, rx, ry, rz`, as for beams. Supply positive thickness and
`isotropic_elastic_material` values once or per mesh cell. Only isotropic
linear elasticity, small strains and small rotations are supported; finite
strain, finite rotations, nonlinear materials and stress recovery are not.
Q8 connectivity is the four corners in reference order `(-1,-1)`,
`(1,-1)`, `(1,1)`, `(-1,1)`, followed by the four midside nodes on edges
1-2, 2-3, 3-4 and 4-1.

The caller supplies one unit director per mesh node. With Q8 shape functions
`N_i`, the reference placement is `sum(N_i*(x_i + z*d_i))`, and displacement
is `sum(N_i*(u_i + z*(theta_i cross d_i)))`, where `z` ranges from minus to
plus half the element thickness. Directors are interpolated without
renormalization. Choose consistent through-thickness directions appropriate
to the shell: their interpolation also defines the local material normal.
The node order and directors must give a positive volume Jacobian. Stiffness
checks the 3-by-3 surface and 3-point thickness integration locations and
the strain interpolation points; mass checks a 5-by-5 surface and 3-point
thickness rule. Neither checks between those points. Callers must ensure
the entire volume is valid and orientations are consistent across cells.
There is one director per node, so sharp folds requiring discontinuous
directors need separate nodes and appropriate coupling constraints.

The formulation uses mixed in-layer and transverse-shear strain
interpolation following the MITC8 approach of Bathe and Dvorkin
([1986](https://doi.org/10.1002/nme.1620220312)), with a shear correction
factor of 5/6. A numerical drilling stabilization penalizes the difference
between interpolated normal rotation and half the normal surface curl of displacement,
with coefficient `0.01*G*thickness`. It preserves rigid rotations but is
not a physical drilling stiffness: do not rely on it for applied drilling
moments or physical drilling response. Mesh distortion and curvature affect
accuracy; check convergence for the problem at hand.

Optional `temperature_nodes` supplies mid-surface nodal temperatures;
`temperature_gradient_nodes` supplies their derivatives with respect to
`z` and requires `temperature_nodes`. Temperature varies through thickness
as `T_i + z*gradient_i` and in-plane using Q8 shape functions. The material's
`reference_temperature` and isotropic `expansion` define thermal strain.
Without temperatures the thermal load is zero. The thermal-transfer routine
below supplies nodal temperatures and Cartesian gradients; project each
gradient onto its unit director to obtain the shell thickness gradient.
The returned RHS contains only thermal loads; add applied nodal forces and
moments before applying constraints and solving.

### Shell dynamics

`assemble_shell_mass_3d` assembles physical consistent reference inertia
for the same geometry. Supply positive volume density once or per cell.
Its velocity field is `sum(N_i*(v_i + z*(omega_i cross d_i)))`.

The physical mass has zero inertia for rotations parallel to each nodal
director and is therefore singular. Do not add arbitrary drilling inertia.
Set `structural_dynamic_problem%stiffness` and `%load` from
`assemble_shell_3d` and use the mass with the generalized-alpha or BDF
integrator and fixed affine constraints. Initial displacement and velocity
must satisfy constraints and the massless drilling equilibrium; generalized
alpha also requires an equilibrium-consistent acceleration. An optional
`structural_dynamic_load` callback supplies additional time-varying nodal
forces, including externally reassembled thermal loads. The existing
`beam_dynamic_problem` and `beam_dynamic_load` names remain available.
The [shell dynamics example](../../examples/shell_dynamics.f90) integrates a
one-degree-of-freedom constrained curved radial mode and checks it against
the corresponding discrete oscillator, not an unconstrained shell frequency.
Tests include rigid motions, flat membrane, shear and bending patches, thermal
expansion and bending, cylindrical membrane convergence, a curved cantilever,
and constrained transient responses. These tests do not establish accuracy for
arbitrary geometries, boundary conditions or thickness ratios.

## Spatial small-strain beams

`assemble_beam_3d` assembles an unconstrained static stiffness matrix for
straight two-node `cell_line` beams in three dimensions. Select
`beam_timoshenko` for transverse shear deformation or
`beam_euler_bernoulli` for the shear-rigid slender-beam theory. The
Timoshenko element uses the exact static prismatic-member stiffness and
avoids the slender-limit shear locking of an equal-order fully integrated
element. Displacements and rotations must remain small; geometric
nonlinearity and nonlinear materials are not implemented.

Each node has six global DOFs, in order `ux, uy, uz, rx, ry, rz`. The local
beam x-axis points from the first line node to the second. Its local y-axis is
the normalized projection of `beam_section%orientation` onto the plane
perpendicular to x; local z is x cross y. Orientation must not be parallel to
the beam. Supply either one section for all lines or one per mesh cell array
position, including any point cells. All mesh nodes must belong to a beam;
other cell types and quadratic or curved beams are not supported.

Each section specifies positive `young`, `shear`, `area`, principal
`iy` and `iz`, and Saint-Venant `torsion_constant`. `iy` and `iz` are second
moments about the corresponding local axes. Timoshenko beams also require
positive effective `shear_area_y` and `shear_area_z` (section area multiplied
by the appropriate shear correction factor). Euler--Bernoulli beams do not use
the shear areas. The section is prismatic, isotropic, and uncoupled in its
principal axes; shear-center offsets, warping and coupled section behavior
are not modeled.

For direct thermal-field loading, set `beam_section%expansion` and
`beam_section%reference_temperature`, and pass `temperature_nodes` and,
optionally, `temperature_gradients` to `assemble_beam_3d`. The gradients have
shape `(3,number of nodes)` in global Cartesian coordinates. Temperatures and
gradients vary linearly along each beam; the temperature across a section is
the axis temperature plus the two local transverse gradient components times
the local y and z coordinates. The section axes are assumed centroidal and
principal. Missing gradients mean a uniform section temperature. The two
transverse gradients produce thermal bending moments, with axial force
`E*A*expansion*(T-Tref)` and local thermal moments
`My=E*Iy*expansion*dT/dz`, `Mz=-E*Iz*expansion*dT/dy`.

Alternatively, `thermal_resultants` has shape `(4,1)` or `(4,number of mesh cells)`
and contains local `[N, Mx, My, Mz]` thermal generalized stress resultants,
constant within each line. These give equivalent nodal loads `-resultant` at
the first node and `+resultant` at the second, on local axial translation and
the three local rotation DOFs. For a uniform temperature change,
`N=young*area*expansion*(T-Tref)` and moments are zero. Nonuniform
cross-section temperatures can produce moments; callers using resultants must
compute them consistently with their material, reference temperature, section
orientation and thermal field. Resultants and nodal temperatures are mutually
exclusive. Applied nodal forces and moments are
added to the returned RHS; constraints and linear solve use the kernel
interfaces. The [beam example](../../examples/beam_cantilever.f90)
demonstrates a point-loaded and thermally expanding cantilever.

## Thermal field transfer to structures

`transfer_temperature_field(source, source_temperature, target, temperature,
gradient, error)` transfers a scalar thermal solution to structural mesh nodes.
The source is a planar XY or spatial thermal mesh, and the target may be a
beam, shell, planar or solid mesh. `source_temperature` is in source node order;
`temperature` is in target node order and `gradient` has shape `(3,nnode)`.
Use an output column from `solve_transient_thermal` for a transient snapshot.
Transfer is one-way: reassemble structural thermal loads when the temperature
changes.

Matching node IDs with matching coordinates use the source nodal value.
Otherwise the routine locates the target point in a source cell and evaluates
the finite-element temperature and its physical gradient. It supports the
thermal solver's triangle, quadrilateral, tetrahedron and hexahedron cells,
including their supported quadratic variants. Boundary cells of lower dimension
are ignored. Shared-cell gradients are arithmetically averaged; at a matching
node the average is over incident cells. Gradients may be discontinuous across
material interfaces, so this recovery smooths such jumps. Different
interpolated temperatures at overlapping source cells are rejected.

Targets must lie in the thermal domain; there is no extrapolation. Inverse
mapping is iterative and may fail on severely distorted cells. Planar source
meshes must have constant Z, targets must lie in that plane, and returned Z
gradients are zero: a planar thermal solution cannot supply through-thickness
or out-of-plane temperature variation. Supply volumetric thermal data when
those gradients matter. This is nodal interpolation, not a conservative
projection; check mesh convergence for nonmatching meshes. The current search
examines source cells for each target node.

For solids, pass `temperature` as `temperature_nodes` to the elasticity
assembly or finite-strain problem. For beams, pass `temperature` and `gradient`
to `assemble_beam_3d`. For shells, pass `temperature` as `temperature_nodes`
and set `temperature_gradient_nodes(i) = dot_product(gradient(:,i),
directors(:,i))` before `assemble_shell_3d`. Use consistent length and
temperature units, including each material's reference temperature.

### Small-strain beam dynamics

`assemble_beam_mass_3d` assembles a consistent reference mass matrix using
the beam's axial, torsional and bending interpolation. Supply a positive
mass density per unit volume as an array of length one or one per mesh cell
position. Translational inertia uses `density*area`; rotary inertia uses
`density*iy`, `density*iz`, and `density*(iy+iz)` about the local x axis.
This assumes uniform density over each cross-section, principal centroidal
axes, and no translational--rotational inertia coupling. Both formulations
include rotary inertia; the Euler--Bernoulli option is therefore a Rayleigh
beam in dynamics. Timoshenko interpolation includes its shear factor.

Set `beam_dynamic_problem%stiffness` and `%load` to the stiffness and RHS
returned by `assemble_beam_3d`; add constant applied nodal loads to `%load`.
Optional `varying_load` extends `beam_dynamic_load` and returns an additional
full finite nodal vector at the requested time, with an allocated empty error
string on success. A time-dependent prescribed thermal load can be assembled
externally and returned by this callback. Callback evaluation must not commit
state. The resulting problem and mass can be passed to the existing
generalized-alpha or BDF dynamics integrators, with fixed affine constraints.
Generalized-alpha requires equilibrium-consistent initial acceleration; BDF
does not. Both assume constant mass and can accept constant damping.
See the [beam dynamics example](../../examples/beam_dynamics.f90).
This is small-rotation dynamics, not a finite-rotation inertia formulation.

## Thermal conduction and heat transfer

`thermal_problem` provides a thermal interpretation of the scalar diffusion
operators. `assemble_thermal_conduction` assembles the steady equation
$-\nabla\cdot(K\nabla T)=Q$. Set exactly one of `conductivity`, planar `tensor`,
or spatial `tensor_3d`, along with `source` and `field_name`. Coefficients use
the existing `scalar_diffusion_data` and tensor data interfaces, and support
the same meshes, quadrature, and natural boundary descriptions as diffusion.
Essential temperature conditions are applied separately with the kernel's
constraint tools before solving the assembled system.

For transient problems, also set `capacity` to volumetric heat capacity
$\rho c_p$ and call `solve_transient_thermal`. It delegates time integration
to the existing transient diffusion solver, using a fixed affine
`constraint_manager` and a caller-configured `diffeq` integrator, either `bdf`
or `rosenbrock`. Temperatures and the source are in consistent physical units; for example, use W/(m K) for
conductivity, J/(m^3 K) for capacity, W/m^3 for source, seconds for time, and
kelvin for temperature. Planar problems are per unit thickness. The
`constant_*` flags, the direct linear solver and the
[choice of integrator](#choosing-bdf-or-rosenbrock) described under
[transient diffusion](#transient-diffusion) apply here as well.

Thermal `neumann_condition%flux` follows the diffusion convention
$n\cdot(K\nabla T)$, which is the **negative** of outward physical heat flux.
For convection with coefficient $h$ and ambient temperature $T_\infty$, the
Robin data can be written $hT+n\cdot(K\nabla T)=hT_\infty$.

## Electrical conduction and Joule heating

`electrical_conduction_problem` assembles quasistatic conduction,
$-\nabla\cdot(\sigma\nabla\phi)=s$, using scalar or tensor conductivity and
the same mesh and boundary machinery. Conductivity is in S/m, potential in
volts, and volumetric current source in A/m^3. The assembled matrix and RHS
are unconstrained; use kernel constraints and a linear solver as for steady
diffusion. `neumann_condition%flux` is $n\cdot(\sigma\nabla\phi)$, the
negative of outward normal current density.

After obtaining nodal potential, call `compute_joule_heating` to produce a
`cell_diffusion_data` source for a thermal problem. It evaluates
$J\cdot E=J^T\sigma^{-1}J$, integrates it with volume quadrature, and returns
the conservative cell-average power density in W/m^3. This preserves the
integrated Joule power but represents it as constant within each cell; refine
the mesh where subcell source variation matters. The electrical and thermal
problems remain independent; this is a one-way source transfer, not a coupled
temperature-dependent solve. The
[Joule-heating example](../../examples/joule_heating.f90) demonstrates the
steady electrical solve followed by transient thermal diffusion.
The [MEMS example](../../examples/coupled/mems_actuator.f90) adds the resulting
thermal expansion and bonds two separately meshed layers.
The [steady thermal example](../../examples/steady_thermal.f90) demonstrates
thermal conduction without electrical coupling.

## Planar linear elasticity

`assemble_elasticity_2d` assembles the small-strain equilibrium equation
$-\nabla\cdot\sigma=b$. Select `plane_stress` or `plane_strain`. The
unknown is displacement with two DOFs per node in
`ux, uy` order; the kernel's `nodal_dof_map` uses two components per node.
Strain uses engineering shear, $[\epsilon_{xx},\epsilon_{yy},\gamma_{xy}]$,
where $\gamma_{xy}=\partial u_x/\partial y+\partial u_y/\partial x$.

Supply an array of `isotropic_elastic_material`, either of length one for
a uniform material or one entry per **mesh cell array position**. Only
material entries belonging to volume cells are evaluated; boundary cells
still occupy array positions. Each volume material requires finite
`young > 0` and `-1 < poisson < 0.5`. Alternatively, pass an array of
`anisotropic_elastic_material`, as described below. The mesh can contain
3- or 6-node
triangles and 4-, 8-, or 9-node quadrilaterals, with optional point and
2- or 3-node boundary lines. All nodes must belong to volume cells, and
coordinates must be finite and lie in the global XY plane. Mappings must
be positively oriented and nonsingular at all quadrature points; validity
between points remains the caller's responsibility.

The positive constant `thickness` multiplies both stiffness and loads.
The constant two-component `body_force` is force per unit volume. Optional
`traction` conditions are `neumann_condition` objects: each selects a global
Cartesian displacement component and explicit exterior boundary **cell
IDs**. Their values are traction components $\sigma n$ in force per unit
area, not total edge forces. Separate conditions may prescribe the two
components on the same edge; unspecified components are zero. Duplicate
IDs within one condition are deduplicated; overlapping descriptions for
the same component, missing or ambiguous IDs, interior edges, and
nonconforming quadratic midpoints are errors.

Volume and boundary quadrature default to degree 2 for linear cells and
degree 4 for quadratic cells. Optional `volume_degree` and `boundary_degree`
accept 2 through 13; quadratic volume cells and targeted quadratic edges
require at least degree 4 in their respective rules. Increase the degree
for variable boundary data or distorted geometry as needed.

The returned stiffness and load vector are unconstrained. Use
`collect_dirichlet_dofs` and `apply_dirichlet_dofs`, as in the
[planar elasticity example](../../examples/planar_elasticity.f90), before
solving. Reactions at prescribed DOFs can be obtained from the original
system as `K*u-rhs`. The user must remove rigid translations and rotation
on each disconnected body; a small iterative residual does not prove a
unique solution. Standard displacement elements can lock near the
incompressible limit, especially in plane strain. Stress recovery is not
yet provided.

## Three-dimensional linear elasticity

`assemble_elasticity_3d` takes the same material types, field name, time,
optional quadrature controls, temperature inputs and Cartesian traction
descriptions, but uses three displacement components per node and a
three-component body force. There is no thickness argument. It supports
4- and 10-node tetrahedra and 8- and 20-node hexahedra, with optional
point, line, triangle or quadrilateral boundary cells. Traction targets
must be exterior 3- or 6-node triangular faces or 4- or 8-node
quadrilateral faces matching all face nodes. Loads are force per unit
area; different components can be prescribed on the same face.
The same per-cell indexing, finite-data, conformity and quadrature rules
as for planar elasticity apply. Volume and face rules default to degree 2,
or degree 4 for quadratic solids, with a minimum degree 4 for targeted
quadratic faces. Each disconnected body requires constraints for its six
rigid-body modes; the solver does not establish uniqueness.

`assemble_elasticity_2d` and `assemble_elasticity_3d` accept an optional
`load_only` argument. When it is true they return only the load vector and leave the matrix empty, which avoids
rebuilding an unchanged stiffness for each new load.

## Anisotropy and prescribed thermal expansion

`anisotropic_elastic_material%stiffness` is a finite symmetric positive
definite `(6,6)` matrix in global XYZ coordinates. Stress and strain use
the order `xx, yy, zz, xy, yz, xz`, with **engineering** shear strains
`gamma_ij = 2*epsilon_ij`. The library does not rotate material axes: the
caller supplies stiffness and expansion in the global frame. An array is
either uniform or indexed by mesh cell position; one array uses a single
material type. `isotropic_elastic_material` remains available for isotropic
solids and stores Young's modulus and Poisson ratio.

Both material types have `expansion` and `reference_temperature` fields.
For isotropy, `expansion` is a scalar linear expansion coefficient. For
anisotropy, it is a six-component thermal strain per unit temperature
change in the same engineering-shear ordering as the stiffness matrix.
The small-strain constitutive law is
$\sigma=C(\epsilon-\alpha(T-T_\mathrm{ref}))$; expansion is constant per
material. Plane strain fixes all out-of-plane strains to zero. Plane stress
condenses the `zz`, `yz` and `xz` stress components to zero, including their
coupling to in-plane strain and thermal expansion.
For general anisotropy these are two-dimensional constitutive reductions;
the planar solve does not enforce a separate out-of-plane equilibrium
equation. Verify that the assumed kinematics and out-of-plane conditions
are appropriate for the physical problem.

Pass either `temperature_nodes`, containing one finite temperature per mesh
node, or `temperature_function`, an extension of
`elasticity_temperature_data` that evaluates a physical position, time,
cell index and cell ID and returns a finite temperature and allocated error
status. Nodal temperatures use the element's interpolation. The callback
must return an allocated empty error string on success or a nonempty error on
failure. If neither input is supplied, temperature change is zero; material
reference temperatures are not used to invent a temperature field. Supply
temperature and reference temperature on the same scale. The mechanical
load is one-way: these routines neither solve the heat equation nor evolve
temperature in time.

The [solid thermal expansion example](../../examples/solid_thermal_expansion.f90)
solves a free-expansion cube with anisotropic stiffness and expansion.
This is a small-strain formulation; it does not define a history-dependent
material model.

## Finite-strain elasticity

`assemble_finite_strain_2d` and `assemble_finite_strain_3d` assemble a
total-Lagrangian residual `internal - external` and its consistent sparse
tangent for a nodal displacement vector. They use the same material types,
reference meshes, DOF ordering, quadrature controls, temperature inputs and
traction selection as the small-strain routines above. Pass displacement
after thickness in 2D, or after the materials in 3D. Set `residual_only`
to omit the global tangent, for example during line search. On failure,
the residual is unallocated and the tangent is empty. Optional `retry`
identifies an orientation-reversing trial or a plane-stress local
relaxation failure; other data and material errors are fatal.

The constitutive law is St. Venant--Kirchhoff: with
$F=I+\nabla_X u$, $F_e=F F_\mathrm{th}^{-1}$,
$E_e=(F_e^T F_e-I)/2$, and $S=C:E_e$, the first Piola stress is
$P=F_e S F_\mathrm{th}^{-T}$. The stiffness uses the engineering-Voigt
convention described above, and the strain energy is per reference volume.
This is geometrically nonlinear but does not introduce nonlinear or
history-dependent material behavior. St. Venant--Kirchhoff elasticity can
be physically inappropriate or unstable at large compression; select a
different constitutive model when the intended deformation requires it.

Thermal deformation is multiplicative:
$F_\mathrm{th}=\exp((T-T_\mathrm{ref})\alpha)$, where the matrix exponential
uses the symmetric tensor obtained from the expansion coefficients (halve
engineering shear entries). Temperature and the material axes are specified
in the reference configuration. If temperature is absent, $F_\mathrm{th}=I$.
Prescribed temperatures do not introduce thermal equilibrium equations.

Plane strain embeds the in-plane gradient in three dimensions with zero
out-of-plane displacement gradients and unit out-of-plane stretch. Plane
stress instead locally relaxes the full third column of $F$ to enforce
$P_{i3}=0$, and condenses that local response from the in-plane tangent.
The planar displacement still has only two components; out-of-plane
equilibrium and global compatibility of the relaxed column are not solved.
In particular, assess these assumptions for anisotropic coupling and
thermal shear. The local nonlinear solve can fail or select a local branch;
orientation must remain positive at every sampled point.

Body forces are per reference volume, and tractions are dead Cartesian loads
per reference surface area; follower loads are not implemented. Reference
mesh orientation is checked at quadrature points, as is deformation
orientation, but validity between sampled points is the caller's
responsibility. Finite-strain integrands can require higher quadrature
degrees than the defaults, even on an undistorted mesh; check convergence
with increasing degree for the problem at hand. Standard displacement
elements may lock near
incompressibility. Stress recovery, finite-strain material history and
follower-load tangents are not supplied.

For equilibrium solves, populate `finite_strain_problem` with the mesh,
dimension, field name, exactly one material array and optional loads and
temperatures. Use a kernel `constraint_manager`, `newton_solver`, and
`linear_system_solver`; the adapter uses residual-only trial evaluations
and lets Newton backtrack retryable trials. It keeps the tangent sparsity
pattern between iterations and rebuilds it if the mesh changes. As with other Newton problems,
an invalid initial iterate or a failed tangent terminates the solve, and
constraints must remove the rigid-body modes. The optional final residual
contains support reactions. See the
[finite-strain example](../../examples/finite_strain_elasticity.f90).

## Mixed hyperelasticity

`mixed_hyperelastic_problem` provides quasistatic total-Lagrangian
displacement--pressure elasticity for isotropic elastomers. It supports
quadratic T6/P1 triangles, Q9/Q1 quadrilaterals, and T10/P1 tetrahedra on
conforming meshes. Planar problems support both plane strain and plane stress.
Linear cells, Q8 and H20 serendipity cells, and other solid elements are not
supported by this formulation. The discrete inf-sup property depends on the
mesh and displacement boundary conditions; isolated or poorly constrained
patches can still have spurious pressure modes. The implementation checks
quadratic edge conformity, but does not establish inf-sup stability or
uniqueness for an arbitrary mesh.

`mooney_rivlin_material` uses reference-volume potential

$$
\Psi(F,p) = C_{10}(\bar I_1-3) + C_{01}(\bar I_2-3)
           + p(J-1) - \frac{p^2}{2K},
$$

where $J=\det F>0$, $C=F^T F$, $\bar I_1=J^{-2/3}\operatorname{tr}C$,
and $\bar I_2=J^{-4/3}[(\operatorname{tr}C)^2-\operatorname{tr}(C^2)]/2$.
Pressure $p$ is **positive in tension**. The initial shear modulus is
$2(C_{10}+C_{01})$, which must be finite and positive. Set `c01=0` for
neo-Hookean behavior. Individual coefficients may be negative, but positive
initial shear modulus does not establish stability over the entire intended
deformation range; validate fitted parameters over that range.

For near incompressibility, set finite positive `bulk_modulus=K` and leave
`incompressible` false; pressure equilibrium enforces $J-1=p/K$ in the
discrete pressure space. Set `incompressible` true to omit the compliance
term and impose $J=1$ weakly. Exact incompressibility does **not** generally
make $J$ exactly one at every quadrature point. Plane strain fixes $F_{33}=1$.
Plane stress locally solves $P_{33}=0$ for a positive thickness stretch,
then consistently condenses the thickness variable from both mixed equations.
A failed local relaxation or inverted trial is reported as retryable; material
or input errors are fatal.

Populate `model`, `dimension`, `materials`, and the optional `body_force` or
`nodal_force` components. Materials contain one entry or one per mesh cell
array position. The body force is per reference volume; `nodal_force` contains
dead forces in displacement DOF order. This path does not directly integrate
boundary tractions, prescribed temperatures, or thermal expansion. It also
does not provide mixed transient dynamics or stress recovery.

Call `mixed_hyperelastic_dofs(model, dimension, pressure_dofs, n, error)` to
obtain the mixed system size and the pressure DOF at each corner node; other
entries are zero. The first `dimension*node_count` unknowns are node-major
displacements. The remaining unknowns are $p/s$, where the finite positive
`pressure_scale=s` defaults to one; its square must be normal and finite.
The pressure residual is scaled by $s$ as well, preserving the symmetric
mixed tangent. Choose a scale appropriate to
the material and units, and check both force and volume residuals: the kernel
Newton convergence test uses a single norm for the combined system.

Use the kernel's `constraint_manager` and `newton_solver` with a linear solver
that handles indefinite systems. Apply displacement constraints to the mixed
DOF indices and remove rigid-body modes on every disconnected component. For
exact incompressibility, a constant-pressure null mode can occur when the
displacement boundary conditions leave pressure undetermined; impose a
pressure gauge only when that mode exists, and verify volume compatibility
and the full pressure residual afterward. The default GMRES solver can solve
small indefinite systems, but its optional ILUT factorization can fail on the
zero pressure diagonal, and it is not a scalable block preconditioner.

OpenMP threads share the element calculations; results and diagnostics do not
depend on the number of threads. The problem keeps the tangent sparsity
pattern between Newton iterations and rebuilds it if the mesh changes. When
calling `assemble_mixed_hyperelastic` directly, pass the optional `pattern`
argument to obtain the same reuse. The
[bellows example](../../examples/hyperelasticity/bellows.f90) applies this to
an imported 3D mesh with a direct solver, load stepping and stress recovery.

Quadrature defaults to degree 4 and may be increased to 13. It is not
generally exact for these nonlinear integrands, so check quadrature and mesh
convergence. The [mixed hyperelastic example](../../examples/mixed_hyperelastic.f90)
shows the DOF map, constraints, and a body-loaded plane-strain solve.

## Structural dynamics

`assemble_elasticity_mass` constructs a consistent vector mass matrix in
interleaved nodal DOF order. It integrates positive density per reference
volume and applies an optional reference thickness in 2D (one by default).
Density uses the same `scalar_diffusion_data` interface and quadrature as
diffusion capacity; evaluate it at the desired time before integration. The
generalized-alpha solver treats the resulting mass as constant.

`elasticity_dynamic_problem` adapts both small-strain and finite-strain
elasticity to the kernel's dynamics integrators. Populate its `data`
component as for `finite_strain_problem`; set `finite_strain` to select
total-Lagrangian rather than small-strain mechanics. Loading and temperature
are evaluated at each force evaluation time. Material limitations and
reference-load conventions above also apply to dynamics.

Small-strain stiffness is constant, so it is assembled once and reused until
the mesh, material, formulation, thickness, or volume quadrature in `data`
changes. Constant loads are reused in the same way. A load that uses a
temperature callback, or a traction whose `flux` is not a
`constant_boundary_value`, is assembled again at every force evaluation
because its dependence on time cannot be known. The problem compares its
inputs with the previous ones, so `data` may be edited freely between runs.

Supply fixed affine constraints, initial displacement and velocity, and an
initial acceleration that satisfies reduced dynamic equilibrium; the
integrator does not compute it. Moving prescribed displacements and
history-dependent materials are not supported. The
[transient elasticity example](../../examples/transient_elasticity.f90)
demonstrates initial acceleration for one free DOF and both fixed and
adaptive generalized-alpha integration. It also demonstrates the
fixed-affine, reduced-coordinate BDF alternative, which does not require
initial acceleration. For autonomous nonlinear holonomic constraints, use
the kernel's `integrate_bdf_ggl` with the same dynamic problem and an
implementation of `holonomic_constraints`. GGL also needs no initial
acceleration, but requires initially consistent displacement and velocity.

## Steady scalar diffusion

`assemble_diffusion` assembles the weak form of
$-\nabla\cdot(k\nabla u)=f$ for a constant positive isotropic conductivity
$k$ and constant source $f$. `assemble_diffusion_with_fields` accepts
spatially varying, time-dependent, or per-cell scalar data for both $k$ and
$f$. Both entry points use one nodal DOF per mesh node. Planar meshes support
3- and 6-node triangles and 4-, 8-, and 9-node quadrilaterals in the global
XY plane, with exactly zero z coordinates. Spatial meshes support 4- and
10-node tetrahedra and 8- and 20-node hexahedra. Planar meshes may also
contain point and 2- or 3-node line cells; spatial meshes may contain points,
lines, 3- or 6-node triangle faces, and 4- or 8-node quadrilateral faces.
The routines reject unused nodes, unsupported cells, and mappings that are
inverted or numerically singular at an integration point. Higher-order
geometry is isoparametric, and validity between sampled points is the
caller's responsibility.

For imported Gmsh meshes, kernel physical groups can supply boundary cell
IDs or Dirichlet node IDs via `collect_physical_group`; see the kernel mesh
documentation. Cell indices in a physical group may also be used to populate
per-cell material data.

### Volume data

For `assemble_diffusion_with_fields`, provide a `scalar_diffusion_data`
implementation for each of conductivity and source. `constant_diffusion_data`
stores a constant. `cell_diffusion_data%values` stores one value per
**mesh cell array position**, not per external cell ID. Positions of point
and line cells still count, even though their values are never evaluated;
entries through every volume cell's position must exist. This allows different
materials on adjacent cells without interpolation across their shared edge.
Material discontinuities must align with cell boundaries.

To supply a formula or other data source, extend `scalar_diffusion_data`
and implement its `evaluate` subroutine. It receives the physical
three-component quadrature position, evaluation time, one-based mesh cell
index, and external `mesh%cell_ids` value. Return a scalar and an allocated,
empty error string on success; return a nonempty error on failure. The
assembler propagates evaluator errors and identifies the cell. Conductivity
must be finite and positive, and the source must be finite, **at every
sampled quadrature point**. The caller is responsible for ensuring that
these requirements also hold between quadrature points.

For example, this evaluator defines a conductivity $k=1+x$:

```fortran
module analytic_data
    !! Example spatially varying conductivity.
    use iso_fortran_env, only : real64, int64
    use fem_physics, only : scalar_diffusion_data
    implicit none
    type, extends(scalar_diffusion_data) :: conductivity_data
        !! Conductivity k=1+x, to be used where it remains positive.
    contains
        procedure :: evaluate => evaluate_conductivity
    end type
contains
    subroutine evaluate_conductivity(this, position, time, cell_index, &
        cell_id, value, error)
        !! Evaluate the conductivity at one volume quadrature point.
        class(conductivity_data), intent(in) :: this
            !! Conductivity data object.
        real(real64), intent(in) :: position(3)
            !! Physical coordinates, including zero z for this planar model.
        real(real64), intent(in) :: time
            !! Evaluation time; unused by this formula.
        integer, intent(in) :: cell_index
            !! One-based mesh cell index; unused by this formula.
        integer(int64), intent(in) :: cell_id
            !! External mesh cell ID; unused by this formula.
        real(real64), intent(out) :: value
            !! Conductivity at the quadrature point.
        character(:), allocatable, intent(out) :: error
            !! Empty because this formula is defined for all finite positions.

        ! This particular formula does not depend on time or the cell.
        value = 1d0 + position(1)
        error = ''
    end subroutine
end module
```

Pass an instance of `conductivity_data` as the conductivity argument and,
for example, `constant_diffusion_data(0d0)` as the source argument to
`assemble_diffusion_with_fields`. The data must remain valid during assembly.

For field-based assembly, volume quadrature defaults to degree 2 for linear
cells and degree 4 for quadratic cells. `volume_degree` may be set from 2 to
13, with a minimum of 4 for quadratic cells. Constant-coefficient
assembly uses degree 1 for linear triangles and tetrahedra, degree 2 for
bilinear quadrilaterals and trilinear hexahedra, and degree 4 for quadratic
cells. Distorted or curved isoparametric mappings can make the integrands
nonpolynomial, so quadrature is approximate even for constant data; increase
the field-based `volume_degree` when needed.

For anisotropic planar diffusion, `assemble_diffusion_with_tensor` accepts a
`tensor_diffusion_data` conductivity and the same scalar source data.
`constant_tensor_diffusion_data` stores one global XY tensor and
`cell_tensor_diffusion_data%values` stores tensors with shape `(2,2,n)` in
mesh cell order. Extend `tensor_diffusion_data` for position- or time-varying
conductivity; its evaluator receives the same point, time, cell index and ID
as scalar data and returns a `(2,2)` tensor and an error status. Tensors must
be finite, symmetric and positive definite at every sampled point. Symmetry is
checked relative to the tensor's largest entry, with a tolerance of 64 machine
epsilons; values within that tolerance are symmetrized. This requirement and
quadrature accuracy between sampled points remain the caller's responsibility.
The PDE is $-\nabla\cdot(K\nabla u)=f$, and its natural quantity is
$q=n\cdot(K\nabla u)$.

For 3D meshes use `assemble_diffusion_with_tensor_3d` and
`tensor_diffusion_data_3d`. Its supplied implementations are
`constant_tensor_diffusion_data_3d` and `cell_tensor_diffusion_data_3d`,
whose tensors have shapes `(3,3)` and `(3,3,n)`, respectively, in global
XYZ coordinates. Custom implementations receive the same point, time, cell
index and ID as the planar tensor interface. The same finiteness, symmetry
and positive-definiteness requirements apply at sampled points. The existing
`(2,2)` tensor interface is planar-only; a mismatched mesh is rejected.

The outward natural quantity is **$q=n\cdot(k\nabla u)$**, not the outward
physical flux $-n\cdot(k\nabla u)$. A Neumann condition adds
$\int_{\Gamma}qv\,ds$ to the right-hand side. Robin data $a u+b q=g$
adds $\int_{\Gamma}(a/b)uv\,ds$ to the matrix and
$\int_{\Gamma}(g/b)v\,ds$ to the right-hand side. The evaluated $b$ must
be nonzero, and all values and ratios must be finite. Boundary data may
vary with position and the supplied evaluation time. Boundary quadrature
defaults to degree 2, or degree 4 for quadratic cells. Specify
`boundary_degree` from 2 to 13; targeted quadratic edges or faces require 4.
Quadrature of curved geometry and nonpolynomial data is approximate.

Natural conditions target explicit `mesh%cell_ids` for line cells on an
exterior planar edge, or triangle/quadrilateral cells on an exterior solid
face. The target must match the volume cell's full edge connectivity, including
the midpoint of a quadratic edge or every edge of a quadratic face. Adjacent
cells must agree on shared edge or face midpoint nodes; nonconforming
connections are rejected. Repeated IDs within one condition are deduplicated;
overlapping descriptions or distinct
boundary cells on the same edge or face are rejected. Missing, ambiguous,
interior and wrong-type targets are errors. Field names must match and the
scalar component must be 1. Unspecified boundaries carry zero natural flux.

The assembly routines return the unmodified matrix and RHS; use the kernel's
`collect_dirichlet_dofs` and `apply_dirichlet_dofs` to impose essential
conditions and a kernel linear solver to solve. Assembly does not impose
constraints or update material state.

### Capacity matrix

`assemble_diffusion_capacity` assembles the consistent matrix
$M_{ij}=\int_\Omega cN_iN_j\,d\Omega$ for a transient diffusion formulation.
Pass a `scalar_diffusion_data` coefficient and an evaluation time. Its
sampled values must be finite and positive. The mesh and coefficient rules
match field-based diffusion assembly; no essential constraints are applied.

### Transient diffusion

`solve_transient_diffusion` integrates
$c(x,t)u_t-\nabla\cdot(K\nabla u)=f$ with DIFFEQ's BDF or
Rosenbrock integrator, using the consistent capacity matrix and sparse
linear systems. Populate a
`transient_diffusion_problem` with a mesh, `field_name`, positive `capacity`,
`source`, and exactly one of scalar `conductivity`, planar `tensor`, 3D
`tensor_3d`, or state-dependent scalar `nonlinear` conductivity. Optional
Neumann and Robin data and quadrature degrees follow the steady diffusion
rules. Capacity, conductivity, source and boundary data are evaluated at
the current time; capacity is independent of the state.

Pass an initialized kernel `constraint_manager`, initial nodal values, a
caller-configured `diffeq` integrator (`bdf` or `rosenbrock`), and strictly
increasing finite times.
Constraints are **fixed affine relations** for the whole integration,
including prescribed values; time-dependent essential conditions are not
implemented. The initial state must satisfy them, and at least one free
coordinate is required. No zero-mean gauge is imposed on a transient
pure-Neumann problem: the initial condition determines its mean. A fixed
constraint transform $u=g+Cq$ gives $C^TMC\,\dot q=C^T(f-Ku)$.

With exactly two times, the output contains the initial state and accepted
points through the final time. With more than two, output is interpolated
at the supplied times. `output_times` has one entry per solution and
`values(:,i)` contains the full nodal state at that time. The integrator's
previous output is cleared before each call. Check the returned error and
`get_integration_successful()`; on failure both output arrays are
unallocated. Callback diagnostics and DIFFEQ status codes are included in the
error. A finite nonpositive nonlinear trial conductivity is marked
recoverable by the callback, but DIFFEQ propagates that failure to the
caller rather than automatically retrying it.

Assembled capacity, conductivity and loads are kept and reused. Data that do
not vary with time are assembled once per integration; other data are
assembled once for each new time. The solver recognizes the built-in constant
and cell-by-cell data by itself. For your own data types, set these components
of `transient_diffusion_problem` when the data do not change with time (they
may still vary in space):

- `constant_capacity`: the capacity.
- `constant_conductivity`: the conductivity or tensor and the Robin
  coefficients `a` and `b`.
- `constant_load`: the source, the Neumann data and all Robin data.

The flags are promises that are not checked: a flag set on data that do vary
gives wrong results. All are false by default. The last two have no effect
with `nonlinear` conductivity, which is assembled for each trial state.

DIFFEQ solves the linear systems of larger models with ILUT-preconditioned
GMRES by default. A direct solver is usually faster for this problem:

```fortran
type(bdf) :: integrator

call use_direct_ode_solver(integrator)
call solve_transient_diffusion(problem,constraints,times,initial, &
    integrator,output_times,values,error)
```

See the [kernel guide](../kernel/README.md) for its limits and the
[measured times](../../benchmarks/BASELINE.md#transient-heat-conduction).

#### Choosing BDF or Rosenbrock

Declare the integrator as `type(rosenbrock)` instead of `type(bdf)` to use
DIFFEQ's Rosenbrock method; the calls are the same. BDF reuses each
factorization over several steps and accepts every problem. Rosenbrock factors
the matrix at every step but takes fewer, larger steps, restarts at full order
after a sudden change, and needs no Newton iterations.

| Situation | Suggested integrator |
|---|---|
| General use, or unsure | BDF |
| Capacity that varies with time | BDF (required) |
| Loads and boundary data that do not vary with time | Rosenbrock |
| Loads that vary with time | BDF; Rosenbrock must assemble the load at several times per step |

Rosenbrock needs a capacity that is known not to vary with time: use built-in
constant or cell-by-cell data, or set `constant_capacity`. Otherwise the solver
returns an error. Rosenbrock also estimates the time derivative of the loads
with a small forward difference, so it evaluates time-dependent data just after
the start of each step. These suggestions come from
[measurements](../../benchmarks/BASELINE.md#bdf-and-rosenbrock) of linear
problems; nonlinear conductivity was tested for correctness but not timed.

Discontinuous time data may require separate integration intervals, with
consistent initial states and any changed constraints rebuilt between calls.
The [transient diffusion example](../../examples/transient_diffusion.f90)
demonstrates a constrained analytical decay.
`volume_degree` defaults to 2 for linear cells and 4 for quadratic cells and
may be increased to 13. As with other isoparametric integrals, variable
coefficients or distorted geometry can require higher quadrature degrees.
This routine assembles the matrix only; it does not integrate in time.

### State-dependent scalar conductivity

`assemble_nonlinear_diffusion` assembles the full residual and consistent
tangent for $-\nabla\cdot(k(u)\nabla u)=f$. Extend
`nonlinear_diffusion_data` to evaluate a positive finite scalar conductivity
and its finite derivative $dk/du$ at the interpolated trial state and
quadrature point. Evaluators also receive position, time, cell position and
external cell ID; return an allocated empty error string on success or a
diagnostic on failure. Evaluation must not commit material state.

The source and boundary data are state-independent and use the same
interfaces and quadrature rules as field-based assembly. The residual
includes Neumann and Robin contributions and retains constrained-node
reactions; no essential constraints are applied. The tangent contains the
$dk/du$ contribution and is generally nonsymmetric.

`nonlinear_diffusion_problem` adapts these routines to the kernel
`newton_solver`. Set its `model`, `field_name`, and allocatable `conductivity`
and `source` components; optionally set `neumann`, `robin`,
`boundary_degree`, `volume_degree`, and `time`. The problem owns its data.
Supply a kernel `constraint_manager` for essential constraints and a linear
solver suitable for a nonsymmetric tangent. Newton's line search evaluates
trials through `assemble_nonlinear_diffusion_residual`, which does not build
a global tangent. The problem keeps the tangent sparsity pattern between
iterations and rebuilds it if the mesh changes. A nonpositive trial conductivity is retryable when both
the conductivity and its derivative are finite; errors returned by a
material callback are fatal. The residual-only routine
is also available directly, with an optional `retry` output. Material
evaluators must not commit state during trial evaluations. History-dependent
materials and nonlinear tensor conductivity are not yet supported.

### Fluxes and conservation

`report_diffusion` evaluates physical volume fluxes and weak-form boundary
balances for an existing nodal state. Supply exactly one of `conductivity`,
`tensor`, `tensor_3d`, or `nonlinear`, along with the same source, natural
conditions, time, and quadrature degrees used for assembly. The scalar and
tensor arguments use the field-based data types described above. Supply
`fixed_dofs` as unique one-based mesh/node DOF positions, not external IDs;
pass an empty array for a pure-Neumann problem. Include all fixed DOFs for
a meaningful complete balance.

The returned `diffusion_report` contains `cell_ids`, `positions(3,:)`,
physical `weights`, and `fluxes(3,:)` at volume quadrature points. The flux
is $-K\nabla u$; for a planar problem its z component is zero. Integrals
over selected cells can be computed from the cell IDs and weights.
`boundary_ids` and `boundary_fluxes` give one integrated **outward physical
flux** per explicitly targeted natural boundary cell. Neumann fluxes use
the prescribed data; Robin fluxes use $-(g-au)/b$ evaluated with the supplied
state. Unspecified natural boundaries have zero flux and are omitted.

`reaction_node_ids` and `reactions` give the negative unconstrained residual
at each requested fixed DOF, interpreted as an outward physical flux
reaction. These are nodal weak reactions, not pointwise boundary fluxes.
Sum reactions by node ID to report a Dirichlet region; shared corner nodes
must be assigned consistently and counted only once. `source` is the
integrated volume source, and `balance` is source minus natural outward
flux minus reaction outward flux. A converged constrained solution should
have a small balance relative to the problem scale. The global balance
alone does not establish local flux accuracy or solver convergence.
Evaluator and target errors follow assembly rules; on failure the report's
allocatable arrays are unallocated.

For an unconstrained **pure-Neumann** system, call
`solve_diffusion_neumann` with the original matrix and RHS and a kernel
linear solver. It checks load compatibility separately on each connected
component, temporarily pins one node per component, and by default shifts
each solution to zero **area- or volume-weighted finite-element mean**. The
mean uses degree-1 integration for linear simplices and degree-6 integration
for other cells, which may be approximate for curved geometry. Quadratic
shape-function weights may be zero or negative. To override
the default, pass both `gauge_node_ids` and `gauge_values`, with exactly one
unique node ID per component. The routine checks for the constant nullspace
and rejects cross-component matrix couplings; it is not intended for systems
with Dirichlet or Robin contributions. Compatibility uses
`abs(sum(rhs_component)) <= tolerance * sum(abs(rhs_component))`; the
optional `compatibility_tolerance` defaults to `1d-10`. The underlying
linear-solver diagnostics describe the temporarily pinned system.

The [steady diffusion example](../../examples/steady_diffusion.f90) assembles
and solves a mixed Dirichlet/Neumann unit-square problem, checks its exact
linear solution, and writes a VTU file. Build with
`BUILD_FEM_SOLVER_EXAMPLES=ON`; run `steady_diffusion` with an optional output
path (default `steady_diffusion.vtu`).

The [piecewise diffusion example](../../examples/piecewise_diffusion.f90)
uses the field-based entry point with two per-cell materials and a constant
source, checks the exact interface solution, and writes a VTU file.

The [nonlinear diffusion example](../../examples/nonlinear_diffusion.f90)
defines $k(u)=2+u$, solves a manufactured problem with Newton and line search,
and writes a VTU file. Its optional argument selects the output path.

The [Neumann tensor example](../../examples/neumann_tensor_diffusion.f90)
demonstrates anisotropic conductivity, compatible natural boundary fluxes,
and the default zero-mean gauge.

The [tetrahedral example](../../examples/tetrahedral_diffusion.f90) assembles
an anisotropic 3D pure-Neumann problem using triangular boundary faces,
checks its exact solution, and writes a VTU file.

The [quadratic hexahedral example](../../examples/quadratic_hexahedral_diffusion.f90)
uses a 20-node cube and an 8-node boundary face to recover a quadratic
manufactured solution.