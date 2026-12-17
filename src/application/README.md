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

$$
-\nabla\cdot(\epsilon\nabla\phi)=\rho_f,
$$

then returns nodal potential and electric-field and electric-displacement
samples at volume quadrature points. The dielectric permittivity is absolute
permittivity in F/m. Free-charge data is in C/m^3; planar results are per unit
depth. The generic Neumann data represents outward electric-displacement flux.
Electrostatics is distinct from conductivity-based electrical conduction and
does not compute Joule heating.

The workflow supports planar XY and spatial XYZ meshes accepted by the
diffusion assembly routines. The caller configures the mesh, material data,
constraints, and solver. Field samples are returned as arrays with their cell
IDs, positions, and quadrature weights; no element-to-node averaging is
performed.

`write_electrostatic_vtu` accepts the mesh, nodal potential, and an
`electrostatic_field_report`. It writes potential and both electric-field and
electric-displacement vectors as point and cell data. Cell values are physical
quadrature-weighted averages; each nodal value is the measure-weighted average
of adjacent sampled cells. Nodal averaging can smooth real jumps at material
interfaces. The `recovered_field_valid` arrays flag cells with samples and
nodes adjacent to sampled cells; values without samples are zero placeholders,
not physical results. Vector magnitudes are calculated after averaging.
`average_quadrature_samples` also exposes the averaging operation independently
of VTU output.

## Steady thermal analysis

`solve_steady_thermal` assembles and solves the thermal problem, then reports
physical heat-flux samples and weak-form conservation quantities through
`diffusion_report`. It supports scalar, planar-tensor, and spatial-tensor
conductivity, volumetric sources, Neumann fluxes, and Robin heat-transfer
conditions. Use the optional `constraints` argument for prescribed
temperatures. Without constraints, nonempty Robin data is solved as a regular
unconstrained system. With no Robin data, the workflow uses the pure-Neumann
solver, which checks load compatibility and defaults to a zero-volume-mean
temperature gauge; `gauge_node_ids` and `gauge_values` can select an alternate
gauge.

With SI units, use kelvin for temperature, W/(m K) for conductivity, W/m^3
for volumetric sources, and W/m^2 for reported heat flux. Neumann input uses
the weak-form natural term $n\cdot K\nabla T$; `diffusion_report%fluxes`
returns physical heat flux $-K\nabla T$.

`report_thermal_state` recovers the flux report independently of the solve.
`write_thermal_vtu` exports nodal temperature and heat-flux averages at nodes
and cells, using the same averaging and validity flags as the electrostatic
output described above.

The pure-Neumann path is useful for insulated steady systems whose total
source and boundary flux are compatible. Temperature is only determined up
to a constant in that case, so choose a gauge appropriate to the physical
problem. The thermal workflow is independent of electrical conduction and
Joule-heating transfer.

## Electrical conduction

`report_electrical_fields` recovers electric field $-\nabla\phi$, current
density, and Joule heat density $J\cdot E$ at volume quadrature points.
It accepts scalar, planar-tensor, and spatial-tensor conductivity models.
The report includes cell IDs, physical positions, and quadrature weights.
With SI units these quantities are V/m, A/m^2, and W/m^3, respectively.
`compute_joule_heating` independently returns quadrature-weighted per-cell
heat sources for one-way transfer to thermal analysis; boundary cells have
zero source entries.

`write_electrical_vtu` exports nodal potential and point and cell averages
of electric field, current density, and Joule heat. Vector components and
magnitudes are included, with magnitudes calculated after averaging. The
weighting, validity flags, and interface-smoothing caveats are the same as
for electrostatic output above.

## Small-strain structural analysis

`solve_beam_static` and `solve_shell_static` assemble small-strain stiffness
and thermal loads, add optional global nodal loads, enforce affine constraints,
and solve the reduced system. Beam models use the selected Timoshenko or
Euler--Bernoulli formulation. Shell models use the supported Q8 director
shell and isotropic materials.

`solve_beam_modes` and `solve_shell_modes` assemble stiffness and consistent
mass matrices and call the kernel modal solver. They return eigenvalues and
mass-normalized mode vectors; for positive eigenvalues the natural frequency
is `sqrt(eigenvalue)/(2*pi)`. These are unstressed small-strain modes: the
current beam and shell formulations do not include geometric prestress.
Consistent shell mass has massless drilling rotations, so modal constraints
or basis-size controls may need to account for a singular mass matrix.

`write_structural_vtu` exports interleaved two- or three-component
translations, or six-DOF translations and rotations. For modal results,
`write_structural_modes_vtu` writes each translation and, for six-DOF models,
rotation as separate vectors. It records every eigenvalue and records frequency
only for positive eigenvalues; mode amplitudes retain the caller's
normalization. Frequency is cycles per model time unit; the `_hz` metadata
name assumes that the time unit is seconds.

For beam, shell, and mixed beam-shell modal workflows, pass the optional
`participation` argument to receive a `modal_participation_report`. It contains
generalized mass per mode, total translational mass per global direction, and
effective mass, participation ratio, and cumulative ratio for each direction
and mode. The first index of each two-dimensional result is X, Y, or Z; the
second follows the returned mode order. Ratios are fractions, not percentages.
For other structural models, `compute_modal_participation` accepts the full
assembled mass matrix, full mode vectors, nodal DOFs per node, and the number
of translations (one to three). Translations occupy the first DOF slots.

For direction $d$, the influence vector $r_d$ has unit translation at
every node, including constrained nodes, and zero rotational components. For
mode $\phi_i$, the generalized mass is $\phi_i^T M\phi_i$, the effective
mass is $(\phi_i^T M r_d)^2/(\phi_i^T M\phi_i)$, and its ratio is effective
mass divided by $r_d^T M r_d$. The full consistent mass matrix is used,
including translational-rotational coupling. Modes must be expanded using
homogeneous constraints, but need not be mass-normalized. Masses use the
model's mass units.

Cumulative ratios are sums in the supplied mode order; interpreting them as
captured mass requires mass-orthogonal modes. A subset of modes, a shifted
selection, omitted rigid modes, or constraints can leave the sum below one
even when all available constrained modes are included. For repeated
eigenvalues, individual contributions depend on the basis chosen within the
eigenspace. The total-mass denominator includes constrained-node mass and
therefore differs from a free-DOF-only convention.

Pass the report to `write_structural_modes_vtu` as optional `participation`
metadata, or call `write_modal_participation_csv(filename, eigenvalues,
participation, error)` for one row per mode with directional masses and
ratios. CSV frequency is cycles per model time unit and is blank for
nonpositive eigenvalues, matching the absence of real frequency in VTU
metadata. The CSV repeats directional total mass in each row.

For example, after preparing a beam model, constraints, and modal options:

```fortran
type(modal_participation_report) :: participation
! Other inputs and result arrays are prepared as for solve_beam_modes.
call solve_beam_modes(model, sections, formulation, density, constraints, &
    options, eigenvalues, modes, info, error, participation)
if (len(error) /= 0) error stop error
call write_structural_modes_vtu('modes.vtu', model, modes, eigenvalues, 6, &
    error, participation)
if (len(error) /= 0) error stop error
call write_modal_participation_csv('modes.csv', eigenvalues, participation, &
    error)
if (len(error) /= 0) error stop error
```

### Structural frequency response

`solve_modal_frequency_response` computes steady-state displacement and
rotation responses at requested one-based global DOF indices using modal
superposition. It accepts full mode vectors, their eigenvalues and generalized
masses, an array of requested frequencies, and complex nodal force and moment
phasors `loads(number_of_dofs,number_of_frequencies)`. This permits different
load amplitudes and phases at each frequency. The modes and eigenvalues from
the structural modal workflows may be used directly; their generalized masses
are one, or can be taken from `modal_participation_report%generalized_mass`.
The routine also accepts differently scaled, mass-orthogonal modes when their
actual generalized masses are supplied.

Select one `frequency_damping` model:

- `rayleigh_damping`: `alpha` and `beta` define $C=\alpha M+\beta K$;
  their units are inverse model time and model time, respectively.
- `modal_damping`: allocate `ratios` with one dimensionless damping ratio or
  one ratio per mode.
- `hysteretic_damping`: dimensionless `loss_factor` gives modal complex
  stiffness $(1+i\eta)K$. Nonzero loss factor requires positive frequencies;
  zero frequency is not treated as a static hysteretic solution.

For modal generalized mass $m_i$, the response uses denominator
$m_i[\lambda_i-\omega^2+i\omega(\alpha+\beta\lambda_i)]$ for Rayleigh
damping, replacing the imaginary term by $2i\zeta_i\sqrt{\lambda_i}\omega$
for modal damping or $i\eta\lambda_i$ for hysteretic damping. An undamped
singular mode at a requested frequency is reported as an error. Negative
eigenvalues are not supported.

Frequencies are **cycles per model time unit** (Hz when time is measured in
seconds); $\omega=2\pi f$. With the convention
$F(t)=\operatorname{Re}(\hat F e^{i\omega t})$, the returned phase is the
signed argument of the response phasor in **radians**, relative to the common
cosine time reference; negative phase is a lag. Response amplitudes use the
model's displacement or rotation units for each requested DOF. A zero
amplitude has undefined phase (`phase_valid` is false). The routine reports
perturbations about the modal equilibrium; it does not add prescribed offsets.

`write_frequency_response_csv` writes one row per frequency and requested DOF,
with columns `frequency_cycles_per_time_unit`, `dof`, `amplitude`, and
`phase_rad`. Undefined phases are empty. A truncated mode set omits the
contribution of unselected modes; there is no static correction. Only harmonic
nodal forces and moments are supported, not base excitation, nonproportional
or spatially varying damping, or direct frequency-domain solves.

For example, after computing modes and their participation report:

```fortran
type(frequency_damping) :: damping
type(frequency_response_report) :: response
! loads is complex, with one column per entry of frequencies.
damping%model = modal_damping
damping%ratios = [0.02d0]
call solve_modal_frequency_response(eigenvalues, modes, &
    participation%generalized_mass, frequencies, loads, requested_dofs, &
    damping, response, error)
if (len(error) /= 0) error stop error
call write_frequency_response_csv('response.csv', response, error)
if (len(error) /= 0) error stop error
```

`recover_solid_fields` returns small-strain stress and total strain at volume
quadrature points for supported 2D and 3D solid cells. It accepts isotropic or
anisotropic materials and the same nodal or callback temperature descriptions
as assembly. Plane-stress recovery includes the out-of-plane strains needed
to enforce zero out-of-plane stress; plane-strain recovery retains the
out-of-plane stresses. Finite-strain and hyperelastic recovery are not covered
by this routine.

`recover_shell_fields` returns small-strain Q8 director-shell fields at the
bottom (`layer=-1`), midsurface (`0`), or top (`1`, along the director).
The recovered transverse shear stresses include the shell's 5/6 shear
correction. For each requested layer, `write_structural_fields_vtu` writes the
fields on the midsurface mesh; the report itself includes the physical
quadrature positions at that layer.

`write_structural_fields_vtu` exports global Cartesian stress and total strain
components, descending principal stresses and strains, and von Mises stress.
The `strain_gamma_*` components are engineering shear strains; principal
strains use tensor shear. The writer first averages tensor components at cells
and nodes using physical weights, then calculates invariants from those
averages. Consequently the result can differ from an average of pointwise
invariants. `recovered_field_valid` flags locations with samples; unflagged
zero placeholders are not physical results. Averaging may smooth material
interfaces.
`compute_structural_measures` can also calculate these invariants directly
from quadrature samples or other caller-supplied tensor values without
writing a file.

`recover_beam_end_results` uses the beam assembly's local stiffness,
orientation, and optional thermal loads to report section end actions and
kinematic generalized strains in each element's local axes. The signs are
section actions on the positive local-axis face: the first end negates the
element's nodal action and the second uses it directly. With nonuniform
thermal input, these are element-equivalent end actions, not necessarily
pointwise section stresses. Beam cross-section stresses and von Mises stress
are not inferred from section properties alone.

`write_beam_vtu` writes those local end components as cell data, plus
length-weighted cell and nodal averages of forces, moments, shear strains and
curvatures transformed to global axes. Axial strain is also averaged as a
scalar. The averaged cell value is the mean of the two end values. Beam
resultant signs depend on element orientation; inconsistent connectivity or
intersecting beams can make nodal averages misleading. Use the local end
fields for discontinuities, and `beam_result_valid` to distinguish point
cells without beam results.

### Mixed beam-shell structures

`beam_shell_model` holds one beam mesh and one Q8 shell mesh with their
respective section, material, geometry, and (for modal analysis) density data.
Call `initialize_beam_shell_dof_map` before defining constraints or global
loads. The resulting `beam_shell_dof_map` orders nodes as all beam nodes
followed by shell-only nodes, and provides each component's mapping into six
global DOFs per union node. Only matching external node IDs are merged;
coordinates for a shared ID must agree to floating-point roundoff. Coincident
nodes with different IDs remain distinct and can be coupled with explicit
constraints.

`solve_beam_shell_static` and `solve_beam_shell_modes` assemble component
matrices independently, map them into the union ordering, and add their
contributions at shared DOFs. Static solves accept optional global loads and
the beam/shell thermal inputs supported by the component workflows. Modal
solves require beam and shell densities and return full mass-normalized modes
in the union-node DOF order.

For example, after configuring the mesh, section, constraints, and linear
solver, a beam static solve can be written as:

```fortran
call solve_beam_static(beam, [section], beam_timoshenko, constraints, &
    linear_solver, displacement, linear_info, error, applied_loads=load)
if (len(error) /= 0) error stop error
```

The corresponding beam modal workflow takes density and modal options and
returns eigenvalues and full mode vectors:

```fortran
call solve_beam_modes(beam, [section], beam_timoshenko, [density], &
    constraints, options, eigenvalues, modes, info, error)
if (len(error) /= 0) error stop error
```