# V9 · Free vibration

## Scope

Checks the mass matrices and the eigenproblem of [R12](../r/R12_free_vibration.md) for
every shell element, with consistent and HRZ-lumped mass, against published and
closed-form natural frequencies of plates and a cylinder. Then checks structures that
spin or carry a load ([below](#prestressed-and-spinning-structures)).

## Method

Each problem is a function `problem(element, n, mass=...)` in
{py:mod}`shell_fem.verification.vibration_benchmarks` that returns the first six
frequencies, their references and the ratios. Example 38 runs every element on three
meshes and saves every run in `examples/38_free_vibration/results.json`.

| Problem | Model | Reference |
|---|---|---|
| SS plate | square aluminium plate, a = 0.5 m, a/t = 100, hard simple support | $\omega = \pi^2 (m^2 + n^2) \sqrt{D/\rho t}\,/a^2$ {cite:p}`leissa1969` |
| Clamped plate | the same plate, all edges clamped | Leissa's Table 4.23 {cite:p}`leissa1969` |
| Cantilever plate | the same plate, one edge clamped | Leissa's C-F-F-F values, ν = 0.3 {cite:p}`leissa1973plates` |
| [0/90]s plate | simply supported T300/5208, a/t = 200 | Navier series for a specially orthotropic plate {cite:p}`leissa1969` |
| Cylinder | shear-diaphragm ends, R = 0.5 m, L = 1 m, R/t = 100; one quarter with symmetry | exact solution of Sanders' equations {cite:p}`sanders1959,leissa1973shells` |

The plates have only their bending free. The quadratic elements run at n = 4, 8 and 16
elements along each edge, the linear and Kirchhoff-Love elements at 8, 16 and 32. The
cylinder has n elements along its half length and 3n round its half circumference.

```{figure} ../../examples/38_free_vibration/figures/free_vibration.png
:width: 100%

**Figure V9.1.** Worst error of the first six frequencies against degrees of freedom for
every element and problem (consistent mass), and consistent against lumped mass for the
fundamental of the clamped plate. Drawn by `examples/38_free_vibration`.
```

## Results

Worst $|\omega/\omega_\text{ref} - 1|$ over the first six modes on the finest mesh, with
consistent mass. The table is written from `results.json` at each docs build, and a row
outside its tolerance fails the build:

```{include} measured/V9.md
```

## Findings

- **The quadratic elements (Quad8, curved Quad8, Tri6) are within 0.35 % of every
  closed form** and of Leissa's clamped plate at n = 16. They sit just below the
  Kirchhoff references: transverse shear and rotary inertia, which the references leave
  out, take 0.1 to 0.3 % off at a/t = 100.
- **The cantilever plate reads 0.6 to 0.9 % low for every element.** Leissa's values come
  from a Ritz solution, an upper bound about 0.6 % above the converged frequencies; all
  eight elements converge to the same answer.
- **Kirchhoff-Love DKT and DKQ converge from above at order 2** and are within 0.9 % at
  n = 32; **Quad4 and curved MITC4** are within 1.1 % at order 2; **Tri3** is the stiffest
  and is 2.1 % high on the cross-ply plate at n = 32, inside its 3 % tolerance.
- **Lumped mass converges from below** for the linear and Kirchhoff-Love elements and
  reduces their error on a given mesh (from 0.63 to 0.33 % for DKQ on the simply
  supported plate at n = 32); on the quadratic elements lumped mass sits slightly lower,
  within 0.6 % of consistent mass at n = 16.
- **The Sanders cylinder** checks membrane-bending coupling: the six lowest modes are
  m = 1 with n = 3 to 8 circumferential waves, and the quadratic elements match all six
  to 0.12 %.

(prestressed-and-spinning-structures)=

## Prestressed and spinning structures

`rotating_modes` solves the vibration problem in the frame that spins with the structure
(R12.6): centrifugal prestress, spin softening and Coriolis. The problems are in
{py:mod}`shell_fem.verification.rotating_benchmarks` and Example 46 runs them.

| Problem | Checks | Reference |
|---|---|---|
| Thin ring spinning about its axis, 0 to 400 rad/s, two, three and four waves | Coriolis, softening and hoop tension together | closed form of the thin ring; Bryan's split {cite:p}`bryan1890` in the inextensible limit |
| Slender strip turning about its root, flapping and lagging | tension stiffening, softening | Euler-Bernoulli beam by Ritz, equal to {cite:t}`wright1982` |
| Strip under a dead axial force | prestress from any load | the same beam |
| Square plate at 0° and 45° to the plane of rotation | the same on a plate | CalculiX 2.21, S8R on the same nodes |
| Flexible strip coned 30° out of the plane of rotation, which straightens it | modes about the deformed shape | inextensible beam with unlimited rotations, by Ritz and Newton |
| Plate five times thinner at 45°, which untwists | the same on a plate | CalculiX with `NLGEOM` |
| Cylinder clamped at one end, spinning about its axis | Coriolis on a shell with every edge effect | CalculiX, `*COMPLEX FREQUENCY, CORIOLIS` |
| Box spinning about its long axis (R8) | whirl, divergence, stability above the critical speeds | (R12.9) |

```{figure} ../../examples/46_spinning_structures/figures/spinning_structures.png
:width: 100%

**Figure V9.2.** The ring against its closed form, the strip against the beam, the coned
strip and the thin plate about the mesh and about the deformed shape, the cylinder
against CalculiX and the R8 box against (R12.9). Drawn by
`examples/46_spinning_structures`.
```

| Problem | Largest difference from the reference |
|---|---|
| Ring, 24 curved Quad8 round | 0.22% (four waves at rest); 0.01% for two waves at any speed |
| Strip, flap; lag | 0.04%; 0.13% |
| Cylinder over CalculiX | 0.33% at rest, 0.32% at 200 rad/s |
| Plate at 0° over CalculiX | 1.4% at rest, 1.3% at the highest speed |
| Plate at 45° over CalculiX | 1.4% at rest; 2.1% on its twisting mode at the highest speed |
| Coned strip about its deformed shape, first two modes | 0.04% up to ΩL²√(ρA/EI) = 8 (22% about the mesh) |
| Thin plate at 45° about its deformed shape, five modes | 1.3% at rest, 1.5% at the highest speed (47% about the mesh) |
| R8 box, first two modes | 0.2% up to half the first critical speed; growth rate within 3.1% between them |

- **The spin terms add no error of their own.** Where the shell and its reference differ
  at rest, through the mesh or the clamp, the ratio stays the same as the speed rises.
- **A flexible structure needs the deformed shape.** At 45° the centrifugal load untwists the
  plate. CalculiX vibrates it about the untwisted shape and shell-fem, by default, about the
  mesh, which is the 2.1% above. A plate five times thinner moves by about twice its
  thickness at the same dimensionless speed, and its twisting mode reads 16% low; with
  `steady_state="nonlinear"` ((R12.10), (R12.11)) it is within 0.5% there, and every mode keeps
  about the gap it has at rest up to three times that speed.
- **A buckled state is refused.** `vibration_modes(prestress=)` goes to zero at the
  linear buckling load of [R7](../r/R7_linear_buckling.md) and raises past it.

(vibration-in-water)=

## Vibration in water

Example 49 puts the strip-heave added mass, with the flat plate's coefficient, on
cantilever plates and a closed box. The square plate is that of {cite:t}`lindholm1965`, whose
measurements are taken from {cite:t}`wu2009`. The longer plates are compared with a potential-flow
solution by doublet panels, itself within 0.5% of the formula of {cite:t}`gracey1941` for rigid
plates 5 to 20 chords long.

```{figure} ../../examples/49_vibration_in_water/figures/vibration_in_water.png
:width: 100%

**Figure V9.3.** The square plate against the measurements, longer plates against potential
flow, and a closed box against a beam. Drawn by `examples/49_vibration_in_water`.
```

| Span / chord | First bending | Second bending | First twist | First twist, 3/8 of the density |
|---|---|---|---|---|
| 1 | −25.0% | −31.3% | −35.0% | −7.6% |
| 5 | −7.6% | −9.4% | −30.4% | −1.0% |
| 10 | −4.0% | −4.8% | −29.9% | −0.4% |

- **Against the measurements** the strip model reads 14 to 36% low on the square plate's five
  modes; potential flow reads 3 to 14% high. The added mass model is the whole shortfall: against
  potential flow it is 25 to 38% low, from the missing flow along the span and round the tip in bending and from the
  even spread across the chord in twist and chordwise bending.
- **On a plate five chords long** (tests quoted by {cite:t}`yildizdag2019`) potential flow is within 2.3% of the
  measured drop from air to water in all five modes. On the square plate 3 to 13% is left, which the
  mesh and a wall at the clamp do not explain; Example 49 gives the split for each mode.
- **Twist is wrong at every length.** The uniform density has 8/3 of the water's pitch
  inertia. Three eighths of it gives the twisting modes, in a run of their own.
- **On a closed section every wall carries the density.** Half the plate's value gives the box's
  flap frequency within 0.2% of a beam with the same added mass; the full value reads
  26% low. The side walls still add mass edgewise, which no single density avoids.

`SectionAddedMass` puts the potential flow itself on whole sections, as matrices along the span ((R12.12)). One
run then gives bending and twist, against the same flow acting on the plate's modes:

| Span / chord | First bending | Second bending | First twist |
|---|---|---|---|
| 1 | +0.2% | −0.7% | +0.2% |
| 5 | 0.0% | −0.1% | 0.0% |
| 10 | 0.0% | 0.0% | 0.0% |

- **The closed box carries the water once.** Its flap frequency is within 0.1% of a beam in the same flow, and
  its edge frequency is the one in air.
- **With `edgewise_kg_m` the box's edge frequency falls as a beam's does**, by $\sqrt{m/(m + m_e)}$, within 0.5% on 24 points
  (`tests/test_added_mass.py`), and its flap frequency does not change. This checks how the value is applied; the value itself
  comes from the caller.
- **Modes that bend across the chord read high:** 14% on the square plate's fourth mode and 23% on its fifth.

## Limits

There is no damping. The plates of the first part are
thin, so a thick-plate (Mindlin) reference is not tested here. The water is ideal, still and
unbounded, and no whole blade is checked in it. The flow is that of a flat plate, on the box too.

The tests: `tests/test_vibration_benchmarks.py`, `tests/test_rotating_modes.py`,
`tests/test_added_mass.py`. The examples: `examples/38_free_vibration`,
`examples/46_spinning_structures`, `examples/49_vibration_in_water`.
