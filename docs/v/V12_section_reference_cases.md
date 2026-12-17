# V12 · Reference cases for the section model

## Scope

The cases the generalised anisotropic-section-model compares its sectional answers
with ([D9](../d/D9_roadmap.md)): shell models of simple closed sections under the
loads a section model takes, each checked here by mesh convergence and, where one
exists, a closed form. The section model compares with these numbers; it never reads
them as inputs. This page grows one case at a time, R1 to R7.

| Ref | Case | Status |
|---|---|---|
| R1 | Short cantilever boxes with pressure, gravity and centrifugal loads | below |
| R2 to R7 | Curved and pretwisted boxes, taper and cores, heat and moisture, end effects, per-element fibre angles, a general anisotropic ply | open |

## R1 · Short cantilever boxes

### Method

{py:mod}`shell_fem.verification.section_reference_cases` builds a rectangular box as
a blade mesh: width b = 0.4 m, height 0.2 m, 8 mm walls, length L = 1.2 m (L = 3b),
aluminium (E = 70 GPa, ν = 0.3, ρ = 2700 kg/m³), every degree of freedom held at the
root, the tip open. The elements are flat Quad8 with first-order shear, square on
every wall: n across the height, 2n across the width, 6n along the span.

| Case | Load | Measured | Reference |
|---|---|---|---|
| `box_gravity` | 9.81 m/s² across the box | tip deflection | Timoshenko cantilever, $qL^4/(8EI) + qL^2/(2GA_w)$, thin-wall $I$ and the two webs as $A_w$ |
| `box_centrifugal` | 20 rad/s about an axis through the root | tip extension | rotating bar, $\rho\Omega^2L^3/(3E)$ |
| `box_pressure` | 10 kPa inside | bulge of the wide wall at mid-span | none: Richardson limit of three meshes |
| `tube_pressure` | 100 kPa inside the tube of [V6](V6_blades.md) | radial growth at the free end | $pR^2/(Et)$ |

Section motion is the mean of the four corners, which move with the webs. The mean
over every node of a section also holds the sag of the walls between the corners,
which under gravity is a fifth of the corners' tip deflection of this box. The bulge is
measured relative to the corners. Convergence is the grid convergence index of
[R11](../r/R11_grid_convergence.md) on n = 2, 4 and 8.

```{figure} ../../examples/40_section_reference_boxes/figures/section_reference_boxes.png
:width: 100%

**Figure V12.1.** Gravity deflection and rotation extension of the box along the span
against beam theory, and the wide wall under internal pressure at mid-span. Drawn by
`examples/40_section_reference_boxes`.
```

### Results

| Case | n = 2 | n = 4 | n = 8 | Observed order | GCI of n = 8 | Closed form | n = 8 over closed form |
|---|---|---|---|---|---|---|---|
| Gravity, tip deflection (µm) | 15.461 | 15.488 | 15.496 | 1.8 | 0.024% | 14.735 | 1.052 |
| Rotation, tip extension (µm) | 8.6779 | 8.6826 | 8.6845 | 1.4 | 0.017% | 8.8869 | 0.977 |
| Pressure, bulge (mm) | 0.40281 | 0.40257 | 0.40255 | 3.3 | 0.001% | none | limit 0.402548 |
| Tube, radial growth (µm) | | | 35.778 | | | 35.714 | 1.002 |

The tube is on 16 × 20 curved Quad8. The numbers are those of
`examples/40_section_reference_boxes/results.json`, which also holds the corner motion
at every span station and the wall's shape.

### Findings

- **All three box cases are in the asymptotic range**, and the n = 8 values carry a
  grid convergence index below 0.03%.
- **Gravity: 5% above the Timoshenko beam, from shear lag.** The wide flanges of a
  short box do not carry the bending stress uniformly, which beam theory assumes. At
  L = 6b the same model is 1.1% above the beam and at L = 12b 0.05%.
- **Rotation: 2.3% below the rotating bar, from Poisson's ratio.** The load has a
  component across the section, which stretches the walls sideways and shortens them
  along the span, and the clamp holds the root section's shape. With ν = 0 the shell
  equals the bar to 1e-6.
- **Pressure: the wide wall bulges 0.403 mm at 10 kPa**, between the clamped strip
  (0.203 mm) and the simply supported strip (1.016 mm): the narrow walls let the
  corners rotate. The tube is within 0.2% of the membrane closed form.

The differences from beam theory are part of the reference. A section model that
carries shear lag and the Poisson coupling should land on the shell numbers; one that
does not should land on the closed forms.

### Limits

One box, one isotropic wall, linear statics. The clamp holds every degree of freedom,
so warping and the Poisson contraction are fully restrained at the root; a section
model with a different root condition will differ within a width of the root.
Pressure is a dead load along the undeformed normal.

## In CI

| Check | Tolerance in the test |
|---|---|
| Wall sets and outward normals of `box_blade`; thin-wall section properties | exact |
| Gravity at n = 2: 1.049 of Timoshenko; 1.000 on the long box (`tests/test_section_reference_cases.py`) | 0.003; 0.002 |
| Rotation at n = 2: 0.9765 of the bar; 1.000 with ν = 0 | 0.002; 1e-5 |
| Pressure at n = 2 against the Richardson limit | 0.2% |
| Root reaction equals the weight; internal pressure gives no net root force | 1e-9 relative; 1e-6 N |
| Tube growth against $pR^2/(Et)$ | 0.3% |
