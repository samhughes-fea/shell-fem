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
| R2 to R5, R7 | Curved and pretwisted boxes, taper and cores, heat and moisture, end effects, a general anisotropic ply | open |
| R6 | Fibre angles from a ply book's rules: a tube with a geodesic tape | below |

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
  corners rotate. The tube is within 0.002% of the membrane closed form (0.2% before SO-002 was fixed).

The differences from beam theory are part of the reference. A section model that
carries shear lag and the Poisson coupling should land on the shell numbers; one that
does not should land on the closed forms.

### Limits

One box, one isotropic wall, linear statics. The clamp holds every degree of freedom,
so warping and the Poisson contraction are fully restrained at the root; a section
model with a different root condition will differ within a width of the root.
Pressure is a dead load along the undeformed normal.

## R6 · Fibre angles from a ply book's rules

### Method

{py:mod}`shell_fem.verification.fibre_rule_cases` builds a tube of circular section on
the kernel's `0A-LC-0R` layout (a skin and no webs). The tube is 1 m in diameter at
the root and 4 m long, clamped at the root, with the tip open (the kernel's tip
closure is left out). The wall is 4 mm of glass/epoxy [0/90]s. On the suction half of
the skin, a 2 mm T300/5208 tape covers 0.3 to 0.7 of the half's arc from z = 0.8 to
3.2 m. Its fibre rule is a geodesic that leaves z0 = 2 m at 15° from the meridian
(`structure.GeodesicFrom`). The kernel evaluates the rule per element (kernel decision
0051), and `build_layered` passes the angle on as `angles=`. The case's stand-in ply
book binds it the way plybook's `PlyBook.laminate` does. The loads are 10 kN/m axial
force and 1 kN·m/m torque, uniform along the span. The elements are the kernel's
curved mesh (`quad8_curved`).

| Case | Measured | Reference |
|---|---|---|
| Untaped cylinder | tip extension; tip twist under torque | $qL^2/(2EA)$, $mL^2/(2GJ)$ from the wall's $A$ matrix |
| Taped cylinder, rule and constant angle | extension and twist under each load | each other: on a cylinder a geodesic is a helix |
| Taped cone (tip 0.6 m) | each element's tape angle | Clairaut, $r \sin a = r_0 \sin a_0$ |
| Taped cone | extension, coupled twist under the axial load, twist under torque | three meshes (kernel h = 0.3, 0.2, 0.1 m) |

```{figure} ../../examples/45_fibre_rule_tube/figures/fibre_rule_tube.png
:width: 100%

Left: the tape's angle on each element of the cone, from the kernel, against
Clairaut's relation. Right: the cone's answers on three meshes.
```

### Results

`examples/45_fibre_rule_tube/results.json` holds every number below.

| Check | Result |
|---|---|
| Untaped cylinder, h = 0.1 m (60,984 DOF) | extension 0.99984, twist 0.99995 of the closed forms |
| Taped cylinder, h = 0.2 m: rule against constant angle | largest relative difference 1.1e-10 |
| Cone, h = 0.1 m: 432 taped elements | angle 13.03° to 17.68°; largest difference from Clairaut 0.016° |

Cone, on 704, 1,760 and 3,520 elements (13,200, 32,208 and 63,888 DOF; mean element
size 0.120, 0.076 and 0.054 m). Convergence is the grid convergence index of
[R11](../r/R11_grid_convergence.md) against the mean element size.

| Cone | 704 elements | 1,760 | 3,520 | Observed order | GCI of the finest | Rule over constant angle |
|---|---|---|---|---|---|---|
| Axial load, tip extension (µm) | 301.684 | 301.829 | 301.851 | 3.9 | 0.003% | 0.9983 |
| Axial load, tip twist (µrad) | 151.041 | 151.081 | 151.067 | not monotone | 0.008% (spread 0.03%) | 0.9935 |
| Torque, tip twist (mrad) | 1.03837 | 1.03998 | 1.04017 | 4.4 | 0.006% | 1.0002 |

### Findings

- **The rule reaches the element.** The kernel's angles follow Clairaut's relation to
  0.016°. The angle is interpolated between tows at the element's centroid. On the
  cylinder, the rule and the constant angle agree to round-off, so nothing is lost
  between the kernel, `build_layered` and the ply book.
- **On the cone the geodesic tape turns from 13° to 17.7°**, against the 15° of a
  constant-angle tape. The tube's extension-twist coupling is 0.65% lower with the
  rule. That is 20 times the mesh spread, so a section model has to read the
  per-element angles to land on this number.
- **The answers are converged.** Extension and torsional twist converge at order 4
  with a GCI under 0.01%. The coupled twist moves 0.03% between meshes but not
  monotonically, so its spread is the uncertainty to quote. The kernel's `h` is a
  target, not a refinement: its element count round the section snaps, and h = 0.14 m
  gives fewer elements than h = 0.2 m on this tube. So the case picks three meshes
  that do refine, and it measures them by mean element size.

### Limits

The tape covers a band inside one partition, because the kernel's geodesic tows do
not yet cross into the next partition (kernel decision 0051), and its elements must
lie inside the band the tows sweep. A full wound wall needs that kernel work. The 0°
axis is the kernel's E `e1`, the projected +z, which on this straight tube is the
meridian (kernel decision 0044 concerns bent axes). Linear statics only.

## In CI

| Check | Tolerance in the test |
|---|---|
| Wall sets and outward normals of `box_blade`; thin-wall section properties | exact |
| Gravity at n = 2: 1.049 of Timoshenko; 1.000 on the long box (`tests/test_section_reference_cases.py`) | 0.003; 0.002 |
| Rotation at n = 2: 0.9765 of the bar; 1.000 with ν = 0 | 0.002; 1e-5 |
| Pressure at n = 2 against the Richardson limit | 0.2% |
| Root reaction equals the weight; internal pressure gives no net root force | 1e-9 relative; 1e-6 N |
| Tube growth against $pR^2/(Et)$ | 0.3% |
| R6: bare cylinder at h = 0.2 m, flat Quad4, against the closed forms (`tests/test_fibre_rule_cases.py`) | 0.5% extension, 1% twist |
| R6: cylinder, rule against constant angle | 1e-8 relative |
| R6: cone, each element's angle against Clairaut | 0.05° |
