# V12 · Reference cases for the section model

## Scope

The cases the generalised anisotropic-section-model compares its sectional answers
with ([D9](../d/D9_roadmap.md)): shell models of simple closed sections under the
loads a section model takes, each checked here by mesh convergence and, where one
exists, a closed form. The section model compares with these numbers; it never reads
them as inputs. This page grew one case at a time, R1 to R8.

| Ref | Case | Status |
|---|---|---|
| R1 | Short cantilever boxes with pressure, gravity and centrifugal loads | below |
| R2 | Curved and pretwisted closed tubes, isotropic and laminated | below |
| R3 | Tapered and cored closed tubes | below |
| R4 | Heated and moisture-loaded closed tubes | below |
| R5 | Stress near a clamp and at a ply drop | below |
| R6 | Fibre angles from a ply book's rules: a tube with a geodesic tape | below |
| R7 | A ply of a general anisotropic material | below |
| R8 | Natural frequencies of a spinning and a prestressed box | below |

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

## R2 · Curved and pretwisted closed tubes

### Method

The geometry comes from the kernel (`tube_geometry`): a single-cell elliptical tube
of chord 0.4 m and thickness 0.2 m with an 8 mm wall, 2 m long, clamped at the root
and open at the tip, on the kernel's curved Quad8 mesh (20 sections along the span,
about 36 elements round). Four shapes: straight; pretwisted linearly to 30° at the
tip; curved, the axis moving 0.2 m along y at the tip as $(z/L)^2$; and both. Four
walls: aluminium, and [0/90]s, [45/−45]s and [20]4 in 2 mm plies of T300/5208 with
0° along the span.

Each tube takes four loads, uniform along the span: 1000 N/m along x, y and z with
the resultant at the skin centroid of each bay, and 1000 N m/m about z. The torque is
applied as the Bredt shear flow $m/(2A)$ along the wall (`add_bredt_torque`), which is
the shear flow of torsion itself. The sectional torque of the blade loads
([R6](../r/R6_linear_statics.md)) spreads it as $e_z \times r$, which also pushes on
the wall: an elliptical tube without ribs ovalises and twists 53% more under it.

`tube_response` returns the tip translation and twist under each load, sixteen
numbers per tube. The checks are beam theory on the straight aluminium tube
(`tube_beam_theory`: Timoshenko bending, a bar, Bredt torsion on the mid-line ellipse)
and the change of the direct terms on a mesh of twice the sections (`tube_mesh_change`).

```{figure} ../../examples/41_section_reference_tubes/figures/section_reference_tubes.png
:width: 100%

**Figure V12.2.** Tip motion along each load, over the straight tube of the same wall.
Drawn by `examples/41_section_reference_tubes`.
```

### Results

| Wall | Shape | u under fx (µm) | v under fy (µm) | w under fz (µm) | twist under mz (µrad) | twist under fz (µrad) |
|---|---|---|---|---|---|---|
| Aluminium | straight | 249.1 | 745.6 | 3.77 | 636.9 | 0.0 |
| Aluminium | pretwisted | 258.1 | 739.0 | 3.79 | 825.5 | 3.7 |
| Aluminium | curved | 262.2 | 781.7 | 12.56 | 642.2 | -0.0 |
| Aluminium | curved and pretwisted | 273.5 | 772.9 | 12.48 | 829.0 | 10.9 |
| [0/90]s | straight | 223.3 | 666.1 | 2.76 | 2413.6 | 0.0 |
| [0/90]s | pretwisted | 231.6 | 663.9 | 2.79 | 2752.5 | 10.1 |
| [0/90]s | curved | 259.3 | 743.3 | 10.41 | 2430.0 | -0.0 |
| [0/90]s | curved and pretwisted | 272.6 | 736.2 | 10.47 | 2773.4 | 28.4 |
| [45/−45]s | straight | 651.0 | 1927.4 | 10.35 | 366.0 | 0.1 |
| [45/−45]s | pretwisted | 674.1 | 1907.4 | 10.36 | 729.9 | 5.0 |
| [45/−45]s | curved | 663.9 | 1981.4 | 33.10 | 370.9 | 1.3 |
| [45/−45]s | curved and pretwisted | 690.1 | 1959.8 | 32.84 | 724.7 | 14.9 |
| [20]4 | straight | 366.2 | 1105.8 | 5.19 | 2182.3 | 82.6 |
| [20]4 | pretwisted | 415.2 | 1083.3 | 5.50 | 2891.3 | 99.1 |
| [20]4 | curved | 403.8 | 1213.4 | 18.50 | 2201.5 | 86.2 |
| [20]4 | curved and pretwisted | 458.2 | 1183.3 | 18.95 | 2910.4 | 122.7 |

The other twelve numbers of each tube are in
`examples/41_section_reference_tubes/results.json`. Straight aluminium tube over beam
theory: fx 1.0017, fy 1.0024, fz 0.9977, mz 1.0151.

### Findings

- **The straight aluminium tube is beam theory**: bending and extension within 0.25%
  of the Timoshenko beam and the bar, torsion 1.5% above Bredt (the wall is a twelfth
  of the minor axis thick). It has no coupling.
- **Every shape is converged**: halving the mesh along the span changes the direct
  terms of the four aluminium tubes by less than 0.01%.
- **Pretwist softens the elliptical tube in torsion.** Thirty degrees over the span
  raises the twist under torque by 30% for aluminium, 14% for the cross-ply, 33% for
  the off-axis wall and 99% for the angle-ply. The effect goes as the square of the
  twist rate (about 3%, 14% and 30% at 10, 20 and 30 degrees on an analytic mesh of
  the same tube) and is absent on a circular tube, so it comes from the shape of the
  section, not from the mesh or the load.
- **Pretwist couples extension and twist** (3.7 µrad under the axial load for
  aluminium, none when straight), and bending in the two planes (47 µm of v under fx).
- **Curvature couples the axial force to bending**: w under fz is 3.2 to 3.8 times
  the straight tube's, because the tip moves along the curved axis as the tube bends,
  and a force along x twists the tube.
- **The off-axis wall couples extension and twist in the straight tube** (82 µrad
  under the axial load, against 5.2 µm of extension) and bending with shear.

### Limits

One section shape and one twist and curvature each; linear statics; the tip is open,
so nothing holds the tip section's shape. The tip twist is the rigid rotation of the
tip section fitted to its nodes' translations. Uniform loads only: tip values under
two different loads are not reciprocal, their integrals along the span are.

## R3 · Tapered and cored closed tubes

### Method

The R2 tube, straight and with its chord tapering linearly to half at the tip
(`TUBE_VARIANTS["tapered"]`; the section keeps its shape and the wall its 8 mm), with
the aluminium wall and a sandwich wall: [0/90] faces of T300/5208 in 0.5 mm plies on
6 mm of PVC foam (`TUBE_WALLS["sandwich"]`, `SANDWICH`). The loads are R2's; the Bredt
shear flow follows the enclosed area along the taper. Each tube runs on 20 and 40
sections along the span. `tube_beam_theory(taper=)` integrates the beam equations
along the span with each station's own thin-wall section.

```{figure} ../../examples/42_section_reference_taper_core/figures/section_reference_taper_core.png
:width: 80%

**Figure V12.3.** The aluminium tubes over beam theory, and the tapered tube over the
straight one for both walls. Drawn by `examples/42_section_reference_taper_core`.
```

### Results

| Wall | Shape | u under fx (µm) | v under fy (µm) | w under fz (µm) | twist under mz (µrad) | Change from the coarser mesh |
|---|---|---|---|---|---|---|
| Aluminium | straight | 249.07 | 745.58 | 3.773 | 636.9 | 0.002% |
| Aluminium | tapered | 359.09 | 1069.51 | 4.671 | 1303.9 | 0.065% |
| Sandwich | straight | 887.28 | 2642.50 | 10.999 | 9273.8 | 0.001% |
| Sandwich | tapered | 1177.98 | 3326.09 | 13.656 | 19002.7 | 0.066% |

| Aluminium, shell over beam theory | fx | fy | fz | mz |
|---|---|---|---|---|
| straight | 1.0017 | 1.0024 | 0.9977 | 1.0151 |
| tapered (beam integrated along the tapering section) | 0.9877 | 0.9775 | 0.9995 | 1.0049 |

### Findings

- **Every tube is converged**: doubling the sections along the span changes the direct
  terms by less than 0.07%.
- **Taper stiffens bending beyond what the local section gives.** A beam that takes
  each station's own section is 1.2% (fx) and 2.3% (fy) more flexible than the shell,
  where the straight tube agrees within 0.25%. The walls of a tapering tube are
  inclined to the axis, so their direct stress carries part of the shear force, which
  a stationwise beam leaves out. Extension (0.05%) and torsion (0.5%) agree.
- **Halving the chord doubles the twist** under the same torque per span (2.05 for
  both walls) and raises the bending deflections by 43 to 44% for aluminium and 26 to
  33% for the sandwich, whose in-plane shear takes a larger share of the deflection.
- **The sandwich wall is 3.5 times as flexible as aluminium in bending and 14.6 times
  in torsion.** Its 2 mm of carbon carries the load and the foam holds the faces
  apart; against the solid [0/90]s wall of R2 with four times the carbon it twists
  3.84 times as much, so the core adds 4% to the torsional stiffness of the faces.

### Limits

One taper ratio and one sandwich. The sandwich wall is one first-order shell through
faces and core, so the core's transverse shear is smeared with the faces'
([V2](V2_plates.md)); nothing here loads the wall in bending enough to test that.

## R4 · Heated and moisture-loaded closed tubes

### Method

The straight R2 tube with the five walls of R2 and R3, under three states of
`TUBE_STATES`: a rise of 50 K, a moisture uptake of 0.5% by mass, and a gradient of
50 K across the wall with the mid-plane unchanged (`LoadCase.set_hygrothermal`). The
aluminium wall expands by 23.6e-6 per K and takes up no moisture; the T300/5208 card
carries its own coefficients.

A closed tube away from its ends is free to take the free strains of its wall.
`tube_free_strain` gives them from the laminate, $A^{-1} N_{ht}$ for these symmetric
walls, and `tube_hygrothermal_theory` turns them into three numbers: the tip
extension $\varepsilon_x L$, the growth of the section $\varepsilon_y$ and, where the
free strain has a shear part $\gamma$, the tip twist $-\gamma P L / (2A)$ with $P$ the
perimeter and $A$ the enclosed area of the mid-line (the minus is the kernel skin's
axes: normal outward, x to the tip, so y runs clockwise about z). A gradient wants a
curvature that a closed section cannot take, so in the free state it moves nothing.

`tube_hygrothermal` measures the same on the shell: the tip extension and twist, and
at the mesh section nearest mid-span the growth (the scale that best fits the
section's in-plane displacement) and the distortion (that scale along y less the one
along x, zero in the free state). The mesh is the kernel's flat Quad4 facets at 20 and
40 sections along the span; the curved mesh is set beside it in the last finding.

```{figure} ../../examples/43_section_reference_hygrothermal/figures/section_reference_hygrothermal.png
:width: 80%

**Figure V12.4.** Heated tubes over their walls' free strains, and the distortion of
the heated aluminium section on flat and curved elements. Drawn by
`examples/43_section_reference_hygrothermal`.
```

### Results

Shell on the finer mesh beside the free state of the wall ("Free").

| Wall | State | Tip extension (µm) | Free | Growth at mid-span (µε) | Free | Tip twist (µrad) | Free | Distortion (µε) |
|---|---|---|---|---|---|---|---|---|
| Aluminium | heated | 2371.41 | 2360.00 | 1181.13 | 1180.00 | 0 | 0 | -22.8 |
| Aluminium | gradient | -3.57 | 0.00 | -5.40 | 0.00 | 0 | 0 | 152.4 |
| Cross-ply | heated | 152.44 | 152.39 | 75.88 | 76.20 | 0 | 0 | 9.2 |
| Cross-ply | moist | 401.54 | 401.40 | 199.87 | 200.70 | 0 | 0 | 24.2 |
| Cross-ply | gradient | -0.14 | 0.00 | -0.36 | 0.00 | 0 | 0 | 10.5 |
| Angle-ply | heated | 154.56 | 152.39 | 76.55 | 76.20 | -0.6 | 0 | -8.9 |
| Angle-ply | moist | 407.10 | 401.40 | 201.64 | 200.70 | -1.6 | 0 | -23.4 |
| Angle-ply | gradient | -0.61 | 0.00 | 2.93 | 0.00 | 93.9 | 0 | -85.0 |
| Off-axis | heated | 265.49 | 264.97 | 977.11 | 993.52 | 11408.8 | 11543.4 | 461.0 |
| Off-axis | moist | 703.27 | 701.87 | 2605.31 | 2649.07 | 30451.0 | 30809.8 | 1229.3 |
| Off-axis | gradient | 1.50 | 0.00 | 2.49 | -0.00 | 171.3 | 0 | -59.1 |
| Sandwich | heated | 151.77 | 151.70 | 75.90 | 75.85 | 0 | 0 | -1.3 |
| Sandwich | moist | 399.76 | 399.59 | 199.92 | 199.79 | 0 | 0 | -3.5 |
| Sandwich | gradient | -0.29 | -0.00 | -0.20 | 0.00 | 0 | 0 | 5.6 |

### Findings

- **Away from the clamp the tube takes its wall's free strains.** On the finer mesh
  the tip extension is within 0.5% of eps_x L for four walls and 1.4% over for the
  angle-ply, and the growth at mid-span is within 0.5% of eps_y for all but the
  off-axis wall. Moisture gives the same ratios as heat, as a linear model must.
- **The differences are the clamp.** The root cannot grow, so a boundary layer there
  stretches along the span by the wall's Poisson ratio times the hoop strain it is
  denied: 11 µm for aluminium, 2 µm for the angle-ply, whose Poisson ratio is about 0.7.
- **The off-axis wall twists the tube by its free shear strain.** A [20]4 wall has a
  free shear of -720 µε at 50 K, which turns the tip by 11.4 mrad, 1.2% under
  -gamma P L / (2 A). The clamp holds the root's warping; between 1.4 and 1.8 m the
  twist rate is 1.003 of the free rate.
- **The clamp's hold on the section's shape reaches the whole span of the off-axis
  tube.** At mid-span its section grows 0.90 of the free strain along x and 1.37 along
  y (a distortion of 461 µε on a free growth of 994), falling to 0.99 and 1.03 at
  1.8 m. The other walls distort by 2 to 12% of their free growth at mid-span. A
  section model that takes the free state everywhere misses this (R5 takes up end
  effects).
- **A gradient through the wall moves the section's mean almost nothing**: extension
  and growth stay under 0.5% of the heated values for aluminium, cross-ply and
  sandwich. It does distort the section through the ends (152 µε for aluminium, 13% of
  alpha dT) and, for the angle-ply and off-axis walls, twists the tip by 0.09 and
  0.17 mrad through their bend-twist coupling.
- **The two meshes agree**: extension and growth change by less than 0.09% and the
  off-axis twist by 0.02% from 20 to 40 sections along the span.
- **The curved elements agree with the flat facets.** On the kernel's curved
  second-order mesh the heated aluminium tube distorts by -20 µε, as the flat facets
  do, and grows by 1.001 of alpha dT. This case is where bug SO-002 was found: before
  its fix the curved elements distorted that section by 725 µε, 0.61 alpha dT
  ([D6](../d/D6_bug_log.md#so-002)).

### Limits

One temperature and one gradient act through the whole wall. A separate temperature
per ply, which the roadmap lists for R4, is a load the shell takes
([V2](V2_plates.md)), but no tube is run with it yet. The tube is straight and uniform. The comparison is with
the free state, so it checks the loads and the wall's coefficients, not the stress
the clamp sets up, which R5 takes up.

## R5 · Stress near a clamp and at a ply drop

### Method

The R1 box, with every load put on over the last 0.1 m of its span (`TIP_REGION`) so
that the clamp and the drop are far from it. `wall_state` evaluates the element that
holds a point of the top wall, so a reading stays at the same place on every mesh.

**Clamp** (`box_clamp_stress`, aluminium wall). A shear force along y, as a traction on
the two webs, and a torque, as a Bredt shear flow on the four walls. The spanwise
membrane force of the top wall is read at 0.1, 0.2, 0.4 and 0.6 m from the root
(`CLAMP_STATIONS`) and on the clamp line: under the force over the beam's
$M c\,t / I$, at the corner and at the middle of the wall; under the torque over the
shear flow $T/(2A)$, at the corner and a quarter of the width in. A beam whose section
is free to warp has no axial stress in torsion, so the second pair is all end effect.

**Ply drop** (`box_ply_drop`). The walls are T300/5208 in 1 mm plies,
[0₃/90/0₂/90/0] from the inner face, and lose the two inner 0° plies at z = 0.6 m
(`PLY_DROP_STACK`, `PLY_DROP`, `ply_drop_walls`). The outer face stays where it is: the thin wall keeps
the reference surface and sits 1 mm off it. The box is pulled with 100 kN. Readings at
the middle of the top wall at `PLY_DROP_STATIONS`: the membrane force over the mean
$F/P$, and the spanwise strain of the outer surface over that of a uniform wall of the
same stack under the same force.

Each runs on n = 2, 4 and 8 elements across the height (0.1, 0.05 and 0.025 m).

```{figure} ../../examples/44_section_reference_end_effects/figures/section_reference_end_effects.png
:width: 100%

**Figure V12.5.** Top-wall stress near the clamp under a tip force and a tip torque,
and the outer strain through the ply drop, on three meshes. Drawn by
`examples/44_section_reference_end_effects`.
```

### Results

Clamp, tip shear force: top wall's membrane force over the beam's.

| Distance from the clamp | corner n = 2 | n = 4 | n = 8 | centre n = 2 | n = 4 | n = 8 |
|---|---|---|---|---|---|---|
| 0 (clamp line) | 1.374 | 1.569 | 1.798 | 0.836 | 0.823 | 0.823 |
| 0.1 m | 1.116 | 1.001 | 1.038 | 0.913 | 0.930 | 0.930 |
| 0.2 m | 0.962 | 0.991 | 0.993 | 1.001 | 0.993 | 0.990 |
| 0.4 m | 0.989 | 0.990 | 0.990 | 1.008 | 1.007 | 1.007 |
| 0.6 m | 0.999 | 0.999 | 0.999 | 1.001 | 1.001 | 1.001 |

Clamp, tip torque: top wall's membrane force over the shear flow.

| Distance from the clamp | corner n = 2 | n = 4 | n = 8 | quarter width n = 2 | n = 4 | n = 8 |
|---|---|---|---|---|---|---|
| 0.1 m | -0.212 | -0.184 | -0.185 | -0.110 | -0.087 | -0.091 |
| 0.2 m | -0.160 | -0.157 | -0.157 | -0.089 | -0.078 | -0.079 |
| 0.4 m | -0.104 | -0.103 | -0.103 | -0.055 | -0.053 | -0.053 |
| 0.6 m | -0.059 | -0.058 | -0.058 | -0.031 | -0.031 | -0.031 |

Ply drop: outer-surface strain at the middle of the top wall over the uniform wall's.

| Span position | n = 2 | n = 4 | n = 8 |
|---|---|---|---|
| 0.3 m (full stack) | 1.057 | 1.052 | 1.052 |
| 0.5 m | 1.387 | 1.402 | 1.402 |
| 0.55 m | 1.546 | 1.516 | 1.517 |
| 0.6 m, full stack side | 1.661 | 1.632 | 1.632 |
| 0.6 m, thin side | 0.606 | 0.606 | 0.604 |
| 0.65 m (thin) | 0.691 | 0.713 | 0.713 |
| 0.7 m | 0.776 | 0.810 | 0.811 |
| 0.9 m | 0.873 | 0.876 | 0.875 |

The membrane force stays within 1.3% of $F/P$ at every station. The tip extends by
109.45 µm, 2.9% more than two bars in series with each wall's axial stiffness.

### Findings

- **Shear lag at the clamp is resolved; the corner on the clamp line is not.** The
  middle of the wall carries 0.823 of the beam's stress at the root and the value does
  not move with the mesh. The corner reads 1.37, 1.57 and 1.80 on the three meshes:
  the clamped corner is singular, and no shell or solid mesh gives it a value. From
  0.2 m out (half the width) the three meshes agree within 0.3%, and the beam's
  stress holds within 1% from there.
- **A clamped box in torsion carries axial stress that a free-warping beam lacks.**
  At the corner it is 0.185 of the shear flow at 0.1 m and still 0.058 at 0.6 m, half
  the span: it falls by a factor of 3.2 over 0.5 m, a decay length of about 0.43 m,
  one box width. The meshes agree within 0.5% from n = 4.
- **A ply drop on one face bends the wall.** The dropped plies sit on the inner face,
  so the wall's neutral plane steps outward and the axial force bends the wall where
  it crosses. The outer surface strains 1.63 times the uniform wall's just before the
  drop and 0.60 just after, and the bending is still 5% at 0.3 m before and 12% at
  0.3 m after: the wide wall spans 0.4 m between the webs and holds little against
  it. The meshes agree within 0.1% at n = 4.
- **The force passes through the drop unchanged**, so a section model that steps its
  axial stiffness gets the resultant and, within 3%, the extension; it does not get
  the surface strain, which governs the strength of the plies either side.
- **At the corner the drop converges slowly** (1.41, 1.51, 1.57 on the thick side):
  the line where the neutral plane steps meets the web there.

### Limits

Two things the shell does not resolve. The stress at the clamped corner is singular
in the model; the readings start 0.1 m from the root. And the dropped plies hand
their load to the wall through interlaminar shear and peel over a few ply
thicknesses, which a shell has no way to show: the layered-solid detail of
`examples/22_ply_drop_solid_detail` gives those for a flat cap strip with a two-ply
drop (interface shear rising over the last 2 mm, its integral within 3% of the force
in the dropped plies). That detail has not been put into this box. One box, one drop,
one stack; the clamp is ideal (every degree of freedom held).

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
curved mesh (`quad8_curved`). The outer surface is smooth, so under the tape the wall
sits 2 mm further in. The wall is given to the kernel as a layer extent too, because an
element under an extent reports the extents' layers alone (the first published numbers
left the wall out there, [D6](../d/D6_bug_log.md) SO-005).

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
| Taped cylinder, h = 0.2 m: rule against constant angle | largest relative difference 9.2e-11 |
| Cone, h = 0.1 m: 432 taped elements | angle 13.03° to 17.68°; largest difference from Clairaut 0.016° |

Cone, on 704, 1,760 and 3,520 elements (13,200, 32,208 and 63,888 DOF; mean element
size 0.120, 0.076 and 0.054 m). Convergence is the grid convergence index of
[R11](../r/R11_grid_convergence.md) against the mean element size.

| Cone | 704 elements | 1,760 | 3,520 | Observed order | GCI of the finest | Rule over constant angle |
|---|---|---|---|---|---|---|
| Axial load, tip extension (µm) | 283.994 | 284.114 | 284.132 | 3.9 | 0.003% | 0.9993 |
| Axial load, tip twist (µrad) | 57.051 | 57.053 | 57.042 | not monotone | 0.002% (spread 0.02%) | 0.9939 |
| Torque, tip twist (mrad) | 0.96340 | 0.96489 | 0.96507 | 4.4 | 0.007% | 1.0000 |

### Findings

- **The rule reaches the element.** The kernel's angles follow Clairaut's relation to
  0.016°. The angle is interpolated between tows at the element's centroid. On the
  cylinder, the rule and the constant angle agree to round-off, so nothing is lost
  between the kernel, `build_layered` and the ply book.
- **On the cone the geodesic tape turns from 13° to 17.7°**, against the 15° of a
  constant-angle tape. The tube's extension-twist coupling is 0.61% lower with the
  rule. That is 30 times the mesh spread, so a section model has to read the
  per-element angles to land on this number.
- **The answers are converged.** Extension and torsional twist converge at order 4
  with a GCI under 0.01%. The coupled twist moves 0.02% between meshes but not
  monotonically, so its spread is the uncertainty to quote. The kernel's `h` is a
  target, not a refinement: its element count round the section snaps, and h = 0.14 m
  gives fewer elements than h = 0.2 m on this tube. So the case picks three meshes
  that do refine, and it measures them by mean element size.

### Limits

The tape covers a band inside one partition, and its elements must lie inside the band the
tows sweep. Since kernel 0.9.18 the geodesic tows cross into the next partition, up to a
fold of 30° or a web's foot (kernel decision 0051), so a wound wall can be built, but no
case here checks one. The 0°
axis is the kernel's E `e1`, the projected +z, which on this straight tube is the
meridian (kernel decision 0044 concerns bent axes). Linear statics only.

## R7 · A ply of a general anisotropic material

### Method

laminate-constitutive-model 0.10.0 added a general elastic law for a ply, any
symmetric positive-definite 6 × 6 stiffness (`AnisotropicProperties3D`); a ply of a
shell needs it monoclinic about its normal, so that in-plane and transverse shear do
not couple. `general_card` gives T300/5208 that way, in the fibre axes or with the
stiffness turned about the normal. `TUBE_WALLS["general"]` is four plies at 0° of the
card turned by 20° (`GENERAL_TURN`): the off-axis wall of R2, given as a material
instead of as a ply angle. The check is that the two say the same.

### Results

| Check | Largest relative difference |
|---|---|
| ABD of a laminate of the general card in the fibre axes against the library card, two stacks | under 1e-12 |
| ABD of the general wall against the off-axis wall | 4e-16 |
| Tip motion of the straight tube under the four loads of R2, general wall against off-axis wall (h = 0.3) | 1.6e-11 |

The tube has the couplings of an off-axis wall for the general material to match:
under the axial load the tip twists 82 µrad for 5.2 µm of extension.

### Findings

- **A general material answers as the orthotropic card it was made from**, to
  round-off, through the laminate, the shell section and the solve. The section model
  can hand either form across and expect the same shell.
- **The pin moved to laminate-constitutive-model 0.12.0** for this (0.8.0 before).

### Limits

The turned card is for stiffness: it has no expansion coefficients, and its
strengths are those of the fibre axes, which a failure criterion would read in the
turned axes. A stiffness that is not monoclinic about the ply normal is refused by
`Ply`, in the constitutive model, and has no shell here. No material that is not a
turned orthotropic one has been run.

## R8 · Spinning and prestressed boxes

### Method

The R1 box section on a length of 4 m, clamped at the root
(`r8_box` in {py:mod}`shell_fem.verification.rotating_benchmarks`), at n = 2 and 4 across the
height. Three states, each solved for its first four modes:

- spinning about its own long axis, z (`spinning_box`), where the two bending modes whirl;
- turning like a blade about the y axis through its root (`box_blade_modes`);
- at rest under a dead axial force of ±400 kN spread round the tip (`box_under_tension`).

The theory is [R12](../r/R12_free_vibration.md), checked on a spinning ring, rotating beams and against CalculiX in
[V9](V9_vibration.md#prestressed-and-spinning-structures). The ring there is the plane-strain section of a spinning tube, so it is
also the first case for a section model's own spectrum. `examples/46_spinning_structures/results.json`
holds every number, with the whirl of each mode.

### Results

First two modes of the box spinning about z, rad/s in the spinning frame, n = 2:

| Spin (rad/s) | Mode 1 | Mode 2 | Whirl | (R12.9) |
|---|---|---|---|---|
| 0 | 97.48 | 164.28 | 0, 0 | 97.48, 164.28 |
| 48.74 | 69.54 | 190.70 | 0.61, −0.90 | 69.39, 190.86 |
| 124.20 | grows at 31.79 /s | 260.96 | 0, −0.99 | grows at 31.66 /s, 261.42 |
| 197.14 | 54.87 | 332.52 | −0.92, −0.99 | 56.03, 333.28 |

First four modes in the other two states, n = 4:

| State | Modes (rad/s) |
|---|---|
| At rest | 97.46, 164.25, 545.70, 673.66 |
| Turning about y at 100 rad/s | 145.15, 168.83, 600.47, 689.33 |
| 400 kN tension | 117.02, 176.90, 571.22, 675.99 |
| 400 kN compression | 69.03, 150.11, 516.19, 671.19 |

### Findings

- **The box diverges for spins between its two bending frequencies at rest** and is
  stable again above both, held by Coriolis.
- **The two meshes agree within 0.1%** in every state.
- **Turning like a blade raises flapping (out of the plane of rotation) far more than lagging**: 97 to
  145 rad/s against 164 to 169 at 100 rad/s, since softening takes Ω² off the second.

### Limits

Isotropic walls only. The vibration is about the mesh's shape, not the loaded one.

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
| R2 straight aluminium tube against beam theory, coarse kernel mesh (h = 0.3) | 0.3% bending and extension; 1.5 ± 0.5% torsion |
| R2 straight tube has no coupling; the Bredt flow carries the torque and no force | 1e-4 of the direct term; 1% |
| R2 pretwist raises the twist under torque by 29.8%; the off-axis wall couples extension and twist | 1%; present |
| R3 tapered aluminium tube over the stationwise beam on the coarse mesh: 0.984, 0.974, 0.997, 0.997 | 0.004 |
| R3 the Bredt flow carries the torque along the taper; the sandwich twists 3.84 times the solid cross-ply | 1%; 0.05 |
| R4 free strain of the aluminium wall is alpha dT; heated aluminium tube on the coarse mesh: extension 1.006, growth 1.004 of free, distortion under 3%, on flat facets and on the curved mesh | exact; 0.002; 0.003 |
| R4 heated off-axis tube: twist 0.987 and extension 1.003 of free; moisture gives the same twist ratio | 0.003; 0.002; 0.1% |
| R4 a gradient through the sandwich wall moves extension and growth by less than 0.5% of the heated values | bound |
| R5 `wall_state` reads F / P on a uniformly pulled box, either side of an element line | 0.5% |
| R5 clamp at n = 2: centre 0.836 at the root, beam stress from 0.4 m, torque's axial force -0.212 to -0.059 and decaying | 0.005; 0.003; 0.004 |
| R5 ply drop at n = 2: force carried through, outer strain 1.66 and 0.606 either side, extension 1.028 of the bars | 1.5%; 0.02, 0.01; 0.004 |
| R7 general card against the library card (ABD), general wall against off-axis wall (ABD), and the two tubes' tip motion | 1e-12; 1e-12; 1e-8 |
| R8 box at n = 1: whirl frequencies below the first critical speed, growth rate between the two, frequencies above both, against (R12.9); signs of the whirl (`tests/test_rotating_modes.py`) | 0.2%; 5%; 3% |
