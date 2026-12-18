# 41 · Reference case R2: curved and pretwisted closed tubes

The second reference case for the generalised section model
([roadmap D9](../../docs/d/D9_roadmap.md)): a single-cell elliptical tube, straight,
pretwisted, curved and both, with an aluminium wall and three laminated ones, under a
uniform force along each axis and a uniform torque. Sixteen tubes, sixteen numbers
each. The straight aluminium tube matches beam theory; pretwist softens the elliptical
tube in torsion by 14% to 99%, depending on the wall.

## Repositories used

| Repository | Role | Version | What this example takes from it |
|---|---|---|---|
| [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel) | input | v0.9.15 | The tube's geometry (elliptical stations with twist and offset, layout `0A-LC-0R`) and its curved second-order shell mesh |
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | input | v0.8.0 | The aluminium and T300/5208 ply cards, the laminates and their first-order section stiffness |
| [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) | compares with this | not imported | Its sectional answers for the same tubes are set beside `results.json`; nothing here reads from it |

![Tip motion along each load, over the straight tube of the same wall, for the four shapes and four walls](figures/section_reference_tubes.png)

## The model

`shell_fem.verification.section_reference_cases` takes the geometry from the kernel
(`tube_geometry`): an ellipse of chord 0.4 m and thickness 0.2 m, 8 mm wall, 2 m long,
nine stations, pitch axis at mid-chord, no webs or caps. The tube is clamped at the
root and open at the tip, on the kernel's curved Quad8 mesh with 20 sections along the
span (h = 0.2) and about 36 elements round.

| Shape | Pretwist at the tip | Offset of the tip along y |
|---|---|---|
| straight | 0 | 0 |
| pretwisted | 30°, linear along the span | 0 |
| curved | 0 | 0.2 m, as (z/L)² |
| curved and pretwisted | 30° | 0.2 m |

| Wall | Plies (from the span direction) |
|---|---|
| Aluminium | one isotropic ply, E = 70 GPa, ν = 0.3 |
| [0/90]s | four 2 mm plies of T300/5208 |
| [45/−45]s | the same |
| [20]4 | the same, all at 20°: extension and twist are coupled |

Loads, each uniform along the span: 1000 N/m along x, y and z, spread over the skin
with its resultant at the skin centroid of each bay, and 1000 N m/m about z as the
Bredt shear flow m/(2A) along the wall (`add_bredt_torque`). The usual sectional
torque of the blade loads pushes on the wall as well as along it and ovalises an
elliptical section that has no ribs: the same tube twists 53% more under it.

```bash
python examples/41_section_reference_tubes/section_reference_tubes.py
```

It takes about six minutes and writes `results.json`: for every tube and load the tip
translation (u, v, w) and twist, sixteen numbers per tube, and the beam-theory values.

## Results

The direct terms and the extension-twist coupling (the full tables are in
`results.json`):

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

Straight aluminium tube over beam theory: fx 1.0017, fy 1.0024, fz 0.9977, mz 1.0151.

## Findings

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

These numbers are compared by the section model; none is an input to it.
