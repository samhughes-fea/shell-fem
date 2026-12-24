# 40 · Reference case R1: short cantilever boxes

The first of the reference cases the generalised section model compares with
([roadmap D9](../../docs/d/D9_roadmap.md)): a short rectangular box, clamped at the
root, under gravity, rotation and internal pressure, on Quad8 shells. Gravity and
rotation are within 5% and 2.4% of beam theory for reasons the model shows (shear lag
and Poisson's ratio); the pressure case has no closed form and is converged to 0.001%.

## Repositories used

| Repository | Role | Version | What this example takes from it |
|---|---|---|---|
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | input | v0.8.0 | The isotropic ply card, the single-ply laminate and its first-order section stiffness |
| [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) | compares with this | not imported | Its sectional answers for the same box are set beside `results.json`; nothing here reads from it |

The box is an analytic shape (four flat walls), so the geometry kernel is not used.

![Gravity deflection and rotation extension along the span against beam theory, and the bulge of the wide wall under pressure](figures/section_reference_boxes.png)

## The model

`shell_fem.verification.section_reference_cases` builds the box as a `BladeMesh`
(`box_blade`): width 0.4 m (x), height 0.2 m (y), 8 mm walls, 1.2 m long (z), aluminium
(E = 70 GPa, ν = 0.3, ρ = 2700 kg/m³), every degree of freedom held at z = 0, the tip
open. Each wall has square elements: n across the height, 2n across the width, 6n
along the span.

| Case | Load | Measured | Check |
|---|---|---|---|
| `box_gravity` | 9.81 m/s² along −y | tip deflection of the corners | Timoshenko cantilever; three meshes |
| `box_centrifugal` | 20 rad/s about the y axis through the root | tip extension of the corners | rotating bar, ρΩ²L³/(3E); three meshes |
| `box_pressure` | 10 kPa inside | bulge of the wide wall at mid-span, relative to the corners | three meshes (no closed form) |
| `tube_pressure` | 100 kPa inside a circular tube (R = 0.5 m, t = 10 mm, L = 10 m) | radial growth at the tip | pR²/(Et) |

Section motion is the mean of the four corners, which move with the webs. The mean
over every node of a section also holds the sag of the walls between the corners:
under gravity the tip reads 18.5 µm that way against 15.5 µm at the corners.

```bash
python examples/40_section_reference_boxes/section_reference_boxes.py
```

It takes about two and a half minutes and writes `results.json`, which holds every
number below, the corner motion at every span station and the wall's shape.

## Results

Quad8, n = 2, 4 and 8 (2,736, 10,656 and 42,048 DOFs):

| Case | n = 2 | n = 4 | n = 8 | Observed order | GCI of n = 8 | Closed form | n = 8 over closed form |
|---|---|---|---|---|---|---|---|
| Gravity, tip deflection (µm) | 15.461 | 15.488 | 15.496 | 1.8 | 0.024% | 14.735 | 1.052 |
| Rotation, tip extension (µm) | 8.6779 | 8.6826 | 8.6845 | 1.4 | 0.017% | 8.8869 | 0.977 |
| Pressure, bulge (mm) | 0.40281 | 0.40257 | 0.40255 | 3.3 | 0.001% | none | Richardson limit 0.402548 |
| Tube, radial growth (µm) | | | 35.714 (16 × 20 curved Quad8) | | | 35.714 | 1.000 |

## Findings

- **Every case is converged**: the three meshes are in the asymptotic range and the
  n = 8 values carry a grid convergence index below 0.03%.
- **Gravity is 5% above the Timoshenko beam because the box is short.** Shear lag in
  the wide flanges adds deflection that beam theory leaves out. On a box four times as
  long (L = 12b) the same model is within 0.05% of the beam.
- **Rotation is 2.3% below the rotating bar because of Poisson's ratio.** The load's
  component across the section stretches the walls sideways and shortens them along
  the span, and the clamp holds the root's shape. With ν = 0 the shell matches the bar
  to 1e-6.
- **Under pressure the wide wall bulges 0.40 mm at 10 kPa**, between the clamped-edge
  and simply supported strip values, since the narrow walls give the corners some
  rotation. The tube matches the membrane closed form within 0.002% (0.2% before the curved
  elements' bending strain stopped seeing the membrane stretch, SO-002).

These are the numbers a section model with pressure, gravity and centrifugal loads is
compared with. The differences from beam theory are part of the reference: a section
model that includes shear lag and the Poisson coupling should land on the shell, not
on the closed form.
