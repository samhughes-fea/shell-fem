# 44 · Reference case R5: stress near a clamp and at a ply drop

The fifth reference case for the generalised section model
([roadmap D9](../../docs/d/D9_roadmap.md)): the box of
[Example 40](../40_section_reference_boxes/) with its loads at the tip, read near the
clamp, and the same box with a laminated wall that drops two plies at mid-span. Shear
lag and held warping reach about one box width from the clamp; the ply drop bends the
wall and raises the outer strain by 63%.

## Repositories used

| Repository | Role | Version | What this example takes from it |
|---|---|---|---|
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | input | v0.8.0 | The aluminium and T300/5208 ply cards, the laminates (with the thin wall's offset) and their first-order section stiffness |
| [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) | compares with this | not imported | Its end-effect answers for the same box are set beside `results.json`; nothing here reads from it |

The box is an analytic shape built here, as in Example 40, so the geometry kernel is
not used.

![Top-wall stress near the clamp under a tip force and a tip torque, and the outer strain through the ply drop](figures/section_reference_end_effects.png)

## The model

`shell_fem.verification.section_reference_cases`: the R1 box (0.4 m wide, 0.2 m high,
8 mm wall, 1.2 m long, clamped at the root), Quad8 shells, loads over the last 0.1 m.

| Case | Wall | Load | Read |
|---|---|---|---|
| `box_clamp_stress` | aluminium | 1 kN along y on the webs; 1 kN m as a Bredt shear flow | spanwise membrane force of the top wall at 0, 0.1, 0.2, 0.4 and 0.6 m from the root |
| `box_ply_drop` | T300/5208, [0₃/90/0₂/90/0] from the inner face, the two inner plies stopping at 0.6 m | 100 kN pull | membrane force and outer-surface strain at the middle of the top wall through the drop |

```bash
python examples/44_section_reference_end_effects/section_reference_end_effects.py
```

It takes about half a minute (three meshes: 2, 4 and 8 elements across the height)
and writes `results.json`.

## Results

On the finest mesh (n = 8).

| Distance from the clamp | Tip force: corner over beam | centre over beam | Tip torque: corner over shear flow | quarter width |
|---|---|---|---|---|
| 0 (clamp line) | 1.798 (not converged) | 0.823 | | |
| 0.1 m | 1.038 | 0.930 | -0.185 | -0.091 |
| 0.2 m | 0.993 | 0.990 | -0.157 | -0.079 |
| 0.4 m | 0.990 | 1.007 | -0.103 | -0.053 |
| 0.6 m | 0.999 | 1.001 | -0.058 | -0.031 |

| Span position | Outer strain over the uniform wall's |
|---|---|
| 0.3 m (full stack) | 1.052 |
| 0.5 m | 1.402 |
| 0.55 m | 1.517 |
| 0.6 m, full stack side | 1.632 |
| 0.6 m, thin side | 0.604 |
| 0.65 m (thin) | 0.713 |
| 0.7 m | 0.811 |
| 0.9 m | 0.875 |

## Findings

- **Shear lag at the clamp is resolved; the corner on the clamp line is not.** The
  middle of the wall carries 0.823 of the beam's stress at the root on every mesh. The
  corner reads 1.37, 1.57 and 1.80 on the three meshes: it is singular. From 0.2 m out
  the meshes agree within 0.3% and the beam's stress holds within 1%.
- **A clamped box in torsion carries axial stress that a free-warping beam lacks**:
  0.185 of the shear flow in the corner at 0.1 m, 0.058 at 0.6 m, a decay length of
  about one box width.
- **A ply drop on one face bends the wall.** The neutral plane steps outward, and the
  outer surface strains 1.63 times the uniform wall's just before the drop and 0.60
  just after; 0.3 m away the bending is still 5% and 12%.
- **The force passes through the drop unchanged** (within 1.3% of F / P everywhere)
  and the tip extension is 2.9% over two bars in series.
- **What the shell does not give**: the interlaminar shear and peel at the ply ends.
  [Example 22](../22_ply_drop_solid_detail/) resolves those with a layered-solid
  detail of a flat cap strip; that detail is not built into this box.

These numbers are compared by the section model; none is an input to it.
