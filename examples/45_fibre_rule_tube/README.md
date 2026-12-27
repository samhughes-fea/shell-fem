# 45 · Reference case R6: a tube whose tape follows a geodesic rule

Reference case R6 for the generalised section model ([roadmap D9](../../docs/d/D9_roadmap.md)):
fibre angles that vary element by element because a ply follows a rule on the surface.
The ply book authors the rule, the geometry kernel evaluates it per element, and
shell-fem carries the angle into the element's laminate. The geodesic tape's angle
follows Clairaut's relation to 0.016°. On a cylinder the rule equals the constant angle
to round-off. On a cone the rule changes the tube's extension-twist coupling by 0.61%,
30 times the mesh spread.

## Repositories used

| Repository | Role | Version | What this example takes from it |
|---|---|---|---|
| [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel) | input | v0.9.16 (fibre rules, decision 0051) | The tube's geometry and shell mesh, the tape's layer extent and its fibre rule (`structure.GeodesicFrom`), evaluated into `ShellMesh.layer_angles` |
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | input | v0.8.0 | The glass/epoxy and T300/5208 cards and the per-element laminates |
| [plybook](https://github.com/samhughes-fea/plybook) | not imported | | `PlyBook.laminate(..., angles=)` binds the kernel's angles the same way; the case's stand-in book copies its rule (radians to degrees, NaN keeps the ply's angle) |
| [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) | compares with this | not imported | Its sectional answers for the same tube are set beside `results.json` |

![The tape's angle per element on the cone against Clairaut's relation, and the cone's answers on three meshes](figures/fibre_rule_tube.png)

## The model

`shell_fem.verification.fibre_rule_cases` builds the tube on the kernel's `0A-LC-0R`
layout (a skin and no webs). It is 1 m in diameter at the root and 4 m long, clamped at
the root and open at the tip. The wall is 4 mm of glass/epoxy [0/90]s. A 2 mm
T300/5208 tape covers 0.3 to 0.7 of the suction half's arc from z = 0.8 to 3.2 m. Its
fibre rule is a geodesic that leaves z0 = 2 m at 15° from the meridian. The loads are
10 kN/m of axial force and 1 kN·m/m of torque, uniform along the span. The elements are
the kernel's curved mesh as `quad8_curved`.

| Case | Measured | Check |
|---|---|---|
| Untaped cylinder | tip extension, tip twist under torque | thin tube, $qL^2/(2EA)$ and $mL^2/(2GJ)$ |
| Taped cylinder | every answer, with the rule and with a constant 15° tape | each other (a geodesic on a cylinder is a helix) |
| Taped cone (0.6 m at the tip) | the tape's angle on each element | Clairaut, $r \sin a = r_0 \sin a_0$ |
| Taped cone | extension and coupled twist under the axial load, twist under torque | three meshes |

```bash
python examples/45_fibre_rule_tube/fibre_rule_tube.py
```

It needs kernel v0.9.16 or later, takes about seven minutes, and
writes `results.json`, which holds every number below. `--replot` redraws the figure.

## Results

| Check | Result |
|---|---|
| Untaped cylinder (60,984 DOF) | extension 0.99984, twist 0.99995 of the closed forms |
| Taped cylinder: rule against constant angle | largest relative difference 9.2e-11 |
| Cone: 432 taped elements | angle 13.03° to 17.68°; largest difference from Clairaut 0.016° |

Cone, on 704, 1,760 and 3,520 elements (13,200 to 63,888 DOF):

| Cone | 704 | 1,760 | 3,520 | GCI of the finest | Rule over constant angle |
|---|---|---|---|---|---|
| Axial load, tip extension (µm) | 283.994 | 284.114 | 284.132 | 0.003% | 0.9993 |
| Axial load, tip twist (µrad) | 57.051 | 57.053 | 57.042 | spread 0.02% | 0.9939 |
| Torque, tip twist (mrad) | 0.96340 | 0.96489 | 0.96507 | 0.007% | 1.0000 |

## Findings

- **The rule reaches the element.** The kernel's angles follow Clairaut's relation to
  0.016°. On the cylinder the rule and the constant angle agree to round-off.
- **On the cone the tape turns from 13° to 17.7°.** With the rule, the extension-twist
  coupling is 0.61% lower than with a constant 15° tape. A section model has to read
  the per-element angles to land on it.
- **The answers are converged** to 0.01%, and the coupled twist to its 0.02% spread.
  The kernel's `h` does not refine the mesh monotonically, so the case uses three
  meshes that do refine, and it measures them by mean element size.
- **Limit:** the tape stays inside one partition and inside the band its tows sweep.
  Since kernel 0.9.18 the tows also cross from one partition into the next, up to a fold of
  30 degrees or a web's foot; this example does not use that.

[V12](../../docs/v/V12_section_reference_cases.md) has the method and limits.
