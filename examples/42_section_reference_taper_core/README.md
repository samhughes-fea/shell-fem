# 42 · Reference case R3: tapered and cored closed tubes

The third reference case for the generalised section model
([roadmap D9](../../docs/d/D9_roadmap.md)): the elliptical tube of
[Example 41](../41_section_reference_tubes/), straight and tapering to half its chord,
with an aluminium wall and a sandwich wall. Taper stiffens bending by 1 to 2% over a
beam that uses each station's own section; the sandwich tube converges like the solid
one.

## Repositories used

| Repository | Role | Version | What this example takes from it |
|---|---|---|---|
| [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel) | input | v0.9.15 | The tube's geometry (elliptical stations with a chord that tapers, layout `0A-LC-0R`) and its curved second-order shell mesh |
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | input | v0.8.0 | The aluminium and T300/5208 ply cards, the foam card's type, the laminates and their first-order section stiffness |
| [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) | compares with this | not imported | Its sectional answers for the same tubes are set beside `results.json`; nothing here reads from it |

![Aluminium tubes over beam theory, and the tapered tube over the straight one for both walls](figures/section_reference_taper_core.png)

## The model

`shell_fem.verification.section_reference_cases`: the R2 tube (ellipse of chord 0.4 m
and thickness 0.2 m at the root, 8 mm wall, 2 m long, clamped at the root, open at
the tip), with two shapes and two walls.

| Shape | Chord at the tip |
|---|---|
| straight | 0.4 m |
| tapered | 0.2 m, linear along the span; the section keeps its shape, the wall its thickness |

| Wall | Plies |
|---|---|
| Aluminium | one isotropic ply, 8 mm |
| Sandwich | [0/90] T300/5208 faces, 0.5 mm plies, on 6 mm of PVC foam (E = 105 MPa, ν = 0.3) |

The loads are Example 41's: 1000 N/m along x, y and z and 1000 N m/m about z as a
Bredt shear flow, which follows the enclosed area as it tapers. Beam theory for the
aluminium tubes (`tube_beam_theory(taper=)`) integrates Timoshenko bending, the bar and
Bredt torsion along the span with each station's thin-wall section.

```bash
python examples/42_section_reference_taper_core/section_reference_taper_core.py
```

It takes about four minutes (two meshes of each tube: 20 and 40 sections along the
span) and writes `results.json` with the full tip motion under every load.

## Results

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

## Findings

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

These numbers are compared by the section model; none is an input to it.
