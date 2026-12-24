# 43 · Reference case R4: heated and moisture-loaded closed tubes

The fourth reference case for the generalised section model
([roadmap D9](../../docs/d/D9_roadmap.md)): the straight elliptical tube of
[Example 41](../41_section_reference_tubes/) with five walls, heated by 50 K, wetted
by 0.5% and under a 50 K gradient through the wall. Away from the clamp each tube
takes its wall's free strains, and the off-axis tube twists by its free shear; the
clamp's hold on the section's shape reaches the whole span of that tube.

## Repositories used

| Repository | Role | Version | What this example takes from it |
|---|---|---|---|
| [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel) | input | v0.9.15 | The tube's geometry (elliptical stations, layout `0A-LC-0R`) and its first-order shell mesh of flat Quad4 facets; the curved second-order mesh for the one comparison |
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | input | v0.8.0 | The ply cards with their expansion coefficients, the laminates, `HygrothermalState`, the hygrothermal resultants and the section stiffness |
| [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) | compares with this | not imported | Its sectional answers for the same tubes are set beside `results.json`; nothing here reads from it |

![Heated tubes over their walls' free strains, and the distortion of the heated aluminium section on flat and curved elements](figures/section_reference_hygrothermal.png)

## The model

`shell_fem.verification.section_reference_cases`: the R2 tube (ellipse of chord 0.4 m
and thickness 0.2 m, 8 mm wall, 2 m long, clamped at the root, open at the tip).

| Wall | Plies |
|---|---|
| Aluminium | one isotropic ply, 8 mm, 23.6e-6 per K, no moisture uptake |
| Cross-ply | [0/90]s T300/5208 |
| Angle-ply | [45/-45]s T300/5208 |
| Off-axis | [20]4 T300/5208 |
| Sandwich | [0/90] T300/5208 faces, 0.5 mm plies, on 6 mm of PVC foam |

| State | Change from the stress-free state |
|---|---|
| heated | +50 K, uniform |
| moist | +0.5% moisture by mass, uniform |
| gradient | 50 K across the wall, mid-plane unchanged |

The free state (`tube_hygrothermal_theory`) is the wall's free strain: tip extension
eps_x L, growth of the section eps_y and tip twist -gamma P L / (2 A). The shell
(`tube_hygrothermal`) gives the tip extension and twist, and at mid-span the growth
and the distortion (growth along y less growth along x).

```bash
python examples/43_section_reference_hygrothermal/section_reference_hygrothermal.py
```

It takes about five minutes (two meshes of each tube: 20 and 40 sections along the
span) and writes `results.json`.

## Results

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

## Findings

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
  ([D6](../../docs/d/D6_bug_log.md#so-002)).

These numbers are compared by the section model; none is an input to it.
