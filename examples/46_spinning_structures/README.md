# 46 · Spinning structures

Natural frequencies of structures that spin or carry a load, which is reference case R8
for the section model ([roadmap D9](../../docs/d/D9_roadmap.md)) and the evidence for
`rotating_modes`. A spinning ring is within 0.25% of the closed form, a rotating strip
within 0.14% of beam theory and a spinning cylinder within 0.4% of CalculiX. A coned strip
and a thin plate that the rotation reshapes need `steady_state="nonlinear"`, which brings them
from 22% and 47% off their references to 0.05% and 1.5%. The R8 box
whirls, diverges between its two critical speeds and is stable again above them, as a
shaft with two bending stiffnesses should.

## Repositories used

| Repository | Role | Version | What this example takes from it |
|---|---|---|---|
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | input | v0.12.0 | The isotropic ply card, the single-ply laminate, its first-order section stiffness and its density |
| [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) | compares with this | not imported | Its section dynamics for the same ring and box are set beside `results.json`; nothing here reads from it |

The shapes are analytic, so the geometry kernel is not used. CalculiX 2.21 (`ccx` on the PATH) gives
the plate and cylinder references; without it the saved ones are kept.

![Spinning ring against the closed form, rotating strip against beam theory, coned strip and thin plate about the mesh and about the deformed shape, clamped cylinder against CalculiX and the box spinning about its long axis](figures/spinning_structures.png)

## The models

All are aluminium (E = 70 GPa, ν = 0.3, ρ = 2700 kg/m³) and live in
`shell_fem.verification.rotating_benchmarks`. Frequencies are those seen from the
structure, in the frame that spins with it.

| Problem | Model | Reference |
|---|---|---|
| Ring | R = 0.5 m, 5 mm thick, plane strain, free in its plane; 24 curved Quad8 round | thin ring with hoop tension, spin softening and Coriolis; Bryan's split |
| Strip | 1 m × 50 mm × 10 mm cantilever, ν = 0, turning about its root; 12 Quad8 | Euler-Bernoulli beam by a converged Ritz solution, which gives the values of Wright et al. (1982) |
| Coned strip | the strip, rising 30° out of the plane of rotation; 12 curved Quad8 | inextensible beam with unlimited rotations, solved by Ritz and Newton with no code shared with the shell |
| Plate | 0.5 m square cantilever, 25 mm thick, axis through the root, at 0° and 45° to the plane of rotation; 8 × 8 Quad8 | CalculiX S8R on the same nodes |
| Thin plate | the same plate, 5 mm thick, at 45° | CalculiX S8R with `NLGEOM` |
| Cylinder | R = 0.5 m, 1 m long, 20 mm wall, clamped at one end, spinning about its axis; 6 × 24 curved Quad8 | CalculiX S8R on the same nodes |
| R8 box | the 0.4 m × 0.2 m × 8 mm box of Example 40, 4 m long, clamped at the root; Quad8, n = 2 and 4 across the height | two coupled oscillators at the box's frequencies at rest; two meshes |

CalculiX runs a static step with the centrifugal load, `*FREQUENCY` about it and
`*COMPLEX FREQUENCY, CORIOLIS`.

```bash
python examples/46_spinning_structures/spinning_structures.py
```

It takes about six minutes and writes `results.json`, which holds every number below.

## Results

**Ring**, forward and backward wave (rad/s), shell / closed form:

| Spin (rad/s) | n = 2 forward | n = 2 backward | n = 3 forward | n = 3 backward | n = 4 forward | n = 4 backward |
|---|---|---|---|---|---|---|
| 0 | 82.70 / 82.69 | 82.70 / 82.69 | 234.03 / 233.88 | 234.03 / 233.88 | 449.42 / 448.44 | 449.42 / 448.44 |
| 100 | 65.72 / 65.72 | 225.75 / 225.73 | 275.19 / 275.09 | 395.30 / 395.11 | 524.38 / 523.59 | 618.76 / 617.73 |
| 400 | 166.66 / 166.67 | 807.12 / 807.07 | 747.38 / 747.34 | 1228.46 / 1228.08 | 1292.92 / 1292.24 | 1671.15 / 1669.51 |

**Strip**, first two frequencies ωL²√(ρA/EI), shell / beam:

| Speed ΩL²√(ρA/EI) | Flap 1 | Flap 2 | Lag 1 | Lag 2 |
|---|---|---|---|---|
| 0 | 3.516 / 3.516 | 22.025 / 22.034 | 3.516 / 3.516 | 22.025 / 22.034 |
| 6 | 7.360 / 7.360 | 26.800 / 26.809 | 4.262 / 4.263 | 26.119 / 26.129 |
| 12 | 13.169 / 13.170 | 37.592 / 37.603 | 5.420 / 5.427 | 35.621 / 35.637 |

**Coned strip**, first two frequencies ωL²√(ρA/EI) and tip deflection, shell about the deformed
shape / beam, then the shell about the mesh:

| Speed ΩL²√(ρA/EI) | Mode 1 | Mode 2 | Tip deflection / L | About the mesh: mode 1 | mode 2 |
|---|---|---|---|---|---|
| 0 | 3.516 / 3.516 | 22.025 / 22.034 | 0.0000 / 0.0000 | 3.516 | 22.025 |
| 2 | 3.981 / 3.982 | 22.439 / 22.449 | -0.1265 / -0.1265 | 3.864 | 22.440 |
| 4 | 5.432 / 5.433 | 23.817 / 23.828 | -0.2875 / -0.2874 | 4.746 | 23.640 |
| 6 | 7.254 / 7.255 | 26.252 / 26.263 | -0.3674 / -0.3673 | 5.907 | 25.514 |
| 8 | 9.175 / 9.176 | 29.458 / 29.470 | -0.4062 / -0.4061 | 7.194 | 27.925 |

**Plate and cylinder**, shell over CalculiX, lowest and highest of the modes compared:

| Spin | Plate at 0° (5 modes) | Plate at 45° (5 modes) | Spin (rad/s) | Cylinder (6 modes) |
|---|---|---|---|---|
| 0 | 0.986 to 0.995 | 0.986 to 0.995 | 0 | 0.997 to 0.998 |
| 1 | 0.986 to 0.995 | 0.986 to 0.995 | 100 | 0.997 to 0.999 |
| 2 | 0.987 to 0.995 | 0.979 to 0.995 | 200 | 0.997 to 0.999 |

The plate's spin is Ω√(ρha⁴/D).

**Thin plate at 45°**, shell over CalculiX, lowest and highest of five modes, and the second mode
(ωa²√(ρh/D)):

| Spin | About the mesh | About the deformed shape | Second mode: about the mesh | about the deformed shape | CalculiX |
|---|---|---|---|---|---|
| 0 | 0.987 to 0.997 | 0.987 to 0.997 | 8.49 | 8.49 | 8.56 |
| 1 | 0.975 to 0.996 | 0.987 to 0.997 | 8.55 | 8.70 | 8.77 |
| 2 | 0.844 to 0.988 | 0.987 to 0.997 | 8.73 | 10.31 | 10.35 |
| 3 | 0.692 to 0.987 | 0.987 to 0.999 | 9.03 | 13.02 | 13.05 |
| 4 | 0.596 to 1.031 | 0.987 to 0.999 | 9.43 | 15.80 | 15.82 |
| 6 | 0.527 to 1.220 | 0.985 to 0.999 | 10.49 | 19.62 | 19.91 |

**R8 box spinning about its long axis**, first two modes (rad/s), n = 2 (8,784 DOFs):

| Spin (rad/s) | Mode 1 | Mode 2 | Growth (1/s) | Whirl | Two oscillators |
|---|---|---|---|---|---|
| 0 | 97.48 | 164.28 | 0 | 0, 0 | 97.48, 164.28 |
| 48.74 | 69.54 | 190.70 | 0 | 0.61, −0.90 | 69.39, 190.86 |
| 124.20 | 0 | 260.96 | 31.79 | 0, −0.99 | 0 (growth 31.66), 261.42 |
| 197.14 | 54.87 | 332.52 | 0 | −0.92, −0.99 | 56.03, 333.28 |
| 246.42 | 107.55 | 381.28 | 0 | −0.98, −0.99 | 108.75, 382.25 |

**R8 box turning like a blade** (about y through its root) and **under an axial tip force**, first four modes (rad/s):

| State | n = 2 | n = 4 (34,848 DOFs) |
|---|---|---|
| At rest | 97.48, 164.28, 545.92, 674.07 | 97.46, 164.25, 545.70, 673.66 |
| 50 rad/s | 111.50, 165.49, 560.19, 678.02 | 111.48, 165.45, 559.97, 677.62 |
| 100 rad/s | 145.17, 168.87, 600.69, 689.73 | 145.15, 168.83, 600.47, 689.33 |
| 400 kN tension | 117.04, 176.94, 571.43, 676.37 | 117.02, 176.90, 571.22, 675.99 |
| 400 kN compression | 69.09, 150.15, 516.52, 671.62 | 69.03, 150.11, 516.19, 671.19 |

## Findings

- **Coriolis splits each pair of waves of the ring** by 4nΩ/(n² + 1), the forward wave
  below the backward one as seen from the ring. The error does not grow with the speed:
  it is the mesh's, 0.2% for n = 4 at rest.
- **Spin softening is what separates flap from lag.** The tension stiffens both the same;
  in the plane of rotation Ω² comes off ω².
- **The plate and the cylinder keep their gap to CalculiX at every speed** (1.4% and 0.3%
  at rest), so the terms that come from the spin agree. The exception is the plate at 45°, whose second
  (twisting) mode drifts to 2.1%: the centrifugal load untwists it towards the plane of
  rotation, CalculiX vibrates it about that shape and shell-fem about the mesh.
- **A flexible structure has to be vibrated about its deformed shape.** The same plate five
  times thinner moves by about twice its thickness at speed 2, where its twisting mode
  reads 16% low about the mesh and 0.4% low about the deformed shape. What is left
  is the gap at rest, 1.3% at most, which halves on a 16 × 16 mesh. The rotation straightens the coned
  strip, and about the mesh its frequencies are 22% low.
- **The box diverges for spins between its two bending frequencies at rest.** Below them
  its first mode whirls forward and slows to a stop; above both it whirls backward and
  Coriolis holds it stable although its stiffness is negative in both directions. At
  1.5 times the second frequency the first mode is 1.1% below the two oscillators, which
  have no centrifugal stress in their walls.
- **The two meshes of the box agree within 0.1%.**

These are the numbers a section model with a rotating, prestressed section is compared
with; it never reads them as inputs.
