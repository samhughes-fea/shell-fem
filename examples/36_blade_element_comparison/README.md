# 36 · The blade on three shell formulations

The blade of [Example 29](../29_full_blade_loading/) under its four load cases on
Reissner-Mindlin curved Quad8, CalculiX, flat Kirchhoff-Love DKQ facets and the
isogeometric Kirchhoff-Love spline blade of [Example 34](../34_isogeometric_blade/):
tip deflection and twist, spar-cap fibre stress, buckling factors, DOFs and run time.

![ULS flapwise and edgewise deflection, twist and suction-cap fibre stress along the span for every model](figures/blade_element_comparison.png)

## The models

The tip is left open in every model, because the spline blade has no tip closure.
Each model is clamped at the root.

| Model | Mesh | Theory | DOFs |
|---|---|---|---|
| Curved Quad8/Tri6 (the reference) | kernel curved second-order mesh, h = 0.2 m | FSDT | 53,760 |
| CalculiX S8R/S6 | the same mesh, node for node (threads = 1) | shell expanded to bricks | 53,760 |
| Flat DKQ/DKT | kernel linear mesh, h = 0.1 m and 0.05 m (`from_shell_mesh(..., kirchhoff=True)`) | CLPT | 43,416 and 91,332 |
| Spline blade | one degree-3 patch per kernel partition, 20 spans along, 0.1 m across | Kirchhoff-Love | 3,105 |

The loads are Example 29's: aero (a flapwise force, edgewise drag and a nose-down
pitching moment per unit span, spread over the skin of each span bay), gravity
(edgewise), rotation (2 rad/s) and ULS = 1.35 aero + 1.1 gravity + 1.0 rotation. The
spline blade takes the same tractions: it reads the reference blade's traction for
each span bay, and its gravity and centrifugal loads are the laminate's mass per area
times the acceleration at each point.

```bash
apt install calculix-ccx    # optional: ccx on the PATH adds the CalculiX row
python examples/36_blade_element_comparison/blade_element_comparison.py
```

It takes about 11 minutes. Without `ccx` the CalculiX row is left out.

## Results

Tip of the spar box (the mean of its four corners) and its twist, ULS:

| Model | DOFs | Time | Flap v (mm) | Edge u (mm) | Twist (°) | Buckling λ1, λ2 |
|---|---|---|---|---|---|---|
| Curved Quad8/Tri6 | 51,948 | 102 s | 337.2 | 4.13 | −0.4106 | 1.581, 1.595 |
| CalculiX | 51,948 | 76 s | 339.1 (+0.6%) | 4.24 (+2.7%) | −0.4053 (−1.3%) | 1.569, 1.583 |
| Flat DKQ, h = 0.1 m | 43,416 | 80 s | 339.8 (+0.8%) | 4.46 (+7.9%) | −0.4105 (−0.0%) | 1.769, 1.783 |
| Flat DKQ, h = 0.05 m | 91,332 | 229 s | 338.2 (+0.3%) | 4.25 (+2.9%) | −0.4102 (−0.1%) | 1.670, 1.684 |
| Spline blade | 3,105 | 32 s | 337.1 (−0.0%) | 4.12 (−0.1%) | −0.4091 (−0.4%) | – |

Aero alone: flap 251.3 mm on Quad8, 252.0 on DKQ at 0.05 m, 251.2 on the splines;
edge 11.68, 11.77 and 11.66 mm; twist −0.304°, −0.304° and −0.303°. Gravity moves the
tip edgewise by 10.57 mm in every model within 0.1%.

ULS carbon fibre stress in the caps (mean through the carbon), peak and the largest
difference from Quad8 along the span:

| Model | Suction cap (MPa) | Pressure cap (MPa) |
|---|---|---|
| Curved Quad8/Tri6 | −140.3 | 135.0 |
| CalculiX | −140.9 (0.4%) | 135.3 (0.2%) |
| Flat DKQ, h = 0.1 m | −138.4 (1.4%) | 140.2 (3.8%) |
| Flat DKQ, h = 0.05 m | −142.7 (2.4%) | 139.7 (3.4%) |
| Spline blade | −143.5 (2.3%) | 138.1 (2.3%) |

Run on geometry kernel v0.9.17, whose curved mesh has 51,948 DOFs; the figure is from an
earlier kernel's mesh of 53,760, with the CalculiX decks as they were before
[SO-003](../../docs/d/D6_bug_log.md#so-003).

On kernel v0.9.18 the meshes are smaller at the same h: 50,292 DOFs for Quad8 and
CalculiX, 22,020 and 55,416 for DKQ. Under ULS, Quad8 reads 337.2 mm, 4.13 mm and −0.4126° (twist
+0.5%), with buckling factors 1.579 and 1.593. CalculiX stays 0.6% above in flap and
0.9% below in twist, and its first factor is 1.567. DKQ's flap and twist stay within 0.8% of Quad8;
its first buckling factor is 1.786 at h = 0.1 m and 1.687 at 0.05 m, higher than in the table
because the meshes are coarser.

Times include building the model and every load case, on one core.

## Findings

- **The Kirchhoff-Love models agree with Quad8 within 1% in flap and twist.** The spline
  blade matches the flap and edge deflection to 0.1% with 17 times fewer DOFs, and runs
  in a third of the time.
- **Twist is up to 0.4% lower in Kirchhoff-Love.** FSDT is too soft where the
  spar-cap stack, offset by 4 mm, meets the webs ([bug log SO-006](../../docs/d/D6_bug_log.md#so-006); see also the tip-twist study of plan v2 B1, [PR 87](https://github.com/samhughes-fea/shell-fem/pull/87)): with the cap offset set to zero, or
  the transverse shear moduli raised a hundredfold, the spline blade and Quad8 agree
  within 0.3%.
- **CalculiX reads the twist 1.3% lower than Quad8 because of the cap offset, not the
  open tip.** With the tip closure the spar-box twist differs by about the same amount; the
  agreement of [Example 32](../32_full_blade_calculix/) is a fit to every node of the tip
  section, which the closure holds rigid. CalculiX makes every node where a web meets a
  cap a rigid knot, and offsets with knots deform too stiffly (bug log entry EX-002 in the
  D manual). Quad8 is too soft there (SO-006), so part of the gap is on its side. The gap was 1.9% on this mesh until the decks were put in plane stress, which
  stops the knots from also stiffening the wall through its thickness (entry SO-003).
- **Flat DKQ converges from above in edge bending** (+7.8% and +2.9% at 0.1 m and
  0.05 m on a 4 mm tip motion, a small quantity in the ULS case), as flat facets do on
  the curved leading edge.
- **Fibre stress agrees within 4%.** The largest differences sit at the root, where the
  clamp's local bending differs between the theories.
- **Flat DKQ overstates the buckling factor and falls toward Quad8's as the mesh is refined**:
  1.77 at 0.1 m and 1.67 at 0.05 m against 1.585 on Quad8 and 1.569 in CalculiX. The
  skin panels buckle in a short wave that flat facets resolve slowly. On two finer
  meshes (`--buckling-ladder`, below) it reads 1.647 and 1.631, 2.9% above Quad8 with
  five times its DOFs. The spline blade has no geometric stiffness yet, so no buckling
  factor.

### The DKQ buckling ladder

```bash
python examples/36_blade_element_comparison/blade_element_comparison.py --buckling-ladder
```

runs the ULS buckling factor alone on two finer DKQ meshes (17 minutes):

| Kernel mesh h (m) | DOFs | λ1 | λ2 | Above Quad8 (1.585) |
|---|---|---|---|---|
| 0.1 | 43,416 | 1.770 | 1.784 | 11.7% |
| 0.05 | 91,332 | 1.670 | 1.684 | 5.4% |
| 0.035 | 136,038 | 1.647 | 1.662 | 3.9% |
| 0.025 | 264,660 | 1.631 | 1.645 | 2.9% |

The factor falls with every mesh. The kernel's meshes are not uniform refinements of
one another (the DOFs do not go as 1/h²), so the extrapolated value depends on the
size measure: 1.575 with the nominal h and 1.622 with DOFs^(−1/2). Quad8's 1.585 lies
between them. Coarser DKQ meshes (0.15 and 0.2 m) are not in the converging range: they
read 1.82 and 1.79.

The comparison is linear and static. The spline blade's tractions follow the reference
blade's span bays, so a coarser reference changes its loads too.
