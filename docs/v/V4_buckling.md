# V4 · Linear buckling

## Scope

Checks the geometric stiffness and the eigenproblem of
[R7](../r/R7_linear_buckling.md) for every shell element against classical closed forms
for plates, a column and a cylinder, including a prestress that comes from temperature
rather than nodal loads.

## Method

Each problem is a function `problem(element, n)` in
{py:mod}`shell_fem.verification.buckling_benchmarks` that returns the critical load,
the closed form and their ratio.

| Problem | Model | Closed form |
|---|---|---|
| Plate in compression | simply supported, b = 0.5 m; aluminium at b/t = 100, and a $[0/90]_s$ T300/5208 laminate at a/b = 2 | $N = \frac{\pi^2}{b^2}\min_m\left[D_{11}\left(\frac{mb}{a}\right)^2 + 2(D_{12} + 2D_{66}) + D_{22}\left(\frac{a}{mb}\right)^2\right]$ |
| Plate in shear | square aluminium plate, $N_{xy}$ on all edges | $N = 9.3245\,\pi^2 D / b^2$ |
| Heated plate | square aluminium plate, edges held in plane, uniform temperature rise | $\Delta T = 2\pi^2 D (1-\nu) / (b^2 E \alpha t)$ |
| Column | cantilever strip, L = 1 m, axial tip load | $P = \pi^2 EI / (4L^2)$ |
| Cylinder | simply supported, R = L = 0.5 m, R/t = 200, axial compression | $N = E t^2 / \left(R\sqrt{3(1-\nu^2)}\right)$ |

```{figure} ../../examples/28_linear_buckling/figures/linear_buckling.png
:width: 100%

**Figure V4.1.** Computed over closed-form critical load against degrees of freedom,
and the first shear buckling mode of a square plate. Drawn by
`examples/28_linear_buckling`.
```

## Results

Computed over closed form, n elements along each edge:

| Problem | Element | n = 4 | 8 | 16 |
|---|---|---|---|---|
| Aluminium plate, compression | Quad8 / curved Quad8 | 1.014 | 0.9995 | 0.9994 |
| | Tri6 | 1.020 | 1.0002 | 0.9995 |
| | Quad4 / curved MITC4 | 1.092 | 1.021 | 1.005 |
| | Tri3 | 3.90 | 1.36 | 1.029 |
| | DKT | 1.0001 | 0.9993 | 0.9997 |
| | DKQ | 1.062 | 1.015 | 1.004 |
| $[0/90]_s$ plate, a/b = 2 | Quad8 / curved Quad8 | 1.017 | 1.0001 | 1.0000 |
| | Tri6 | 1.028 | 1.0015 | 1.0000 |
| | Quad4 / curved MITC4 | 1.115 | 1.027 | 1.007 |
| | DKT / DKQ | 1.007 / 1.073 | 1.0011 / 1.018 | 1.0002 / 1.004 |
| Aluminium plate, shear | Quad8 / curved Quad8 | 1.48 | 1.005 | 0.998 |
| | Tri6 | 1.039 | 1.0003 | 0.998 |
| | Quad4 / curved MITC4 | 1.79 | 1.142 | 1.032 |
| | DKT / DKQ | 0.813 / 1.57 | 0.954 / 1.111 | 0.988 / 1.026 |
| Heated plate | Quad8 | 1.014 | 0.9995 | 0.9994 |
| Column | Quad8 / Tri6 | 1.0001 | 1.0000 | 1.0000 |
| | Quad4 / curved MITC4 / Tri3 | 1.026 | 1.006 | 1.002 |

The cylinder, n along the quarter arc and the half length:

| Element | n = 8 | 12 | 16 |
|---|---|---|---|
| Curved Quad8 | 1.020 | 0.997 | 0.992 |
| Tri6 | 1.004 | 0.993 | 0.991 |
| Curved MITC4 | 1.114 | 1.063 | 1.054 |
| Quad4 | 1.108 | 1.061 | 1.053 |
| Quad8 (flat) | 0.971 | 0.976 | 0.965 |
| DKQ / DKT | 1.015 / 1.248 | 1.031 / 1.096 | 1.033 / 1.048 |

Sandwich plate in compression, b = 0.5 m, 3 mm glass faces on foam, computed over sandwich theory with the core's shear
(Quad8, n = 6):

| Core | 5 mm | 10 mm | 20 mm | 40 mm |
|---|---|---|---|---|
| `FSDTModel("equilibrium")` | 1.02 | 1.02 | 1.01 | 1.00 |
| `FSDTModel()`, factor 5/6 | 1.35 | 1.72 | 2.73 | 4.88 |

Tube under outside pressure, radius 0.1 m, wall 10 mm, E = 70 GPa, clamped at one end and open at the other, curved Quad8;
buckling pressure in MPa:

| Length | 0.5 m | 1 m | 2 m | 4 m |
|---|---|---|---|---|
| Dead (default) | 29.5 | 25.7 | 16.6 | 4.16 |
| `pressure="follower"` | 22.5 | 19.3 | 19.0 | 19.0 |

At 4 m the dead load twists the tube off, (R7.5) gives 4.15; a long tube under fluid pressure flattens at
E' h³ / (4 R³) = 19.2.

Box under outside pressure, 0.2 by 0.05 m, 2 mm skin, 4 m long, clamped at one end, Quad4. Springs straight across the short side stand for a
130 MPa foam and carry 76% of the pressure. First factor in kPa:

| Box | Dead | Follower |
|---|---|---|
| Empty | 333.5 | 457.8 |
| Springs in K only | 464.8 | 513.1 |
| Springs in K and in K_g (`extra_geometric_stiffness`) | 333.4 | 457.6 |

The first mode moves the section as a whole, so the springs must not change it.

## Findings

- **Fluid pressure needs `pressure="follower"`.** As a dead load it reads up to a third too high on short tubes and far too low on long ones
  ([bug log SO-011](../d/D6_bug_log.md#so-011)).

- **A sandwich needs the energy-consistent shear factor.** With 5/6 the faces hide the core's shear and the buckling load is
  too high ([bug log SO-010](../d/D6_bug_log.md#so-010)). Quad4 faces on a solid Hex8 foam core agree with the theory within 1%.
- **The quadratic elements converge to the closed forms.** The aluminium limit is
  0.9994: the closed forms are Kirchhoff results, and transverse shear takes 0.06% off
  at b/t = 100, which is the gap. DKT and DKQ, which have no shear, converge to 1.
- **DKT in shear depends on which way the triangles are cut.** The table takes the lower of
  the two signs of shear, where the cuts run along the tension. With the cuts along the
  compression the same plate reads 311, 1.41 and 1.08 at n = 4, 8 and 16 instead of 0.813,
  0.954 and 0.988. A blade web two or three elements deep therefore buckles far too early
  or far too late on DKT ([Example 48](../../examples/48_blade_dkt_triangles/)).
- **Flat and curved elements agree on flat plates**, as they should.
- **The heated plate** gets its prestress through the hygrothermal state of the load
  case, so it checks that path too.
- **The cylinder is the hardest case.** The classical value assumes a membrane
  prebuckling state that the end supports disturb, and many modes have nearly the same
  load. The curved elements land within 1%; the flat Quad8 is 3–4% low because
  faceting softens the shell.

## Limits

Linear buckling scales the whole reference load, and only membrane prestress enters
$\mathbf K_g$. A load that should stay fixed while another grows, or post-buckling,
needs the nonlinear solver ([V5](V5_nonlinear.md)).

The test: `tests/test_buckling.py`. The examples: `examples/28_linear_buckling`,
`examples/48_blade_dkt_triangles`.
