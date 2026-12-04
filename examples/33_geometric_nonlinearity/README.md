# 33 · Geometric nonlinearity

`GeometricNonlinearRunner` solves large-displacement statics by Newton's method.
Each shell element keeps its linear stiffness and is carried through large rigid
rotations by a frame that follows it (element-independent corotational, Rankin and
Brogan 1986; Felippa and Haugen 2005):

- the frame is the best-fit rotation of the element's nodes (a polar decomposition),
  so it works for flat and curved elements and any node numbering;
- the element's own linear stiffness acts on the deformational displacements and
  rotations left once that frame is taken out;
- the quadratic elements add the second-order (Green-Lagrange) membrane strains of
  the rotation within them, `eps_ab += 1/2 u,a . u,b`; at the start of a path their
  tangent is the geometric stiffness K_g of linear buckling;
- the tangent is consistent, so Newton converges quadratically near equilibrium
  (it matches finite differences to 1e-9 for every element).

Loads are dead. Prescribed values in the boundary conditions scale with the load
factor, which gives displacement control. This example runs the benchmark set of
Sze, Liu and Lo (2004), whose reference paths come from ABAQUS S4R on fine meshes.

![Load-deflection paths of five benchmarks against closed forms and Sze et al.](figures/geometric_nonlinearity.png)

## The problems

| Problem | Model | Reference |
|---|---|---|
| Cantilever, end moment | strip L = 12, b = 1, h = 0.1, E = 1.2e6, ν = 0, clamped; end moment up to 2πEI/L, which rolls it into a full ring | closed form: −U = L − (EI/M) sin(ML/EI), W = (EI/M)(1 − cos(ML/EI)) |
| Cantilever, end force | strip L = 10, b = 1, h = 0.1, E = 1.2e6, ν = 0, clamped; dead tip force up to 4 (PL²/EI = 4) | the elastica (computed here) and Sze et al. Table 2a |
| Slit annular plate | R_i = 6, R_o = 10, h = 0.03, E = 21e6, ν = 0; one slit edge clamped, line force up to 0.8 lifting the other | Sze et al. Table 4a: W_A (inner) and W_B (outer radius) |
| Pinched hemisphere | R = 10, h = 0.04, E = 6.825e7, ν = 0.3, 18° hole; forces up to 400 alternating in and out every 90°, one quadrant | Sze et al. Table 5a |
| Hinged cylindrical roof | R = 2540, length 508, half-angle 0.1 rad, h = 12.7, E = 3102.75, ν = 0.3; straight edges hinged; centre pushed down by displacement control | Sze et al. Table 9a (traced with Riks) |

The problems are in `shell_fem.verification.nonlinear_benchmarks`:

```python
from shell_fem.verification import nonlinear_benchmarks as nb

bench = nb.slit_annular_plate("quad8_curved", 6, 30)
bench.errors()            # relative error at each reference load
bench.results.node_path(node, DOF.UZ)   # the whole path of one DOF
```

## Results

Largest relative error over the reference points of each problem (for the roof, the
load at each reference deflection):

| Problem | Element and mesh | DOF | Steps | Newton iterations | Worst error |
|---|---|---|---|---|---|
| End moment | Quad4 16 × 1 | 204 | 20 | 120 | 0.36% |
| | Curved Quad8 8 × 1 | 258 | 20 | 140 | 0.02% |
| End force | Quad4 16 × 1 | 204 | 20 | 80 | 0.03% |
| | Curved Quad8 8 × 1 | 258 | 20 | 101 | 0.24% |
| Slit annular plate | Quad4 10 × 80 | 5346 | 101 | 424 | 0.65% |
| | Curved Quad8 6 × 30 | 3678 | 40 | 248 | 0.47% |
| Pinched hemisphere | Quad4 16 × 16 | 1734 | 20 | 108 | 3.2% |
| | Curved Quad8 12 × 12 | 2886 | 20 | 120 | 1.5% |
| Hinged roof | Quad4 16 × 16 | 1734 | 60 | 137 | 0.87% |
| | Curved Quad8 8 × 8 | 1350 | 60 | 138 | 1.3% |

What the numbers show:

- **Large rotation is exact.** The strip closes into a ring at M = 2πEI/L with its
  tip back at the root and rotated by 2π to round-off, on 8 curved Quad8 elements
  (45° of rotation each).
- **The second-order membrane strains matter for quadratic elements.** Without them
  (`second_order=False`) the curved Quad8 reads the arc within each element as
  membrane strain: the slit plate is 5% stiff on 6 × 30 and the hemisphere 22–34% stiff
  on 8 × 8, against 0.5% and 3% with them. Tri3 and Quad4 go without by default:
  a linear element has no rotation within it to correct, and on Quad4 the terms lock
  (the hemisphere reads 7% stiff with them on 12 × 12, 4% without).
- **The hemisphere is the hardest case.** It deforms almost without stretching, so
  any spurious membrane strain stiffens it. Quad4 needs 16 × 16 and still reads 3%
  stiff at the largest load; curved Quad8 is within 1.5% on 12 × 12.
- **Displacement control follows the roof through snap-through,** including the
  falling branch between the limit load (2226 here and in the reference) and the
  minimum near −W_C = 20. Under load control the solver stops at the limit point or
  jumps to the far branch; arc-length is the next step.

## Limits

Loads are dead, so a pressure keeps its undeformed direction; follower pressure and
arc-length are not implemented yet. Strains are small within each element. Tri6
locks in nonlinear analyses as in linear ones and needs fine meshes. Multi-point
constraints stay linear.

Reference: K. Y. Sze, X. H. Liu and S. H. Lo, "Popular benchmark problems for
geometric nonlinear analysis of shells", Finite Elements in Analysis and Design 40
(2004) 1551-1569.
