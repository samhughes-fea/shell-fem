# V5 · Geometric nonlinearity

## Scope

Checks the corotational formulation and Newton solver of
[R8](../r/R8_corotational.md): that the tangent is consistent, that large rigid
rotations are exact, and that load paths match the benchmark set of
{cite:t}`sze2004`, whose reference paths come from ABAQUS S4R on fine meshes.

## Method

- **Tangent.** The assembled tangent of every element is compared with central finite
  differences of the internal force at a deformed state.
- **Benchmarks.** Five problems in {py:mod}`shell_fem.verification.nonlinear_benchmarks`,
  each returning the whole load path and the relative error at each reference load.

| Problem | Model | Reference |
|---|---|---|
| Cantilever, end moment | strip L = 12, moment up to $2\pi EI/L$, which rolls it into a ring | closed form |
| Cantilever, end force | strip L = 10, dead tip force up to $PL^2/EI = 4$ | the elastica, and Sze et al. Table 2a |
| Slit annular plate | $R_i = 6$, $R_o = 10$, h = 0.03; line force lifting one slit edge | Table 4a |
| Pinched hemisphere | R = 10, h = 0.04, 18° hole; forces up to 400 | Table 5a |
| Hinged cylindrical roof | R = 2540, h = 12.7; centre pushed down by displacement control through snap-through | Table 9a |

```{figure} ../../examples/33_geometric_nonlinearity/figures/geometric_nonlinearity.png
:width: 100%

**Figure V5.1.** Load-deflection paths of the five benchmarks against closed forms and
Sze et al. Drawn by `examples/33_geometric_nonlinearity`.
```

## Results

| Check | Result |
|---|---|
| Tangent against finite differences, every element | agrees to 1e-9 |
| Newton convergence near equilibrium | quadratic |
| Strip rolled into a ring, 8 curved Quad8 | tip back at the root, rotated by $2\pi$ to round-off |

Largest relative error over the reference points (for the roof, the load at each
reference deflection):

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

### Imperfections

A simply supported square plate (a = 1, h = 0.01, E = 70 GPa, ν = 0.3) under uniform
uniaxial compression, with a first-mode imperfection of 0.01 h from
{py:class}`~shell_fem.ModalImperfection`, against $w/w_0 = 1/(1 - P/P_{cr})$ with
$P_{cr}$ from linear buckling on the same mesh:

| Element and mesh | $P_{cr}$ / closed form | Worst error in $w/w_0$, P ≤ 0.8 $P_{cr}$ |
|---|---|---|
| Curved Quad8 8 × 8 | 0.989 | 0.18% |
| Quad4 12 × 12 | 1.008 | 1.1% |

At 0.1 h the plate stiffens as it bends (0.8 $P_{cr}$ gives 4.3 rather than 5 on Quad4),
which is the membrane stretching the amplification formula leaves out.

## Findings

- **The second-order membrane strains matter for quadratic elements.** Without them
  (`second_order=False`) the curved Quad8 reads the arc within each element as membrane
  strain: the slit plate is 5% stiff and the hemisphere 22–34% stiff on 8 × 8. Linear
  elements go without them by default: on Quad4 they lock.
- **Displacement control follows the roof through snap-through**, including the falling
  branch after the limit load (2226 here and in the reference).

## Limits

Loads are dead, so a pressure keeps its undeformed direction; follower pressure and
arc-length are not implemented. Strains are small within each element. Tri6 needs fine
meshes in nonlinear analyses. Multi-point constraints stay linear.

The tests: `tests/test_geometric_nonlinearity.py`, `tests/test_nonlinear_newton.py`,
`tests/test_imperfections.py`.
The example: `examples/33_geometric_nonlinearity`.
