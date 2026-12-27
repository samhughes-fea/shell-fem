# V5 · Geometric nonlinearity

## Scope

Checks the corotational formulation and Newton solver of
[R8](../r/R8_corotational.md): that the tangent is consistent, that large rigid
rotations are exact, and that load paths match the benchmark set of
{cite:t}`sze2004`, whose reference paths come from ABAQUS S4R on fine meshes.

## Method

- **Tangent.** The assembled tangent of every element is compared with central finite
  differences of the internal force at a deformed state.
- **Benchmarks.** Six problems in {py:mod}`shell_fem.verification.nonlinear_benchmarks`,
  each returning the whole load path and the relative error at each reference load.

| Problem | Model | Reference |
|---|---|---|
| Cantilever, end moment | strip L = 12, moment up to $2\pi EI/L$, which rolls it into a ring | closed form |
| Cantilever, end force | strip L = 10, dead tip force up to $PL^2/EI = 4$ | the elastica, and Sze et al. Table 2a |
| Slit annular plate | $R_i = 6$, $R_o = 10$, h = 0.03; line force lifting one slit edge | Table 4a |
| Pinched hemisphere | R = 10, h = 0.04, 18° hole; forces up to 400 | Table 5a |
| Hinged cylindrical roof | R = 2540, h = 12.7; centre pushed down by displacement control through snap-through | Table 9a |
| Thin hinged roof | the same at h = 6.35; point load traced by arc length through snap-through and snap-back | Table 9d |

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

### Arc length

The hinged roof at h = 6.35 (Sze et al. Table 9d, S4R 24 × 24) snaps through and then
back in the centre deflection, so neither load nor displacement control can follow it.
{py:func}`~shell_fem.verification.nonlinear_benchmarks.hinged_roof_arc_length` traces it
with {py:class}`~shell_fem.ArcLengthRunner` under a point load to a centre deflection of
40. The error is each reference point's distance from the computed path, with the load
divided by the first limit load (585.9) and the deflection by 38.45:

| Element and mesh | DOF | Steps | Newton iterations | Worst distance | First limit load (585.9) | Load minimum (−386.4) |
|---|---|---|---|---|---|---|
| Curved Quad8 8 × 8 | 1350 | 43 | 91 | 0.80% | 584.4 (−0.25%) | −384.7 |
| Quad4 16 × 16 | 1734 | 44 | 91 | 0.55% | 587.6 (+0.29%) | −385.9 |

Arc length also finds the 12.7 roof's limit load of the displacement-controlled run
(2226) within 1%, and on a perfect clamped column it reports a bifurcation (one negative
pivot, no turn in load) at the linear buckling load within 0.01%.

### Follower pressure

- **Tangent.** The load stiffness of every element type matches central differences of
  the follower force to 1e-10 of its largest entry; on the undeformed mesh the force is
  the dead pressure's load to round-off (all elements but the flat Quad8, which
  projects its surface onto a plane).
- **Ring under external pressure.** A thin ring (R = 1, h = 0.01, ν = 0; curved Quad8
  24 × 1) followed by arc length reports a bifurcation at 1.0002 × $3EI/R^3$, the
  hydrostatic closed form ({cite:t}`timoshenko1961`). Held in its undeformed direction
  the same pressure buckles at 1.09 × $3EI/R^3$, as linear buckling does. That is
  $\frac{36}{11}EI/R^3$, the dead value of a ring held at three points; with symmetry on a
  quarter ring it is $4EI/R^3$, while the follower value stays $3EI/R^3$ on both.
  [Example 47](../../examples/47_ring_pressure_buckling/) derives them, reproduces all three
  within 0.2% on six elements, and follows the buckled ring to contact at
  $5.24EI/R^3$ against 5.247 on the elastica.
- **Pressurised ring.** At 2% hoop strain the stretch matches the membrane closed form
  of each element's strain measure within 0.5%: Quad4 (linear corotational strain)
  $s - 1 = x/(1-x)$ follower and $x$ dead, with $x = pR/(Eh)$; curved Quad8 (its
  second-order membrane strains make a St Venant-Kirchhoff membrane) $s^2 = 1 + 2x$
  follower and $s(s^2-1)/2 = x$ dead. The 3% between the two elements is the strain
  measure, not an error: strains are small by assumption.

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

### Blade collapse

[Example 35](../../examples/35_blade_collapse/) takes the Example 29 blade under ULS (dead
nodal loads) past linear buckling (1.585) with {py:class}`~shell_fem.ArcLengthRunner`,
from a first-mode imperfection, on curved Quad8/Tri6 meshes:

| Mesh | DOF | Collapse at 0.5 t | CalculiX NLGEOM |
|---|---|---|---|
| Example 29 (`shell_mesh(h=0.2)`) | 54,132 | 1.487 | no collapse up to 1.600 |
| ladder k = 1 | 27,432 | 1.566 | |
| ladder k = 1.5 | 46,338 | 1.369 | last converged 1.431 (+4.5%) |
| ladder k = 2.25 | 81,192 | 1.309 | |
| web ladder w4 (webs 4 deep) | 58,290 | 1.305 | |
| web ladder w6 (webs 6 deep) | 75,198 | 1.281 | |
| web ladder w9 (webs 9 deep) | 103,626 | 1.280 | |
| extrapolated from the web ladder (GCI 0.12%) | | 1.278 | |

These runs are on geometry kernels before 0.9.18, whose meshes at the same h are finer. They
have not been repeated on 0.9.18.

The blade collapses by buckling of the shear webs at 1.1 to 1.6 m span. Tip deflections
agree with CalculiX within 2% up to 1.2 × ULS. The k ladder refines the whole blade
but leaves the webs 2, 3 and 4 elements deep, and its two finest meshes differ by 4.6%
(bug log [EX-001](../d/D6_bug_log.md#ex-001)). The web ladder refines the webs alone,
4, 6 and 9 elements deep with square elements through the collapse zone; its two finest
meshes differ by 0.1%, so the collapse load, 1.280 × ULS (0.81 of linear buckling), is
converged to well within 3%.

## Findings

- **The second-order membrane strains matter for quadratic elements.** Without them
  (`second_order=False`) the curved Quad8 reads the arc within each element as membrane
  strain: the slit plate is 5% stiff and the hemisphere 22–34% stiff on 8 × 8. Linear
  elements go without them by default: on Quad4 they lock.
- **Displacement control follows the roof through snap-through**, including the falling
  branch after the limit load (2226 here and in the reference).

## Limits

A pressure is dead unless `pressure="follower"`. Strains are small within each element. Tri6 needs fine
meshes in nonlinear analyses. Multi-point constraints stay linear.

The tests: `tests/test_geometric_nonlinearity.py`, `tests/test_nonlinear_newton.py`,
`tests/test_imperfections.py`, `tests/test_arc_length.py`, `tests/test_follower_pressure.py`.
The examples: `examples/33_geometric_nonlinearity`, `examples/35_blade_collapse`.
