# V11 · The curvature matrix

## Scope

Shows each element of OpenSG's MITC family, as shell-fem builds it on the curved
director base of [R3](../r/R3_curved_shells.md), and the isogeometric Kirchhoff-Love
and Reissner-Mindlin patches of [R5](../r/R5_isogeometric.md), at three levels of curvature: flat, singly
curved and doubly curved (positive and negative Gaussian curvature). Every element runs
the same problems at R/t = 10, 100 and 1000, on regular and distorted meshes, at three
mesh densities. OpenSG's elements are flat ([V10](V10_opensg_elements.md)); this page
is the evidence for what shell-fem adds on top of that parity.

| Element | Name | Theory |
|---|---|---|
| MITC4+ {cite:p}`ko2017` | `quad4_mitc4p` | Reissner-Mindlin |
| MITC3+ {cite:p}`lee2014` | `tri3_mitc3p` | Reissner-Mindlin |
| MITC9 on 9 nodes {cite:p}`bucalem1993` | `quad9_mitc9` | Reissner-Mindlin |
| MITC9 on 8 nodes | `quad8_mitc9` | Reissner-Mindlin |
| Tri6 with MITC6-type tying (the default, not an OpenSG element) | `tri6` | Reissner-Mindlin |
| Untied Tri6 | `tri6`, `tying="none"` | Reissner-Mindlin |
| DKT {cite:p}`batoz1980`, a flat facet | `tri3_dkt` | Kirchhoff-Love |
| DKQ {cite:p}`batoz1982`, a flat facet | `quad4_dkq` | Kirchhoff-Love |
| Isogeometric Kirchhoff-Love patch, p = 3 {cite:p}`kiendl2009` | `KirchhoffLovePatch` (`"iga3"`) | Kirchhoff-Love |
| Isogeometric Reissner-Mindlin patch, p = 3 {cite:p}`benson2010` | `ReissnerMindlinPatch` (`"iga3_rm"`) | Reissner-Mindlin |

## Method

{py:mod}`shell_fem.verification.curvature_matrix` runs the problems of
{py:mod}`shell_fem.verification.shell_benchmarks`:

| Curvature | Problem | What it tests | Reference |
|---|---|---|---|
| Flat | OpenSG's element on the same nodes and wall law | strain operators, tying, integration | OpenSG 2.4.0 ([V10](V10_opensg_elements.md)) |
| Flat | simply supported square plate, uniform pressure, centre deflection | bending and transverse shear, shear locking | Navier series of the element's own theory, exact at every a/t |
| Single | Scordelis-Lo roof {cite:p}`macneal1985` | membrane-dominated | converged solution |
| Single | pinched cylinder {cite:p}`belytschko1985` | inextensional bending, membrane locking | converged solution |
| Double, K > 0 | pinched hemisphere {cite:p}`macneal1985` | inextensional bending, rigid rotations | converged solution |
| Double, K < 0 | hyperboloid, free ends {cite:p}`lee2004` | bending-dominated | converged solution (strain energy) |
| Double, K < 0 | hyperboloid, clamped ends {cite:p}`lee2004` | membrane-dominated | converged solution (strain energy) |

- **Slenderness.** R/t = 10, 100 and 1000 (a/t for the plate), by the thickness alone.
- **Meshes.** Regular meshes follow the lines of curvature, so on these surfaces every
  quad is flat. Distorted meshes move each interior node by up to 0.3 of an element
  (`distortion=0.3`), which warps the quads. The isogeometric patch has no nodes to
  move: its parametrisation is shifted the same way instead, so its knot spans no
  longer follow the lines of curvature while the geometry stays exact.
- **Densities.** n = 8, 16 and 32 elements (or knot spans) along each edge for the
  linear elements and the patch, 4, 8 and 16 for the quadratic elements, so each
  density has about the same number of nodes for every element.
- **The reference is the converged solution of the element's own theory.** The two
  theories part on thick shells (table below), so a Kirchhoff-Love element held to a
  Reissner-Mindlin answer would read as an error that is not the element's. The
  Reissner-Mindlin elements are divided by a 48 × 48 curved Quad8, as in the V3
  locking sweep; the patch by a degree 4 patch on 32 × 32 spans.
- **Coverage.** An element covers a curvature when every fine-mesh run of that
  curvature, at each R/t and on both meshes, is within 5% of its reference.
  `CLAIMS` in the module states what each element covers; the docs build fails if the
  saved results contradict it, either way.
- **Left out.** The thick pinched cylinder (R/t = 10) has no converged
  Reissner-Mindlin answer: under a point load the deflection grows as $\log(1/h)$
  (the 48 × 48 reference rises 3% for each halving of the mesh, 1.2% from 48 to 64).
  Its runs are shown with a † and do not count for the Reissner-Mindlin elements.

```{figure} ../../examples/39_curvature_matrix/figures/curvature_matrix.png
:width: 100%

**Figure V11.1.** Fine mesh, computed over converged, for every element (rows) and
problem, R/t and mesh (columns). Bold cells miss by more than 5%. Drawn by
`examples/39_curvature_matrix`.
```

## Results

What each element covers, with its worst ratio on the fine mesh and, in brackets, on
the medium mesh, and its difference from OpenSG's element on one flat element
($\|K_{sf} - K_{osg}\| / \|K_{osg}\|$, [V10](V10_opensg_elements.md)):

```{include} measured/V11_summary.md
```

Computed over converged at R/t = 10 / 100 / 1000, fine mesh (bold: off by more than 5%):

```{include} measured/V11_fine.md
```

The same on the medium mesh:

```{include} measured/V11_medium.md
```

And on the coarse mesh:

```{include} measured/V11_coarse.md
```

How far the two theories' converged answers are apart, R/t = 10 / 100 / 1000:

```{include} measured/V11_theory_gap.md
```

## Findings

- **On flat elements every MITC element is OpenSG's**, to round-off, and every element
  but the untied Tri6 reaches the Navier plate within 0.3% on its fine mesh at every
  a/t, regular or distorted.
- **The 9-node MITC9 and the two isogeometric patches cover all three curvatures.** All
  three are within 1.5% on every fine mesh and every R/t, distorted or not; the
  Reissner-Mindlin patch, with its projected shear and membrane strains, within 0.7%. MITC9 is the only
  Reissner-Mindlin element to hold the thin pinched cylinder (0.998 at 16 × 16 against
  0.90 for MITC4+ at the same number of nodes).
- **MITC4+ and MITC3+ cover flat and doubly curved shells; on singly curved ones they
  converge, but slowly at R/t = 1000.** On the thin pinched cylinder MITC4+ reads 0.90
  and MITC3+ 0.87 at 32 × 32, and MITC3+ 0.86 on the thin Scordelis-Lo roof, where its
  constant-strain membrane converges slowly {cite:p}`lee2014`. On the cylinder this
  is resolution of the load, not locking, and a mesh graded toward the load reaches
  0.98 at 32 × 32 ([below](#thin-shell-convergence)). Both are lock-free on
  the hemisphere and the hyperboloids, regular and distorted (0.985 or better at 32 ×
  32). Distortion changes them by less than 1% anywhere, which is what the MITC4+
  membrane tying and the MITC3+ bubble are for.
- **MITC9 on 8 nodes covers flat and doubly curved shells only on the fine mesh.** It
  locks on coarse thin meshes (hemisphere 0.10 regular, 0.016 distorted at 4 × 4,
  R/t = 1000) and recovers to within 1.5% at 16 × 16; the thin pinched cylinder stays
  at 0.95. It is kept for parity with OpenSG; prefer the 9-node quad.
- **The untied Tri6 covers nothing past a/t = 100.** Without tying, its transverse
  shear locks: the thin plate reads 0.64 and the thin hemisphere 0.12 at 16 × 16. It is
  OpenSG's element and is right on its own terms (equal to OpenSG to round-off); for
  analysis, use `tri6` with its default MITC6-type tying, and `ModelChecker` warns of
  the untied element on a shell thinner than span/100 (`untied_shear_locking`).
- **The tied Tri6, on the same meshes, covers flat and doubly curved shells.** It is
  within 0.1% on the thin plate and 0.8% on the thin hemisphere and hyperboloids at
  16 × 16, where the untied element reads 0.64 and 0.12. On the thin pinched cylinder
  it reads 0.85, the slow convergence of [the section below](#thin-shell-convergence);
  the thin roof is within 1.8%.
- **The discrete Kirchhoff facets hold curved shells: DKQ all three curvatures, DKT
  flat and doubly curved.** Both are flat elements with no curvature terms
  ([R4](../r/R4_discrete_kirchhoff.md)), against the Kirchhoff-Love converged solution.
  At 32 × 32 DKQ is within 1% on every problem at every R/t, regular and distorted,
  and reads 1.006 on the thin pinched cylinder, where MITC4+ on the same nodes reads
  0.90: its rotations are quadratic along the edges. DKT is within 1% on the plate,
  the hemisphere and the hyperboloids and reads 0.958 on the thin pinched cylinder,
  but its constant-strain membrane leaves the thin Scordelis-Lo roof at 0.87, as
  MITC3+'s does (0.86). On coarse thin meshes DKQ overshoots the roof (1.29 at 8 × 8,
  R/t = 1000, 1.04 at 16 × 16), so a coarse DKQ answer there is not a lower bound.
- **The isogeometric patches are insensitive to a distorted parametrisation** once the
  symmetry edges are respected (below): fine-mesh ratios within 1.5% on every problem.
  Their weak point is the thin pinched cylinder on 8 × 8 spans: 0.63 for the
  Kirchhoff-Love patch, as in V3, and 0.85 for the Reissner-Mindlin patch, which reads
  0.965 at 16 × 16 where the Kirchhoff-Love patch reads 0.896.
- **The theories part on thick shells under concentrated loads.** At R/t = 10 the
  Kirchhoff-Love pinched cylinder is 21% stiffer than Reissner-Mindlin and the
  hemisphere 7%; the plate at a/t = 10 is 5% stiffer. By R/t = 1000 they agree within
  0.3%.

(thin-shell-convergence)=
## Thin-shell convergence

Why MITC4+ and MITC3+ are short on the pinched cylinder at R/t = 1000, from
`shell_fem.verification.thin_shell_convergence`.

**They converge; they do not lock.** Computed over the converged deflection (curved
Quad8 on 96 × 96, which the 9-node MITC9 on 64 × 64 matches within 0.1%; the matrix
above divides by the 48 × 48 value, 0.9% lower, hence its 0.90 for the 0.893 here), on
uniform meshes:

| n × n | 8 | 16 | 32 | 64 | 128 | Observed order between rungs |
|---|---|---|---|---|---|---|
| `quad4_mitc4p` | 0.366 | 0.693 | 0.893 | 0.971 | 0.993 | 1.0, 1.5, 1.9, 2.1 |
| `tri3_mitc3p` | 0.338 | 0.676 | 0.868 | 0.954 | 0.986 | 1.0, 1.3, 1.5, 1.7 |
| `quad4_mitc4p`, distorted | | | 0.890 | 0.970 | | |
| `tri3_mitc3p`, distorted | | | 0.862 | 0.953 | | |
| `quad9_mitc9` | | 0.989 | 0.998 | 1.001 | | |

An element that locks stalls as the mesh is refined; these gain order with every rung
and reach the second order of a linear element by 64 × 64. Distortion changes them by
less than 1%. The load makes a dimple about √(Rt) = 9.5 wide, and the element of a
uniform 32 × 32 mesh is 14.7 wide: the bilinear rotations of these elements have less
than one element across the bending they must carry.

**A mesh graded toward the load reaches the gate.** `pinched_cylinder(grading=β)`
puts mesh line k of n at 1 − (1 − k/n)^β of the arc and of the axis:

| n × n, R/t = 1000 | 8 | 16 | 32 | Observed order |
|---|---|---|---|---|
| `quad4_mitc4p`, β = 1.5 | | 0.889 | 0.973 | |
| `quad4_mitc4p`, β = 2 | 0.706 | 0.928 | 0.984 | 2.0, 2.1 |
| `tri3_mitc3p`, β = 1.5 | | 0.858 | 0.962 | |
| `tri3_mitc3p`, β = 2 | 0.668 | 0.903 | 0.976 | 1.8, 2.0 |
| `quad4_curved`, β = 2 | 0.720 | 0.933 | 0.985 | 2.1, 2.1 |

With β = 2 both elements are past 0.95 at 32 × 32 and converge at second order from
the coarsest mesh. β = 3 makes the elements at the far corner so long that the
stiffness matrix is singular to working precision; 1.5 to 2 is the useful range.

**The elements reproduce the published values.** {cite:t}`ko2017benchmarks` print
the same problems at R/t = 100 (their N; the roof here is meshed whole, so n = 2N):

| Problem, published element | shell-fem element | N = 4 | 8 | 16 | 32 |
|---|---|---|---|---|---|
| Cylinder, MITC4+ | `quad4_curved` | 0.392 (0.390) | 0.757 (0.755) | 0.933 (0.931) | 0.990 (0.988) |
| Cylinder, MITC4 | `quad4_curved`, `membrane="standard"` | 0.376 (0.379) | 0.747 (0.747) | 0.930 (0.929) | 0.989 (0.987) |
| Cylinder, MITC3+ | `tri3_mitc3p` | 0.361 (0.407) | 0.705 (0.768) | 0.892 (0.931) | 0.971 (0.985) |
| Roof, MITC4+ | `quad4_curved` | 1.051 (1.048) | 1.006 (1.005) | 0.998 (0.997) | 0.997 (0.996) |
| Roof, MITC4 | `quad4_curved`, `membrane="standard"` | 0.946 (0.943) | 0.974 (0.973) | 0.989 (0.989) | 0.994 (0.994) |
| Roof, MITC3+ | `tri3_mitc3p` | 0.694 (0.670) | 0.863 (0.858) | 0.957 (0.955) | 0.986 (0.985) |

Published values in brackets. Three things follow.

- The published MITC4+ is two improvements: the tying against membrane locking on
  warped elements {cite:p}`ko2017` and a better in-plane membrane
  {cite:p}`ko2017membrane`. `quad4_mitc4p` is the first alone, as OpenSG's element is
  ([V10](V10_opensg_elements.md)), and is the bilinear membrane on a flat quad. The
  structured meshes of both problems have flat quads, so on them `quad4_mitc4p` reads
  as the published MITC4 (roof 0.946 at N = 4) and the published MITC4+ is matched
  within 0.3% by `quad4_curved` with its default incompatible membrane.
- The quads are within 0.3% of the published values on both problems, so the slow
  convergence on the thin cylinder is the published behaviour of these elements on a
  uniform mesh.
- `tri3_mitc3p` matches on the roof from N = 8 but is 1 to 6% below the published
  MITC3+ on the cylinder (4.6% at N = 4, 1.4% at N = 32, 0.3% at N = 64). It converges
  to the same limit. The element is the published one: a stand-alone 3D continuum
  MITC3+ written from the papers (`shell_fem.verification.mitc3_plus_continuum`) has
  the published single-element eigenvalues, reproduces the published plate tables
  within 0.3% on diagonals alternating row by row, and reads the same as `tri3_mitc3p`
  on the cylinder, 0.35 to 0.38 at N = 4 on every split of the cells tried. The
  published cylinder column is out of reach of the published element
  ([SO-001](../d/D6_bug_log.md#so-001), not a defect).

**What to do.** On a thin singly curved shell under a concentrated load, grade the
mesh toward the load or use `quad9_mitc9` or an isogeometric patch. No change to
MITC4+ or MITC3+ is called for by this problem.

## Limits

The coverage is at the fine densities above and a 5% tolerance: an element that
"does not cover" a curvature may converge there on a finer mesh (MITC4+ on the thin
pinched cylinder does). The converged references are fine meshes, not closed forms,
except on the plate; at R/t = 1000 the 48 × 48 curved Quad8 is within about 1% of
finer meshes (V3). All shells are isotropic single plies with FSDT (or Kirchhoff-Love)
sections; laminated walls are checked element by element against OpenSG
([V10](V10_opensg_elements.md)).

The Kirchhoff-Love patch's symmetry condition ties the second row of control points to the first,
which holds the slope along the parameter line that crosses the edge. That line must
be normal to the symmetry plane. The patch's distortion is therefore shaped to leave
the parameter lines normal at the edges (`_distort_square`); the finite element
meshes' own shift, which tilts them, made the patch read up to 3% low on the fine mesh (6% on
the coarse one) at every R/t on the pinched problems before this was found. The
Reissner-Mindlin patch holds a symmetry plane through its rotations on the edge itself
and has no such condition; it runs the same parametrisation.

## In CI

| Check | Tolerance in the test |
|---|---|
| Navier plate (FSDT and CLPT), and FSDT → CLPT as the plate thins | 1e-5 relative (`tests/test_curvature_matrix.py`) |
| MITC4+, MITC9 (9 nodes) and the patch on the plate at a/t = 10 and 1000, regular and distorted | 1% |
| The untied Tri6 locks on the thin plate, the tied Tri6 does not | below 0.5; within 2% |
| The patch's hyperboloid converges and is the same on a distorted parametrisation | 1% |
| The coverage logic, and the saved results support `CLAIMS` | exact |
| MITC4+ on the thin pinched cylinder: 0.366, 0.693, 0.893 with rising order; graded 16 × 16 past 0.9 for MITC4+ and 0.88 for MITC3+ (`tests/test_thin_shell_convergence.py`) | 0.005; bounds |
| The counterparts of the published MITC4+, MITC4 and MITC3+ at N = 4 and 8 | 1% (quads), 3% (MITC3+ roof), 7% (MITC3+ cylinder, SO-001) |
| `tri3_mitc3p` and the stand-alone continuum MITC3+ have the published single-element eigenvalues; the continuum element reproduces the published plate tables; neither reaches the published cylinder at N = 4 (`tests/test_mitc3_plus_published.py`) | 1e-4; 0.3%; below 0.95 of it |
| Three saved runs reproduce | 1e-8 relative |
| Each MITC element equals OpenSG on a flat element | 1e-12 (`tests/test_opensg_elements.py`, `external`) |

The tables on this page are written from `examples/39_curvature_matrix/results.json` at
each docs build (`docs/_ext/example_results.py`); a coverage claim the data contradict
fails the build. The example runs the whole matrix (648 runs, about 20 minutes on four
cores).
