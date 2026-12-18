# 39 · The curvature matrix

Every MITC element shell-fem shares with OpenSG, the discrete Kirchhoff facets (DKT,
DKQ) and the isogeometric Kirchhoff-Love and Reissner-Mindlin patches, on flat, singly curved and doubly curved shells. The
9-node MITC9 and the two patches are within 1.5% of the converged answer on every problem at R/t up to 1000, on regular
and distorted meshes; MITC4+ and MITC3+ hold the flat and doubly curved shells and
converge slowly on the thin pinched cylinder; the untied Tri6 locks in shear, and the
default tied Tri6 beside it does not.

## Repositories used

| Repository | Role | Version | What this example takes from it |
|---|---|---|---|
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | input | v0.8.0 | The isotropic and T300/5208 ply cards, the laminates and their ABD and transverse shear stiffness |
| [OpenSG](https://github.com/wenbinyugroup/OpenSG) (optional) | reference | 2.4.0 | Its MITC elements' stiffness on one flat element per MITC element (V10); skipped when not installed |

The shell geometry is analytic (a plate, a cylinder, a sphere and a hyperboloid), so the
geometry kernel is not used.

![Fine mesh, computed over converged, for every element and problem, R/t and mesh](figures/curvature_matrix.png)

## The model

`shell_fem.verification.curvature_matrix` runs each element on each problem of
`shell_fem.verification.shell_benchmarks`:

| Curvature | Problem | Reference |
|---|---|---|
| Flat | OpenSG's element on the same nodes and wall law | OpenSG 2.4.0 |
| Flat | simply supported square plate, uniform pressure | Navier series of the element's theory |
| Single | Scordelis-Lo roof; pinched cylinder | converged solution |
| Double, K > 0 | pinched hemisphere | converged solution |
| Double, K < 0 | hyperboloid with free and with clamped ends | converged solution (strain energy) |

Each runs at R/t = 10, 100 and 1000 (a/t for the plate), on a regular mesh and on one
whose interior nodes are moved by up to 0.3 of an element (for the patch, its
parametrisation is shifted instead), at n = 8, 16, 32 (linear elements, knot spans) or
4, 8, 16 (quadratic elements). The converged solution is that of the element's own
theory: a 48 × 48 curved Quad8 for Reissner-Mindlin, a degree 4 patch on 32 × 32 spans
for Kirchhoff-Love.

```python
from shell_fem.verification import curvature_matrix as cm

entry = cm.run_entry(cm.element("mitc4p"), "pinched_hemisphere", 1000.0, "distorted", "coarse")
entry.ratio                                      # 1.006
cm.covers(entries, "mitc9_9", "single")          # every fine-mesh run within 5%
cm.check_claims(entries)                         # [] when the data support cm.CLAIMS
```

`python curvature_matrix.py` runs all 648 cases (about 20 minutes on four cores) and
writes `results.json` and the figure; `--only KEY` reruns one element against the saved
references, `--replot` redraws the figure.

## Results

Worst fine-mesh ratio per curvature (medium mesh in brackets); "yes" when within 5%.
The thick pinched cylinder (R/t = 10) is left out for the Reissner-Mindlin elements:
its point-load deflection grows as log(1/h) and has no converged value.

| Element | Flat | Singly curved | Doubly curved |
|---|---|---|---|
| MITC4+ | yes: 1.000 (0.999) | no: 0.898 (0.678) | yes: 0.992 (0.972) |
| MITC3+ | yes: 0.997 (0.989) | no: 0.862 (0.650) | yes: 0.985 (0.953) |
| MITC9, 9 nodes | yes: 1.000 (1.000) | yes: 0.996 (0.885) | yes: 0.996 (0.988) |
| MITC9, 8 nodes | yes: 0.999 (0.928) | no: 0.950 (0.675) | yes: 0.986 (0.651) |
| Tri6, MITC6 tying | yes: 0.999 (0.988) | no: 0.846 (0.547) | yes: 0.992 (0.979) |
| Tri6, untied | no: 0.635 (0.256) | no: 0.181 (0.034) | no: 0.117 (0.008) |
| DKT | yes: 0.999 (0.998) | no: 0.864 (0.676) | yes: 0.991 (0.956) |
| DKQ | yes: 1.000 (1.001) | yes: 1.010 (0.864) | yes: 1.007 (1.007) |
| Isogeometric KL, p = 3 | yes: 1.000 (1.000) | yes: 0.986 (0.895) | yes: 1.000 (0.991) |
| Isogeometric RM, p = 3 | yes: 1.000 (1.000) | yes: 1.006 (0.965) | yes: 0.994 (0.994) |

Every MITC element equals OpenSG's on a flat element to 2e-16 to 7e-16. The full
tables, at each density, R/t and mesh, are on the docs site's
[V11](../../docs/v/V11_curvature_matrix.md) page, written from `results.json` at each
build.

What the numbers show:

- **MITC9 on 9 nodes is the Reissner-Mindlin element that holds every curvature**,
  including the thin pinched cylinder (0.998 at 16 × 16), where MITC4+ reads 0.90 at
  32 × 32 on the same number of nodes.
- **MITC4+ and MITC3+ are lock-free on doubly curved shells, distorted or not.** Their
  shortfall is the thin pinched cylinder and, for MITC3+, the membrane of the thin
  Scordelis-Lo roof (0.86): slow convergence, not locking that worsens with distortion.
- **MITC9 on 8 nodes locks on coarse thin meshes** (hemisphere 0.10 at 4 × 4) and
  recovers by 16 × 16; it is there for parity with OpenSG.
- **The untied Tri6 locks in shear**: 0.64 on the thin plate at 16 × 16. The default
  `tri6` (MITC6-type tying) does not: 0.999 there and 0.992 on the doubly curved
  shells, with 0.85 on the thin pinched cylinder.
- **The flat discrete Kirchhoff facets hold curved shells.** DKQ covers all three
  curvatures at 32 × 32 (1.006 on the thin pinched cylinder); DKT covers flat and
  doubly curved shells, and its constant-strain membrane leaves the thin roof at 0.87.
- **Both patches cover all three curvatures**, distorted parametrisation included. The
  Reissner-Mindlin patch is within 0.7% on every fine-mesh run, and on the thin pinched
  cylinder it converges faster than the Kirchhoff-Love patch (0.965 against 0.896 at
  16 × 16 spans, 0.85 against 0.63 at 8 × 8).
- **The theories part on thick shells**: at R/t = 10 Kirchhoff-Love's pinched cylinder
  is 21% stiffer than Reissner-Mindlin's, the hemisphere 7%, the plate 5%; by R/t = 1000
  they agree within 0.3%.

## Reading the figure

Each row is an element, each column a problem at one R/t, the regular mesh's three
columns before the distorted mesh's. The colour is the fine-mesh ratio on a log scale,
white at 1; bold numbers miss by more than 5%. Flat is on the left, then the two singly
curved and the three doubly curved problems.

## Limits

Coverage is at these densities and a 5% tolerance; an element that misses may converge
on a finer mesh. The references on the curved shells are fine meshes, within about 1%
of finer ones at R/t = 1000 (V3). All shells are isotropic; laminated walls are checked
element by element against OpenSG (V10). The patch's symmetry ties need the parameter
lines normal to symmetry edges, so its distortion keeps them so (V11, Limits).
