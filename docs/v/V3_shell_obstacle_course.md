# V3 · The shell obstacle course and locking

## Scope

Checks every shell element of [R2](../r/R2_flat_shells.md),
[R3](../r/R3_curved_shells.md), [R4](../r/R4_discrete_kirchhoff.md) and
[R5](../r/R5_isogeometric.md) on the standard problems for curved shells: the
Scordelis-Lo roof and the twisted beam of {cite:t}`macneal1985`, and the pinched
cylinder and pinched hemisphere of {cite:t}`belytschko1985`. Each has a published
answer. Together they test membrane and bending behaviour, curved and warped geometry,
and locking. New elements are held to this course before they merge.

## Method

Each problem is a function `problem(element, n, **element_options)` in
{py:mod}`shell_fem.verification.shell_benchmarks` that returns the computed value, the
reference and their ratio, run on n × n meshes with n = 4, 8, 16 and 32.

| Problem | What it tests | Reference |
|---|---|---|
| Scordelis-Lo roof | membrane-dominated curved shell; R = 25, L = 50, t = 0.25, self-weight | vertical deflection at mid free edge 0.3024 |
| Pinched cylinder | inextensional bending, membrane locking; R/t = 100, rigid diaphragms | deflection under the load 1.8248e-5 |
| Pinched hemisphere | inextensional bending, large rigid rotations, double curvature; R/t = 250, 18° hole | radial deflection 0.094 |
| Twisted beam | warped elements; strip twisted 90° root to tip, tip load in and out of plane | 5.424e-3 and 1.754e-3 |

The locking test, `locking_sweep`, runs the three curved problems at R/t = 10, 100 and
1000 on an 8 × 8 mesh and divides each result by a 48 × 48 curved Quad8 at the same
thickness. An element that does not lock stays near 1 across the sweep.

```{figure} ../../examples/27_shell_obstacle_course/figures/shell_obstacle_course.png
:width: 100%

**Figure V3.1.** Computed over reference against degrees of freedom for every element
and problem, and the twisted beam with flat elements. Drawn by
`examples/27_shell_obstacle_course`.
```

## Results

Computed over reference at n = 16 (Reissner-Mindlin elements with FSDT; DKT and DKQ
with CLPT; the isogeometric patch at degree 3 on n × n spans):

| Element | Scordelis-Lo | Pinched cylinder | Pinched hemisphere | Twisted beam, in-plane | Twisted beam, out-of-plane |
|---|---|---|---|---|---|
| Curved Quad8 (`quad8_curved`, default) | 0.999 | 1.003 | 0.997 | 0.998 | 0.999 |
| Tri6 with MITC6 tying (`tri6`) | 0.995 | 0.991 | 0.992 | 0.998 | 0.999 |
| Curved MITC4 (`quad4_curved`) | 1.006 | 0.933 | 0.992 | 0.997 | 0.993 |
| Quad4 (flat MITC4) | 1.007 | 0.932 | 0.991 | 1.313 | 1.264 |
| Quad8 (flat) | 1.002 | 1.001 | 0.965 | 2.391 | 2.241 |
| Tri3 (flat MITC3) | 0.826 | 0.813 | 0.839 | 1.066 | 0.927 |
| DKQ (`quad4_dkq`) | 1.005 | 1.018 | 0.995 | 1.311 | 1.267 |
| DKT (`tri3_dkt`) | 0.862 | 0.97 | 0.987 | 0.984 | 0.859 |
| Isogeometric KL patch, p = 3 | 0.994 | 0.988 | 0.995 | 0.994 | 0.989 |

The locking sweep, computed over converged on 8 × 8 at R/t = 10 / 100 / 1000:

| Element | Scordelis-Lo | Pinched cylinder | Pinched hemisphere |
|---|---|---|---|
| Curved Quad8 | 1.000 / 1.004 / 0.975 | 0.923 / 0.966 / 0.805 | 0.992 / 0.999 / 0.963 |
| Tri6 (MITC6) | 0.997 / 0.979 / 0.850 | 0.908 / 0.914 / 0.628 | 0.985 / 0.985 / 0.980 |
| Curved MITC4 | 0.981 / 1.052 / 1.234 | 0.856 / 0.747 / 0.383 | 0.968 / 0.994 / 0.999 |
| Quad4 | 0.989 / 1.047 / 1.228 | 0.865 / 0.744 / 0.382 | 0.980 / 0.986 / 0.991 |
| Quad8 (flat) | 1.012 / 1.014 / 1.127 | 0.937 / 0.922 / 0.614 | 1.100 / 0.930 / 0.144 |
| Tri3 | 0.784 / 0.461 / 0.068 | 0.792 / 0.477 / 0.045 | 0.935 / 0.728 / 0.033 |
| DKQ | 0.973 / 1.049 / 1.293 | 0.806 / 0.948 / 0.626 | 0.927 / 1.000 / 1.019 |
| DKT | 0.779 / 0.697 / 0.758 | 0.779 / 0.851 / 0.460 | 0.913 / 0.987 / 1.004 |
| Isogeometric, p = 3, projected membrane | 0.991 / 0.995 / 0.998 | 0.782 / 0.924 / 0.636 | 0.931 / 0.993 / 0.980 |
| Isogeometric, p = 3, `membrane="standard"` | — / — / 0.585 | — / — / 0.122 | — / — / 0.723 |

A mesh along the lines of curvature, as every mesh above is, has flat quads on these
surfaces (the four nodes of each quad lie in one plane), so it never tests an element
on warped quads. `distortion=0.3` moves the interior nodes off the grid lines, by up to
0.3 of an element, and keeps the edges, the load points and the centre in place. The
sweep then reads, on 8 × 8 against the same undistorted curved Quad8 reference,
R/t = 10 / 100 / 1000, with the two hyperboloids of {cite:t}`ko2017`
($x^2 + z^2 = 1 + y^2$, pressure $p_0 \cos 2\theta$, R = 1 at the waist; clamped ends
membrane-dominated, free ends bending-dominated):

| Element | Mesh | Scordelis-Lo | Pinched hemisphere | Hyperboloid, clamped | Hyperboloid, free |
|---|---|---|---|---|---|
| Curved MITC4, bilinear membrane | regular | 0.932 / 0.947 / 1.004 | 0.966 / 0.990 / 0.998 | 0.981 / 0.951 / 0.919 | 0.985 / 1.011 / 1.009 |
| MITC4+ (`quad4_mitc4p`) | regular | the same | the same | the same | the same |
| Curved MITC4 (`quad4_curved`, incompatible modes) | distorted | 0.964 / 1.034 / 1.265 | 0.968 / 0.995 / 0.688 | 0.977 / 0.954 / 0.933 | 0.981 / 0.999 / 0.868 |
| Curved MITC4, bilinear membrane | distorted | 0.917 / 0.940 / 1.088 | 0.965 / 0.991 / 0.677 | 0.974 / 0.941 / 0.908 | 0.975 / 0.998 / 0.858 |
| MITC4+ (`quad4_mitc4p`) | distorted | 0.917 / 0.938 / 1.115 | 0.965 / 0.998 / 1.006 | 0.976 / 0.942 / 0.909 | 0.974 / 0.999 / 0.996 |
| Tri3 (flat MITC3) | regular | 0.784 / 0.461 / 0.068 | 0.935 / 0.728 / 0.033 | 0.957 / 0.890 / 0.827 | 0.971 / 0.720 / 0.027 |
| MITC3+ (`tri3_mitc3p`) | regular | 0.788 / 0.695 / 0.688 | 0.953 / 0.984 / 0.995 | 0.954 / 0.918 / 0.871 | 0.959 / 0.990 / 0.983 |
| Tri3 (flat MITC3) | distorted | 0.762 / 0.461 / 0.071 | 0.934 / 0.721 / 0.033 | 0.956 / 0.880 / 0.813 | 0.959 / 0.637 / 0.019 |
| MITC3+ (`tri3_mitc3p`) | distorted | 0.766 / 0.686 / 0.837 | 0.953 / 0.991 / 0.999 | 0.953 / 0.914 / 0.865 | 0.944 / 0.972 / 0.961 |
| Tri6 (MITC6) | distorted | 0.994 / 0.959 / 0.763 | 0.987 / 0.985 / 0.979 | 0.999 / 0.996 / 0.982 | 0.999 / 0.998 / 0.989 |

(The triangle meshes split each cell of the 8 × 8 grid along its diagonal.)

The quadratic quads on 4 × 4 (the nodes of an 8 × 8 linear mesh), same references:

| Element | Mesh | Scordelis-Lo | Pinched hemisphere | Hyperboloid, clamped | Hyperboloid, free |
|---|---|---|---|---|---|
| Curved Quad8 (selective) | regular | 1.002 / 0.990 / 0.738 | 0.989 / 0.955 / 0.339 | 1.000 / 0.998 / 0.978 | 1.000 / 0.993 / 0.532 |
| `quad8_mitc9` | regular | 0.993 / 0.833 / 0.359 | 0.972 / 0.854 / 0.100 | 0.999 / 0.997 / 0.959 | 0.999 / 0.960 / 0.226 |
| `quad9_mitc9` | regular | 0.994 / 0.961 / 0.924 | 0.976 / 0.987 / 0.996 | 0.999 / 0.999 / 0.981 | 0.999 / 0.999 / 0.981 |
| Curved Quad8 (selective) | distorted | 0.996 / 0.903 / 0.724 | 0.999 / 0.764 / 0.053 | 0.993 / 0.978 / 0.952 | 0.993 / 0.770 / 0.071 |
| `quad8_mitc9` | distorted | 0.959 / 0.732 / 0.356 | 0.972 / 0.545 / 0.016 | 0.991 / 0.969 / 0.912 | 0.988 / 0.655 / 0.034 |
| `quad9_mitc9` | distorted | 0.968 / 0.899 / 1.600 | 0.985 / 0.987 / 0.749 | 0.994 / 0.985 / 0.967 | 0.996 / 0.964 / 0.573 |

At R/t = 1000 on distorted meshes of 4, 8 and 16: `quad9_mitc9` reads 1.60, 0.948, 0.998
(Scordelis-Lo), 0.749, 0.989, 0.996 (hemisphere) and 0.573, 0.991, 1.000 (free
hyperboloid); the curved Quad8 0.724, 0.944, 1.002; 0.053, 0.902, 0.998; 0.071, 0.913,
1.000.

```{figure} ../../examples/27_shell_obstacle_course/figures/locking_sweep.png
:width: 100%

**Figure V3.2.** Computed over converged against R/t for every element.
```

## Findings

- **The curved Quad8 and Tri6 pass every problem.** Both are within 1% at n = 16. On
  the pinched cylinder both settle about 1% above 1.8248e-5, the commonly quoted
  shallow-shell value; deep-shell analyses converge slightly higher.
- **Tri6 no longer locks.** With the MITC6-type membrane tying of
  {cite:t}`lee2004` ([R3](../r/R3_curved_shells.md)) the thin hemisphere goes from 0.05
  to 0.98 and the thin roof from 0.30 to 0.85. The displacement-based membrane is still
  available as `membrane="standard"` and locks as before.
- **Warped flat elements need the warping correction and drilling stiffness.** Without
  the rigid offset of each projected node, a warped Quad4 failed the rigid-body test by
  1e-2 and the twisted beam was 40–55% stiff. With it (the default), the rigid-body
  residual is 1e-17. The soft default drilling penalty then leaves the flat elements
  26–31% (Quad4) and over twice (Quad8) too flexible on the twisted beam;
  `drilling_factor=0.1` brings both within 1.5%, or use a curved element.
- **The thin pinched cylinder is hard for every element on 8 × 8.** Its deflection is a
  local bending pattern under the load that a coarse mesh cannot resolve at R/t = 1000,
  so part of the drop is resolution, not locking: the curved MITC4 reaches 0.92 at
  32 × 32, and the isogeometric patch 1.00 at 32 spans.
- **The Kirchhoff-Love elements do not lock** on the thin hemisphere (DKT 1.00, DKQ
  1.02, IGA 0.98). At R/t = 10 they read 7–9% stiff because they leave out the
  transverse shear of a thick shell; that is the theory, not the element.
- **The isogeometric roof converges to 0.994**, which is the Kirchhoff-Love answer
  0.3006 {cite:p}`kiendl2009` over the Reissner-Mindlin 0.3024 the course quotes.
  Without the B-bar projection of [R5](../r/R5_isogeometric.md) the patch locks at
  R/t = 1000.

- **MITC4+ removes the membrane locking of warped quads.** On the distorted 8 × 8 mesh
  at R/t = 1000 the bending-dominated shells lock with the bilinear membrane
  (hemisphere 0.68, free hyperboloid 0.86) and not with MITC4+ (1.01, 1.00), as
  {cite:t}`ko2017` report. On the regular meshes, whose quads are flat, the two are
  the same element. The membrane-dominated clamped hyperboloid reads 0.91–0.93 for
  every Quad4 at R/t = 1000 on 8 × 8: its boundary layer at the clamp is narrower
  than an element, a resolution limit rather than locking. `tests/test_mitc4_plus.py`
  checks the free hyperboloid.
- **MITC3+ makes the linear triangle usable on thin shells.** The bubble and its tied
  shear lift the thin bending-dominated shells from collapse (MITC3: hemisphere 0.03,
  free hyperboloid 0.02 at R/t = 1000) to within 1–4% on regular and distorted meshes.
  The membrane-dominated Scordelis-Lo roof stays at 0.69–0.84 on 8 × 8: its membrane is
  the constant-strain triangle's, which converges slowly whatever the bending, as
  {cite:t}`lee2014` also show. `tests/test_mitc3_plus.py` checks the hemisphere.
- **The 9-node MITC9 is the strongest quadratic quad on thin curved shells.** On a
  regular 4 × 4 at R/t = 1000 it holds the hemisphere at 0.996 and the free
  hyperboloid at 0.981, where the selective curved Quad8 reads 0.34 and 0.53. A
  distorted 4 × 4 (interior nodes moved by 0.3 of an element on a mesh this coarse) is
  too much for any of them, but MITC9 recovers fastest: within 1% at 8 × 8 on the
  hemisphere and the hyperboloid, against 9–10% for the curved Quad8.
  `tests/test_mitc9.py` checks the hyperboloid.
- **MITC9 tying on the 8-node quad is weak.** Without the centre node, the tied fields
  of (R3.2a) over-constrain the serendipity quad, and `quad8_mitc9` locks more than
  the selective curved Quad8 (hemisphere 0.10 against 0.34). It is kept for parity with
  OpenSG's 8-node MITC9; use `quad9_mitc9` or `quad8_curved`.

## Limits

The published references are Reissner-Mindlin or shallow-shell values, so a converged
Kirchhoff-Love element settles 0.5% below them on the roof, and every element about 1%
above on the pinched cylinder. Tri3 and the flat Quad8 are kept for comparison and
local detail; they are not recommended on curved thin shells
([U8](../u/U8_choosing_an_element.md)).

The test: `tests/test_shell_benchmarks.py`, `tests/test_shell_locking.py`,
`tests/test_clpt_curved_shells.py`, `tests/test_isogeometric_kirchhoff_love.py`. The
example: `examples/27_shell_obstacle_course`.
