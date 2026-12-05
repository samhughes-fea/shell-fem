# 34 · The blade as joined isogeometric patches

The blade of [Example 29](../29_full_blade_loading/) as eight isogeometric
Kirchhoff-Love patches, one per partition the geometry kernel cuts it into, against the
same blade on the kernel's curved Quad8/Tri6 mesh.

![Spar-box flapwise and edgewise deflection and twist along the span, two spline models as lines against the curved Quad8/Tri6 mesh as circles, and the root section's eight patches with their seams](figures/isogeometric_blade.png)

## The model

| Item | Value |
|---|---|
| Blade | Example 29: 10 m, NACA 0030 to 0015, chord 1.0 m to 0.4 m, twist 10° to 0, box spar (carbon caps on the skin, two glass webs); the tip is open |
| Splines | `KernelBladeShell`: one degree-3 `KirchhoffLovePatch` per kernel partition (four skin runs, two caps, two webs) on the kernel's `PartitionPatch` surface, sampled at 21 stations |
| Seams | 10, found by geometry: six round the skin loop (the trailing edge is a kink) and four where the webs meet the skin |
| Reference | The kernel's curved second-order mesh at h = 0.2 m, `quad8_curved` and `tri6`, FSDT: 53,760 DOFs |
| Support | Root clamped |
| Loads | 1 kPa on the skin: flap (+y), edge (+x), and torsion q (−y, x) / 0.3 m |

```bash
python examples/34_isogeometric_blade/isogeometric_blade.py
```

It takes about a minute and a half, most of it the Quad8 model.

## How the patches are joined

The patches share the span parameter, so every seam carries the same spline along it.
The control points on a seam are merged: the displacement is continuous exactly. A
Kirchhoff-Love patch has no rotations, so the angle between two patches is held by a
penalty on the difference of their rotations about the seam, φ = −(a₃·u,α)(a^α·m) with
m = τ × a₃ (Herrema et al. 2019). φ is the rigid rotation about τ for either orientation
of a₃, so the smooth skin seams, the sharp trailing edge and the web junctions (three
patches on one line) are all treated alike. The penalty is `alpha * D / h` with
`alpha = 1e3`; the twist moves by 0.1% between `alpha = 1e2` and `1e4`.

A cap is its own partition: its laminate is the cap stacked on the skin with the
kernel's eccentricity, its normal out of the section like the skin's.

## Results

| Model | DOFs | Flap v (mm) | Edge u (mm) | Twist (°) |
|---|---|---|---|---|
| Quad8/Tri6 curved, h = 0.2 m | 53,760 | 176.90 | 110.56 | 0.451 |
| Splines, 10 spans along, 0.2 m across | 1,248 | 176.81 | 110.36 | 0.446 |
| Splines, 20 spans along, 0.1 m across | 3,105 | 176.84 | 110.45 | 0.444 |

Tip motion of the spar box: the mean of its four corners, and their rigid twist.

- **Bending agrees within 0.1%** in both directions with 1,248 spline DOFs against
  53,760. The Quad8 model at h = 0.1 m (132k DOFs) moves by less than 0.1%.
- **The twist is 1.4% lower** than Quad8's (0.444° against 0.451°). Both sides are
  converged: splines at 40 spans along give 0.4435°, degree 4 0.4426°, the standard
  membrane 0.4453°, and Quad8 at h = 0.1 m 0.4506°. The gap is the transverse shear that
  FSDT carries and Kirchhoff-Love leaves out, acting through the spar caps' offset (the
  11 mm cap-and-skin stack sits 4 mm inside the skin mid-surface). It is not the seams: a
  four-patch tube and a kinked box beam match beam theory and Quad8 in torsion within
  0.1%. Isolating runs (torsion case, the 20-span splines against Quad8 at h = 0.2 m):

  | Change, in both models | Splines (°) | Quad8 (°) | Ratio |
  |---|---|---|---|
  | none | 0.4440 | 0.4512 | 0.984 |
  | cap eccentricity set to zero | 0.4215 | 0.4220 | 0.9986 |
  | transverse shear moduli G13, G23 × 100 | 0.4440 | 0.4454 | 0.9968 |
  | both | 0.4215 | 0.4227 | 0.9971 |

  Stiffening the transverse shear moves Quad8 by 1.3% and leaves the splines unchanged,
  which is 1.3 points of the 1.6-point gap. With the caps centred, the gap is 0.14%.
  The offset itself moves the twist by 5% in both models alike, so it is modelled
  consistently. The rest (0.3% or less) is discretisation. Where the caps are thick and
  offset, a Mindlin-Reissner element is the better torsion model.

## Limits

- One laminate per partition: no ply drops along the span.
- No ribs and no tip closure.
- Every seam must carry the same spline along it (here, automatically).
