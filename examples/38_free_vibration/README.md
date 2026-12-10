# 38 · Free vibration

Every shell element finds the natural frequencies of plates and a cylinder: the
quadratic elements are within 0.35 % of the closed forms and Leissa's clamped plate at
16 × 16, and the Kirchhoff-Love elements within 0.9 % at 32 × 32. Lumped mass converges
from below, consistent mass from above.

## Repositories used

| Repository | Role | Version | What this example takes from it |
|---|---|---|---|
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | input | v0.8.0 | The isotropic and T300/5208 ply cards, the laminates and their ABD and inertia through the thickness |

The references are published tables and closed forms, so no other model is run.

![Worst error of the first six frequencies against degrees of freedom for every element on five problems, and consistent against lumped mass on the clamped plate](figures/free_vibration.png)

## The model

`vibration_modes(mesh, bcs, n_modes, mass=...)` assembles the stiffness and the mass,
reduces both on the supports and solves K φ = ω² M φ for the lowest frequencies
([R12](../../docs/r/R12_free_vibration.md)). `mass="consistent"` (the default) integrates
the shape functions against the laminate's inertia through the thickness, including
rotary inertia. `mass="lumped"` keeps the diagonal of that matrix and scales it so each
kind of DOF keeps its total (HRZ lumping, Hinton, Rock and Zienkiewicz 1976): the lumped
matrix carries the same mass, and every term stays positive on Quad8 and Tri6.

| Problem | Model | Reference |
|---|---|---|
| Simply supported plate | square aluminium plate, a = 0.5 m, t = 5 mm (a/t = 100), hard simple support | ω = π² (m² + n²) √(D / ρt) / a² (Leissa 1969) |
| Clamped plate | the same plate, all edges clamped | Leissa (1969), Table 4.23: λ = 35.992, 73.413, 73.413, 108.27, 131.64, 132.24 |
| Cantilever plate | the same plate, clamped on one edge | Leissa (1973), C-F-F-F, ν = 0.3: λ = 3.4917, 8.5246, 21.429, 27.331, 31.111, 54.443 |
| [0/90]s plate | simply supported T300/5208, four plies of 0.625 mm (a/t = 200) | Navier: ω² = π⁴/(ρt) [D11 (m/a)⁴ + 2(D12 + 2D66)(m/a)²(n/b)² + D22 (n/b)⁴] |
| Cylinder | aluminium, R = 0.5 m, L = 1 m, t = 5 mm (R/t = 100), shear-diaphragm ends | exact solution of Sanders' shell equations for those ends (Leissa 1973, ch. 2) |

λ = ω a² √(ρt / D). The plates have only their bending free: the in-plane translations
and the drilling rotation are held at every node, which leaves the transverse modes
unchanged. The cylinder is one quarter, half the length and half the circumference,
with symmetry on the cut planes. That admits every circumferential wave number n (one
of each degenerate pair) and odd numbers m of axial half-waves, and the reference is
taken over the same set: its six lowest modes are m = 1 with n = 5, 6, 4, 7, 8 and 3.

The problems are in `shell_fem.verification.vibration_benchmarks`:

```python
from shell_fem import vibration_modes
from shell_fem.verification.vibration_benchmarks import plate_clamped

result = plate_clamped("quad8", 16)              # also mass="lumped"
result.frequencies_hz()                          # 176.29, 359.27, 359.27, 529.36, 643.46, 646.59 Hz
result.ratios                                    # computed / Leissa, worst 0.34 % low
modes = vibration_modes(mesh, bcs, n_modes=6, mass="lumped")
modes.frequencies_hz, modes.modes                # ascending; mass-normalised columns
```

The quadratic elements run at n = 4, 8 and 16 elements along each plate edge, the
linear and Kirchhoff-Love elements at 8, 16 and 32. The cylinder has n elements along
its half length and 3n round its half circumference. DKT and DKQ run with CLPT, the
others with FSDT.

## Results

Worst |computed / reference − 1| over the first six modes on the finest mesh, consistent
mass, and the observed order of the fundamental frequency from the three meshes:

| Element | n | SS plate | Clamped plate | Cantilever plate | [0/90]s plate | Cylinder | Tolerance | Observed order |
|---|---|---|---|---|---|---|---|---|
| Quad8 | 16 | 0.16 % | 0.34 % | 0.93 % | 0.15 % | 0.12 % | 1 % | (converged) |
| Curved Quad8 | 16 | 0.16 % | 0.34 % | 0.93 % | 0.15 % | 0.12 % | 1 % | (converged) |
| Tri6 | 16 | 0.15 % | 0.31 % | 0.75 % | 0.14 % | 0.12 % | 1 % | (converged) |
| Quad4 | 32 | 0.79 % | 1.04 % | 0.59 % | 0.90 % | 0.67 % | 2 % | 2.0 |
| Curved Quad4 | 32 | 0.79 % | 1.04 % | 0.59 % | 0.90 % | 0.66 % | 2 % | 2.0 |
| Tri3 | 32 | 1.14 % | 1.54 % | 0.56 % | 2.14 % | 0.80 % | 3 % | 2.5–3.4 |
| DKT | 32 | 0.66 % | 0.64 % | 0.59 % | 0.82 % | 0.55 % | 1 % | 2.0 |
| DKQ | 32 | 0.63 % | 0.64 % | 0.60 % | 0.66 % | 0.52 % | 1 % | 2.0 |

All 40 checks pass. The same table, written from `results.json` at each build, is on the
docs site's [V9](../../docs/v/V9_vibration.md) page.

What the numbers show:

- **The quadratic elements sit just below the plate references**, 0.15 % on the simply
  supported plates and 0.3 % on the clamped one. The references are Kirchhoff plates
  without rotary inertia; transverse shear and rotary inertia, which the elements carry,
  account for the gap. Their fundamental converges faster than order 4, so the observed
  order from three nearly equal values is not meaningful (it reads 4 to 7).
- **The cantilever plate reads 0.6 to 0.9 % low for every element.** Leissa's cantilever
  values are a Ritz solution, an upper bound about 0.6 % above the converged answer, and
  every element converges to the same frequencies.
- **The linear and Kirchhoff-Love elements converge at order 2** from above. Tri3 is the
  stiffest: 2.1 % high on the cross-ply plate at 32 × 32, inside its 3 % tolerance.
- **Flat and curved elements agree on flat plates**, as they should.
- **The cylinder** couples membrane and bending, and the quadratic elements match its six
  lowest modes, n = 3 to 8 circumferential waves, to 0.12 %.

## Consistent and lumped mass

The last panel shows the clamped plate's fundamental with both mass matrices. Lumped
mass lowers the kinetic energy of short waves, so it converges from below and on the
linear and Kirchhoff-Love elements it cancels part of their stiffness error: DKQ's worst
error on the simply supported plate falls from 0.63 % to 0.33 % at 32 × 32. On the
quadratic elements lumped mass sits slightly lower, within 0.6 % of consistent mass at
16 × 16. Consistent mass is the default because it bounds each frequency from above.

## Reading the figures

In `free_vibration.png` each panel plots, for one problem, the worst error of the first
six frequencies against the model's degrees of freedom on log axes; the slope is the
convergence rate and the dashed line is 1 %. The cantilever curves level off at the
0.6 % of Leissa's Ritz bound. Quad8 lies under curved Quad8 and Quad4 under curved
Quad4 on the flat plates.

![The first six mode shapes of the cantilever plate with their frequencies against Leissa](figures/cantilever_modes.png)

`cantilever_modes.png` shows the transverse deflection of the cantilever plate's first
six modes (Quad8, 16 × 16), clamped on the left; white lines are node lines. Modes 1 and
3 bend along the span, 2 and 5 twist, and 4 and 6 combine chordwise and spanwise bending.

## Limits

- **No prestress, spin or damping.** The frequencies are those of the unloaded structure.
- **Thin structures.** At a/t = 100 to 200 the Kirchhoff references and the elements
  agree to a few tenths of a percent; a thick-plate reference is not tested.
- **The isogeometric patch is not run** here; it has its own plate checks in V2.
- **Water.** Vibration with the strip-heave added mass (`StripHeaveAddedMass`) is the
  subject of a later example.

## Things to try

- Run `plate_cantilever("quad8", 16, mass="lumped")` and compare the sixth mode with the
  consistent one.
- Make the plate thicker (`PLATE_T` in the benchmark module) and watch the Mindlin
  elements fall below the Kirchhoff references while DKT and DKQ, which leave out
  transverse shear, stay close to them.

References: A. W. Leissa, *Vibration of Plates*, NASA SP-160 (1969); A. W. Leissa, "The
free vibration of rectangular plates", *J. Sound Vib.* 31 (1973) 257–293; A. W. Leissa,
*Vibration of Shells*, NASA SP-288 (1973); J. L. Sanders, "An improved first-approximation
theory for thin shells", NASA TR R-24 (1959); E. Hinton, T. Rock and O. C. Zienkiewicz,
"A note on mass lumping and related processes in the finite element method",
*Earthquake Eng. Struct. Dyn.* 4 (1976) 245–249.

Run it with `python examples/38_free_vibration/free_vibration.py` (about seven minutes;
`--replot` redraws the figures from `results.json` in seconds).
