# V2 · Plates against Navier and Pagano

## Scope

Checks the generalised sections of [R1](../r/R1_shell_kinematics.md), the elements of
[R2](../r/R2_flat_shells.md), [R4](../r/R4_discrete_kirchhoff.md) and
[R5](../r/R5_isogeometric.md), and the stress recovery of
[R9](../r/R9_stress_recovery.md) on simply supported plates whose answers are known in
series or exactly.

## Method

- **Navier.** Simply supported cross-ply plates under sinusoidal and uniform pressure,
  against the Navier series of CLPT and FSDT at $a/h = 100$ and $a/h = 10$.
- **Pagano.** The exact 3D elasticity solution of {cite:t}`pagano1970` for a cross-ply
  plate at $a/h = 4$, the hard case for every shell theory: centre deflection, in-plane
  stress through the thickness, and the transverse stresses recovered by equilibrium.

```{figure} ../../examples/17_pagano_benchmark/figures/pagano_benchmark.png
:width: 100%

**Figure V2.1.** The four theories against Pagano's exact solution, with σz and
interlaminar shear from equilibrium recovery. Drawn by `examples/17_pagano_benchmark`.
```

## Results

| Check | Result |
|---|---|
| CLPT and FSDT centre deflection against Navier, $a/h = 100$ and 10 | within 1%; every element converges to it |
| DKQ and DKT against the CLPT Navier plate, 16 × 16 | 1.0003 and 0.9986 |
| Isogeometric patch against the Navier plate, degree 3 | exact |
| RZT and layerwise centre deflection against Pagano, $a/h = 4$ | within 2–3% (FSDT is 11% stiff) |
| Equilibrium-recovered interlaminar shear and $\sigma_z$ against Pagano | within 3–4% |
| Layered Hex8 and Hex20 against Pagano, deflection and stresses | within about 1–2% |
| A solid region tied into a shell model, against an all-shell model | within 0.1% |
| Free thermal warping of unsymmetric laminates against $\mathbf{ABD}^{-1}\{\mathbf N^{ht}; \mathbf M^{ht}\}$ | exact |
| First-ply failure of a $[0/90]_s$ laminate in tension | at the load classical laminate theory predicts |

## Limits

FSDT's shear correction cannot capture the zig-zag of a thick cross-ply; that is the
theory, not the element. Equilibrium recovery is least accurate at supports and edges.

## In CI

| Check | Tolerance in the test |
|---|---|
| CLPT and FSDT centre deflection against Navier | 1% relative (`tests/test_solver.py`) |
| Quad8, Quad4 and Tri3 converging to the FSDT Navier plate | 0.2%, 1.5% and 6% at n = 6, 12 and 16 (`tests/test_gap_closure.py`) |
| DKT and DKQ against the CLPT Navier plate | 0.2% relative (`tests/test_dkt.py`, `tests/test_dkq.py`) |
| Isogeometric patch against Navier | 0.02% relative (`tests/test_isogeometric_kirchhoff_love.py`) |
| RZT and layerwise against Pagano, $a/h = 4$ | 3.5% and 3% relative (`tests/test_gap_closure.py`) |
| Pagano reference values themselves | 0.2% relative to the published table (`tests/test_gap_closure.py`) |
| Equilibrium-recovered $\sigma_z$ and interlaminar shear | 3% and 4% relative (`tests/test_gap_closure.py`) |
| Layered Hex8 and Hex20 against Pagano | 1.5% on deflection, 3% on stress (`tests/test_generality.py`) |
| Free thermal warping | $10^{-6}$ relative on strains and curvatures (`tests/test_hygrothermal.py`) |
| Two layers of one metal, the top one heated | $10^{-6}$ relative on the curvature $3\alpha\Delta T/(2h)$ and the face and interface stresses (`tests/test_per_ply_temperature.py`) |
| A polynomial temperature, moisture and eigenstrain per ply, unsymmetric laminate | $10^{-5}$ of the largest stress against laminate theory (`tests/test_per_ply_temperature.py`) |
| First-ply failure | the failing ply and load against classical laminate theory (`tests/test_ply_failure.py`) |

The example: `examples/17_pagano_benchmark`.
