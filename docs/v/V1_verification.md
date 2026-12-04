# V1 · Verification against independent references

Every element and analysis is checked against an independent reference: closed-form or
series solutions, exact 3D elasticity, classical laminate and thin-walled beam theory,
CalculiX, PreComp and published reference-blade data. The figures below are ratios of the
computed value to the reference unless stated otherwise; the linked examples hold the
full tables, figures and scripts.

## Elements

**Patch tests and rigid-body modes.** Every shell element has exactly six rigid-body modes
and passes the membrane patch test on distorted meshes. DKT and DKQ pass the
constant-curvature patch test exactly.

**Plates against Navier.** The native solver is within 1% of the Navier series solutions
for simply supported cross-ply plates at a/h = 100 and a/h = 10 (CLPT and FSDT), and each
element converges to them; DKQ reaches 1.0003 and DKT 0.9986 of the CLPT solution at
16 × 16.

**Shell obstacle course** of {cite:t}`macneal1985` ([Example 27](../u/examples/27_shell_obstacle_course.md)),
ratio to the reference at a 16 × 16 mesh (FSDT, except DKT and DKQ, which take CLPT):

| Element | Scordelis-Lo | Pinched cylinder | Pinched hemisphere | Twisted beam (in-plane) |
| --- | --- | --- | --- | --- |
| Curved Quad8 | 0.999 | 1.003 | 0.997 | 0.998 |
| Curved Quad4 (MITC4) | 1.006 | 0.933 | 0.992 | 0.997 |
| Quad4 | 1.007 | 0.932 | 0.991 | 1.313 |
| Tri6 (MITC6) | 0.995 | 0.991 | 0.992 | 0.998 |
| Quad8 (flat) | 1.002 | 1.001 | 0.965 | 2.391 |
| Tri3 | 0.826 | 0.813 | 0.839 | 1.066 |
| DKQ (CLPT) | 1.005 | 1.018 | 0.995 | 1.311 |
| DKT (CLPT) | 0.862 | 0.97 | 0.987 | 0.984 |
| Isogeometric KL, degree 3 (16 × 16 spans) | 0.994 | 0.986 | 0.994 | 0.994 |

The same example runs the locking test at R/t = 10, 100 and 1000 (see the
[element library](../u/U3_elements.md#locking-on-thin-shells)).

**Linear buckling** ([Example 28](../u/examples/28_linear_buckling.md)), ratio to the
closed form at n = 16:

| Problem | Quad4 / MITC4 | Quad8 / curved Quad8 | Tri6 | DKT | DKQ |
| --- | --- | --- | --- | --- | --- |
| Aluminium plate, compression | 1.005 | 0.9994 | 0.9995 | 0.9997 | 1.004 |
| [0/90]s plate, a/b = 2 | 1.007 | 1.0000 | 1.0000 | 1.0002 | 1.004 |
| Aluminium plate, shear | 1.032 | 0.998 | 0.998 | 0.988 | 1.026 |

Heated plates, a cantilever column and a cylinder in axial compression are in the same
example.

## Laminates and stresses

- **The exact 3D solution of {cite:t}`pagano1970`** ([Example 17](../u/examples/17_pagano_benchmark.md)):
  RZT and layerwise centre deflections within 2–3% at a/h = 4 (FSDT is 11% stiff), and
  equilibrium-recovered interlaminar shear and σz within 3–4%.
- **Layered solids** against Pagano within about 1–2% in deflection and stresses;
  shell–solid coupling within 0.1% of an all-shell model.
- **Free thermal warping** of unsymmetric laminates matches ABD⁻¹{N_ht; M_ht} exactly,
  with self-equilibrated residual stresses.
- **First-ply failure** of a [0/90]s laminate in tension at the CLT-predicted load, and
  CLT ply stresses for laminates in tension.
- **Beam-type checks:** an in-plane cantilever against beam theory, a pressurised cylinder
  against pR/t, and a rotated plate giving the same answer as an unrotated one.

## Blades and beam properties

- **Tube section properties** against closed-form EA, EI and GJ: exact with curved Quad8,
  about 1% with Quad4. RBE2 and RBE3 links against hand calculations.
- **IEA 15 MW reference blade**
  ([Example 24](../u/examples/24_iea15mw_section_properties.md)): the tension centre
  agrees with PreComp within 0.1% of the chord at six stations; EA, EI and mass are 0–2%
  below PreComp because the mid-surface mesh takes each wall's mid-line length (on the
  mould line they agree within 0.3%). At the root tube the shell model matches the
  published EA, GJ and mass within 0.1%.

## CalculiX comparisons

| Model | Elements | Agreement |
| --- | --- | --- |
| Benchmark plate ([Example 07](../u/examples/07_calculix_crosscheck.md)) | Quad4 / S8R | displacements within about 2%, in-plane ply stresses within about 3% |
| Curved panel | curved Quad8 / S8R | within 0.2% |
| 20 m IEA 15 MW segment ([Example 25](../u/examples/25_blade_calculix_crosscheck.md)) | curved Quad8 / S8R | 0.2% in deflection, 1.2% in twist, 6% in spar-cap fibre stress |
| Full 10 m blade ([Example 32](../u/examples/32_full_blade_calculix.md)) | curved Quad8 + Tri6 / S8R + S6, 54k DOFs | see below |

Full blade, ULS load case:

| Result | Native | CalculiX | Difference |
| --- | --- | --- | --- |
| Tip flap deflection (mm) | 337.3 | 339.2 | −0.6% |
| Tip twist (°) | −0.364 | −0.363 | 0.5% |
| Spar-cap fibre stress at the root, suction / pressure (MPa) | −139.9 / 138.9 | −140.5 / 139.4 | 0.4% |
| Buckling factor, mode 1 | 1.585 | 1.570 | 1.0% (MAC 0.998) |
| Buckling factor, mode 4 | 1.756 | 1.741 | 0.9% (MAC 0.997) |

Flapwise deflection, twist and spar-cap stress agree within 1% under every load case, and
the four lowest ULS buckling factors within 1% with the same mode shapes.

## Mesh convergence

[Example 30](../u/examples/30_mesh_convergence.md) puts the Example 29 blade on two
ladders of five refined meshes and estimates the discretisation error of each result with
the ASME grid convergence index (Celik et al. 2008), `grid_convergence_index`:

| ULS result | Curved Quad8, finest (81k DOFs) | Extrapolated | Spread over the ladder (11k–81k DOFs) |
| --- | --- | --- | --- |
| Tip flap deflection | 337.12 mm | | 0.04% |
| Tip edge deflection | 4.101 mm | | 0.3% |
| Tip twist | −0.3642° | | 0.6% |
| Root Mx | 103.71 kN m | | 0.04% |
| Buckling load factor | 1.580 | 1.579 (GCI 0.08%) | |

The curved Quad8 results barely change over the whole ladder, so most have no reliable
observed order: they are converged to within the spread shown. The flat Quad4 ladder, on
the kernel's older ruled-strip mesher, converges to a different tip edge deflection
(7.1 mm), which is why the blade examples use the curved mesh.

## Running the checks

```bash
pytest -q                                              # the test suite
shell-fem-benchmarks --n 6 --work-dir benchmark_runs   # the benchmark ladder
python examples/run_all.py                             # every example and figure
```

The CalculiX comparisons run only when `ccx` is installed, and skip themselves otherwise.
