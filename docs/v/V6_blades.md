# V6 · Blades and beam properties

## Scope

Checks the blade workflow end to end: that sectional loads reach the shell as intended,
that the beam section properties of [R10](../r/R10_beam_properties.md) agree with
thin-walled beam theory and with PreComp, and that a full blade gives the deflections
and stiffnesses that beam theory predicts.

## Method

- **Tube against beam theory.** A prismatic composite tube under a uniform force, a
  uniform torque and rotation about an axis through its root, against Timoshenko beam
  theory with the tube's own section stiffnesses.
- **NACA 0024 segment** (example 20): a 12 m prismatic box-spar segment with bend-twist
  coupled caps, θ = 0° to 30°, against thin-walled beam theory and PreComp on the same
  section.
- **IEA 15 MW sections** (example 24): six stations of the IEA Wind 15 MW reference
  blade, meshed by the geometry kernel with each PreComp sector as a sub-partition,
  against PreComp (WISDEM's port) and the published 6 × 6 data. The blade data is private,
  so its numbers and figures are not committed
  ([G-0026](https://github.com/samhughes-fea/repository-guidelines/blob/main/decisions/G-0026-public-reference-designs-can-be-local.md));
  run the example to see them.

## Results

Tube against beam theory, computed over beam theory:

| Check | Beam theory | Quad4 | Curved Quad8 | Tri6 |
|---|---|---|---|---|
| Uniform force per span | $fL^4/8EI + fL^2/(2\kappa GA)$ | 1.028 | 0.9993 | 0.9975 |
| Uniform torque per span | $mL^2/2GJ$ | 1.046 | 1.0000 | 0.9989 |
| Rotation about the root | $\rho_A P \Omega^2 L^3 / (3EA)$ | 0.997 | 0.9981 | 0.9976 |

NACA 0024 segment at θ = 0°:

| | Shell model | Thin-walled beam | PreComp |
|---|---|---|---|
| EA [N] | 1.017e9 | 1.019e9 | 1.018e9 |
| EI flap [N m²] | 1.151e7 | 1.177e7 | 1.150e7 |
| EI edge [N m²] | 2.131e7 | 2.165e7 | 2.153e7 |
| GJ [N m²] | 1.899e6 | 1.891e6 | 1.128e6 |
| Tension centre aft of the pitch axis | 49.8 mm | 50.2 mm | 50.0 mm |

## Findings

- **The curved elements match beam theory on the tube within 0.25%.** The flat Quad4
  mesh is 3–5% flexible in bending and torsion.
- **Axial, flap and mass agree with PreComp on the IEA blade** to the mid-surface
  correction of the wall length. Edge bending agrees outboard on the kernel's medial
  trailing edge, and is low on the flatbacks, where PreComp counts its trailing-edge web
  over skin material it also counts.
- **Torsion and bend-twist coupling disagree with PreComp, and the shell model is the
  better of the two.** PreComp's GJ is 41% below both the shell model and thin-walled
  theory on the NACA segment, and low against the published GJ on the IEA blade too.
  The coupling from off-axis caps agrees with thin-walled theory within 3–5%.
- **The joined spline blade (`KernelBladeShell`, Example 34) matches the curved Quad8
  blade within 0.1% in flap and edge bending with about 3,000 DOFs against 54,000.**
  Its tip twist is 1.4% stiffer. The difference comes from the thick spar caps stacked inside
  the skin: with the caps centred on the skin the two agree within 0.14%. FSDT walls relax
  where the offset caps meet the webs. A solid section does not, and is stiffer than both
  ([bug log SO-006](../d/D6_bug_log.md#so-006)). The
  Reissner-Mindlin spline blade (`KernelBladeReissnerMindlinShell`), which relaxes the
  same way, twists within 0.3% of the Quad8 blade (0.4493° against 0.4506°, 10,074 DOFs)
  and bends within 0.03%.

- **Kirchhoff-Love blades agree with the curved Quad8 within 1%** in flap and twist
  under the Example 29 loads (example 36): the spline blade within 0.1% in flap with 3,105
  DOFs against 53,760, flat DKQ within 0.3% at h = 0.05 m. Twist is 0.5–0.8% lower in
  Kirchhoff-Love, because FSDT is too soft at the offset cap stack (SO-006). Cap
  fibre stress agrees within 3%. Flat DKQ overstates the ULS buckling factor and falls toward
  Quad8's 1.585 as the mesh is refined: 1.67 at h = 0.05 m, 1.631 at 0.025 m and
  264,660 DOFs, 2.9% above.

- **The same blade on DKT triangles** (example 48) is within 0.5% of Quad8 in flap and twist
  on meshes of h = 0.2, 0.1 and 0.05 m. Its constant-strain membrane is too stiff in
  edgewise bending: 4.8, 2.1 and 1.0% under gravity. Its lowest buckling factor is not
  usable at 0.2 or 0.1 m, where the webs are two and three elements deep: on the same nodes it
  runs from 0.98 to 2.00 with the direction the quads are cut.

The figures of examples 34, 36 and 48 above are from kernels before 0.9.18. Kernel 0.9.18's
meshes are smaller at the same h, and their twist at h = 0.2 m is up to 1.7% higher (0.451° at
h = 0.05 m, as before). Each example's page gives its results on 0.9.18.

## The medial trailing edge

**Pressed into the room they have, the trailing edge's laminates count its material once.**
A 1 m NACA 0024 section of one material, no webs, compared with the kernel's exact solid
section (`section_solid_mesh`), skin elements about 10 mm wide:

| Skin | Laminates | Area | Edgewise second moment |
|---|---|---|---|
| 3 mm | whole skins | +0.08% | +0.22% |
| 3 mm | pressed | −0.05% | −0.16% |
| 12 mm | whole skins | +0.53% | +1.51% |
| 12 mm | pressed | 0.00% | −0.01% |

The kernel ends the bond where the section is two plies thin, which leaves out a tip that
shows only on the thin skin. `tests/test_blade_trailing_edge.py` holds the 12 mm case
within 0.2% on 30 mm elements, and checks that each skin's plies are on their own face of
the bond.

## Limits

The flatback trailing edge, where PreComp counts material twice, is the largest source of difference on real blades. The
section properties come from a prismatic segment of each station, measured away from
its ends.

The tests: `tests/test_blade.py`, `tests/test_blade_loads.py`,
`tests/test_blade_from_kernel_mesh.py`, `tests/test_blade_trailing_edge.py`,
`tests/test_isogeometric_multipatch.py`. The examples:
`examples/20_blade_beam_properties`, `examples/24_iea15mw_section_properties`,
`examples/29_full_blade_loading`, `examples/34_isogeometric_blade`,
`examples/48_blade_dkt_triangles`.
