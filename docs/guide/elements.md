# Element library

Every shell element sits behind one `ShellElement` interface and is picked by name
(`element="..."`) everywhere a mesh is built: `RectangularPlateBuilder`,
`CylindricalPanelBuilder`, `GmshPlateBuilder`, `GmshMeshImporter.from_file`,
`BladeBuilder.from_shell_mesh` (which takes the element from the kernel mesh) and
`FEAMesh.add_element(..., element_type=...)`. New element classes plug in through
`ElementRegistry`.

The library offers both shell theories, each with a quadrilateral and a triangle:

| Name | Class | Theory | Nodes | Geometry | Notes |
| --- | --- | --- | --- | --- | --- |
| `tri3_dkt` | `DKTShellElement` | Kirchhoff-Love | 3 | flat | discrete Kirchhoff triangle (Batoz, Bathe and Ho 1980) |
| `quad4_dkq` | `DKQShellElement` | Kirchhoff-Love | 4 | flat | discrete Kirchhoff quad (Batoz and Ben Tahar 1982) |
| `quad4` | `Quad4ShellElement` | Mindlin-Reissner | 4 | flat facet | MITC4 shear, QM6 incompatible membrane modes |
| `quad4_curved` | `CurvedQuad4ShellElement` | Mindlin-Reissner | 4 | curved (nodal directors) | degenerated MITC4 (Dvorkin and Bathe 1984) |
| `quad8_curved` | `CurvedQuad8ShellElement` | Mindlin-Reissner | 8 | curved | degenerated shell, the default |
| `quad8` | `Quad8ShellElement` | Mindlin-Reissner | 8 | flat | serendipity, selective-reduced shear |
| `tri3` | `Tri3ShellElement` | Mindlin-Reissner | 3 | flat | constant-strain membrane, MITC3 shear |
| `tri6` | `Tri6ShellElement` | Mindlin-Reissner | 6 | curved | degenerated shell, MITC6 membrane and shear tying |

```python
from shell_fem import CLPTModel, FSDTModel, RectangularPlateBuilder

mesh = RectangularPlateBuilder(0.4, 0.2, 20, 10, element="quad4_curved").build(laminate, FSDTModel())
kl = RectangularPlateBuilder(0.4, 0.2, 20, 10, element="quad4_dkq").build(laminate, CLPTModel())
```

## Choosing an element

- **Curved shells, blades:** `quad8_curved` (with `tri6` where the mesh needs
  triangles). It is the default, and the element the blade examples and the CalculiX
  comparisons use. `quad4_curved` is the cheaper first-order choice and is free of
  locking on the standard curved-shell problems.
- **Thin plates and shells with Kirchhoff-Love kinematics:** `quad4_dkq`, or
  `tri3_dkt` where triangles are needed. Both take `CLPTModel()` sections.
- **Thick laminates, sandwich panels, refined theories (RZT, layerwise):** the
  Mindlin-Reissner elements, which carry transverse shear.
- **Flat plates:** `quad4` is accurate and cheap; `tri3` is markedly stiffer than
  Quad4 on the same mesh, so use it only to fill regions that cannot take quads.

## Kirchhoff-Love: DKT and DKQ

`tri3_dkt` and `quad4_dkq` are true Kirchhoff-Love shells: the membrane and drilling
term of Tri3 and Quad4 (with its incompatible modes) and discrete Kirchhoff bending, with
the Kirchhoff constraint imposed exactly along each edge and no transverse shear energy.
The rotations are interpolated quadratically, with the mid-side values eliminated by the
Kirchhoff constraints along each edge, so the curvature depends on the corner w, θx and
θy only.

They take `CLPTModel()`: its A, B and D are used (any coupling of an unsymmetric
laminate is kept) and its penalty shear is not. They refuse shear-deformable and
enriched kinematics with a clear error. Transverse shear stresses are recovered with
`EquilibriumStressRecoverer`.

- Both pass the constant-curvature patch test exactly and converge to the CLPT Navier
  plate at any thickness (DKQ 1.0003 and DKT 0.9986 at 16 × 16).
- Neither locks on the thin pinched hemisphere.
- DKQ is the better of the two: 1.02 on the pinched cylinder at 16 × 16 where Quad4 gives
  0.93. DKT's constant-strain membrane makes it weak on membrane-dominated shells
  (Scordelis-Lo 0.86 at 16 × 16).

## Isogeometric Kirchhoff-Love patch

`KirchhoffLovePatch` (Kiendl, Bletzinger, Linhard and Wüchner 2009) is a thin-shell model
of a different kind: the displacement is one tensor-product B-spline of degree p ≥ 2
over a parameter square, with three global components per control point and no
rotations, and the geometry is the exact surface map, evaluated at every quadrature
point. The spline's C1 continuity is all Kirchhoff-Love kinematics need, so there is no
discrete constraint, no director and no faceting. Membrane strains and the linearised
change of curvature are loaded through the laminate's A, B and D, so unsymmetric
lay-ups keep their coupling (a [0/90] plate matches DKQ within 0.05%).

```python
import numpy as np
from shell_fem import KirchhoffLovePatch, ParametricSurface

roof = ParametricSurface(lambda s, t: [50.0 * t, 25.0 * np.cos(np.radians(50 + 80 * s)),
                                      25.0 * np.sin(np.radians(50 + 80 * s))])
patch = KirchhoffLovePatch(roof, laminate, spans=16, degree=3)
patch.fix("t0", ("y", "z")).fix("t1", ("y", "z")).fix_point(0.0, 0.0, ("x",))
solution = patch.add_area_load((0.0, 0.0, -90.0)).solve()
w = solution.displacement(0.0, 0.5)
```

`ParametricSurface` takes any point function x(s, t) (derivatives by central
differences unless you give them); `KernelPatchSurface` wraps a geometry-kernel
`PartitionPatch`, whose derivatives are analytic. Supports act on control points:
`fix` (an edge's displacement), `clamp` (also its slope), `symmetry` (a symmetry plane
through an edge) and `fix_point` (a corner). Loads: `add_point_load`, `add_edge_load`,
`add_area_load` and `add_pressure`. The obstacle-course functions run the patch under
the element names `"iga2"` … `"iga9"` (the degree).

Kirchhoff-Love theory has no transverse shear, so converged values sit just below the
Reissner-Mindlin references (Scordelis-Lo 0.3006 against 0.3024).

**Membrane locking.** A pure-displacement spline shell locks in membrane on thin curved
shells at coarse spans. By default (`membrane="projected"`) the patch L2-projects its
covariant membrane strains on reduced spline spaces, one degree lower in each direction
the strain differentiates (e_ss on degree (p−1, p), e_tt on (p, p−1), e_st on
(p−1, p−1)): a B-bar method that keeps exactly the rigid-body modes and changes nothing
for plates in bending. At R/t = 1000 on 8 × 8 spans, degree 3, it lifts the hemisphere
from 0.72 to 0.98 and Scordelis-Lo from 0.59 to 1.00; the pinched cylinder, the hardest
case for every element here, goes from 0.12 to 0.64 (0.91 at 16 spans, 1.00 at 32).
`membrane="standard"` gives the plain displacement form. The projection is global over
the patch, so the stiffness is dense.

**Several patches.** `KirchhoffLoveShell` joins patches along shared edges. Where two
edges carry the same spline (same degree and spans along the edge, meeting point by
point, either way round), their control points are merged, so the displacement is
continuous exactly. The angle between the patches is held by a penalty on the
difference of their linearised rotations about the seam (Herrema et al. 2019), scaled
`alpha * D / h` with `alpha = 1e3` by default; results move by less than 0.1% between
`alpha = 1e2` and `1e4`. The same rotation works at smooth seams, kinks and T-junctions,
so a web on a skin seam needs nothing special. `connect()` finds the seams by geometry.

```python
from shell_fem import KernelBladeShell

shell = KernelBladeShell(geometry, {"skin": skin, "cap": cap, "web": web},
                         zs=np.linspace(0.0, 10.0, 21), spans_along=20, h_around=0.1)
solution = shell.clamp_root().add_traction((0.0, 1000.0, 0.0), kinds=("skin", "cap")).solve()
```

`KernelBladeShell` makes one patch per kernel partition (skin runs, spar caps, webs),
with skin normals out of the section and caps stacked on the skin at the kernel's
eccentricity. On the Example 29 blade (example 34), 3,105 DOFs give the flapwise and
edgewise tip deflection within 0.1% of the 54k-DOF curved Quad8 mesh. The tip twist is
1.4% lower than Quad8's, and converged on both sides; the cause has not been pinned down
(a four-patch tube and a kinked box agree with Quad8 and beam theory in torsion).

`clamp(edge)` fixes the edge and holds its rotation by the same penalty. Holding the
whole second row of control points, as before, also froze the membrane strain over the
first knot span, which stiffened curved and stretched shells by O(h) (the twisted beam
out of plane went from 0.986 to 0.998 at 12 spans).

## Mindlin-Reissner elements

All Mindlin-Reissner elements carry six DOFs per node (plus the zig-zag or interface DOFs
of RZT and layerwise sections), have exactly six rigid-body modes, and pass the membrane
patch test on distorted meshes.

**Flat facets (`quad4`, `tri3`, `quad8`).** A drilling penalty ties θz to
½(v,x − u,y). Quad4 uses 2 × 2 Gauss points, MITC4 transverse shear and incompatible
(QM6) membrane modes, which remove in-plane shear locking. Tri3 has a constant-strain
membrane and MITC3 shear. Quad8 is serendipity, 3 × 3 Gauss with 2 × 2
selective-reduced shear. Warped flat elements raise a warning.

**Curved MITC4 (`quad4_curved`).** The four-node degenerated shell: bilinear geometry, a
director at each node, global rotations with the drilling term of the curved elements,
covariant transverse shear tied at the edge midpoints, and Quad4's incompatible membrane
modes (`membrane="standard"` turns them off). On a bilinear quad the curvature comes
from the directors, so pass `directors=` (4 × 3 unit normals of the true surface, shared
by neighbouring elements); the structured builders do this from their exact geometry.
Within 1% of Quad4 on the roof, cylinder and hemisphere, and 0.995 and 0.987 on the
twisted beam at 12 elements, where Quad4 is 26–31% too flexible. Like every MITC4 it
keeps a mild membrane locking on the thin pinched cylinder at coarse meshes.

**Curved Quad8 and Tri6 (`quad8_curved`, `tri6`).** Degenerated-shell kinematics with a
tangent frame at every integration point, the curvature taken from the quadratic node
geometry. The curved Quad8 takes membrane (with its coupling to bending, so offset and
unsymmetric laminates keep a positive semi-definite stiffness) and transverse shear on
2 × 2 points, bending and drilling on 3 × 3. A single curved Quad8 keeps one
non-communicable membrane mode, as S8R does; two or more have exactly six rigid-body
modes. The geometry kernel's `quadratic_shell_mesh` emits these elements directly.

**MITC6 Tri6 (`tri6`).** Tri6 ties both its transverse shear (a rotated Raviart-Thomas
field of degree 1, tied at two Gauss points per edge and the element means) and its
membrane strains: the covariant strains along the three edge directions are linear,
tied at the two Gauss points of each edge and to their element means. It keeps six
rigid-body modes, treats the three edges alike, passes the membrane patch test on
straight-sided triangles and is free of membrane locking (thin pinched hemisphere 0.98
at 8 × 8). With curved in-plane edges it reproduces a constant membrane strain only
approximately (a few percent on strongly curved edges). `membrane="standard"` gives the
older displacement-based membrane, which locks.

## Kinematic theories

Any Mindlin-Reissner element takes any of the four section theories of the constitutive
model, because each theory is written as ε(z) = E(z)·e and γ(z) = G(z)·s with section
matrices ∫EᵀQ̄E dz and ∫GᵀQ̄sG dz:

| Theory | Section | Extra DOFs |
| --- | --- | --- |
| `CLPTModel` | Kirchhoff-Love. On the C0 elements the constraint is a penalty shear (1000 × Σ Q̄s h); on DKT/DKQ it is exact | none |
| `FSDTModel` | first-order shear, A_s = k Σ Q̄s h with k = 5/6 | none |
| `RefinedZigZagModel` | refined zig-zag (Tessler, Di Sciuva and Gherlone); `condensed=True` keeps 6 DOFs | 2 zig-zag amplitudes per node |
| `LayerwiseModel` | an in-plane displacement per internal interface; `condensed=True` keeps 6 DOFs | 2 per internal interface |

Penalty CLPT on curved shells holds up only on Quad4 (within 1% of FSDT on the standard
problems); the curved Quad8 locks on coarse meshes with it and Tri3 locks badly. Use
FSDT on curved shells, or DKQ / DKT for Kirchhoff-Love.

## Locking on thin shells

The locking test (`shell_fem.verification.shell_benchmarks.locking_sweep`, Example 27)
runs Scordelis-Lo, the pinched cylinder and the pinched hemisphere at R/t = 10, 100 and
1000. Quad4, curved MITC4, the curved Quad8 and the MITC6 Tri6 hold on the hemisphere
(Tri6 0.98 at R/t = 1000 on 8 × 8, where the displacement-based Tri6 gave 0.05); Tri3 and
the flat Quad8 lock (3% and 14% of converged at R/t = 1000).

## Solids, links and springs

- `LayeredHex8Element` (with incompatible modes) and `LayeredHex20Element` take a
  laminate through their thickness and give the full 3D stress state, with a consistent
  mass matrix and geometric stiffness, so a solid patch runs in modal and buckling
  analyses too. `solid_block` builds a block, `merge_coincident_nodes` joins blocks and
  `couple_shell_to_solid` ties shell edges to solid faces.
- `add_reference_node`, `rigid_link` (RBE2) and `distributing_link` (RBE3) introduce and
  measure section loads.
- `BoundaryConditions.add_spring` adds grounded springs; `fix_direction` gives skew
  supports.

See [Example 18](../examples/18_element_comparison/index.md),
[Example 22](../examples/22_ply_drop_solid_detail/index.md),
[Example 27](../examples/27_shell_obstacle_course/index.md) and the
[element API](../api/elements.md).
