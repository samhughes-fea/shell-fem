# U8 · Choosing an element

Every shell element is picked by name (`element="..."`) wherever a mesh is built:
`RectangularPlateBuilder`, `CylindricalPanelBuilder`, `GmshPlateBuilder`,
`GmshMeshImporter.from_file` and `FEAMesh.add_element(..., element_type=...)`;
`BladeBuilder.from_shell_mesh` takes the element from the kernel mesh (`quad4` and
`tri3` on its linear mesh, `quad8_curved` and `tri6` on its curved one). The library
offers both shell theories, each with a quadrilateral and a triangle. New element
classes plug in through `ElementRegistry`.

## The elements

| Name | Class | Theory | Nodes | Geometry | Locks on thin curved shells? | Use it for | Theory | Evidence |
|---|---|---|---|---|---|---|---|---|
| `quad8_curved` | `CurvedQuad8ShellElement` | Mindlin-Reissner | 8 | curved | no | the default: blades, curved shells, thick laminates | [R3](../r/R3_curved_shells.md) | [V3](../v/V3_shell_obstacle_course.md), [V7](../v/V7_calculix.md) |
| `quad9_mitc9` | `MITC9ShellElement` | Mindlin-Reissner (MITC9) | 9 | curved | the least of the quadratic quads (hemisphere 0.996, free hyperboloid 0.981 on 4 × 4 at R/t = 1000) | thin curved shells, coarse meshes | [R3](../r/R3_curved_shells.md) | [V3](../v/V3_shell_obstacle_course.md), [V10](../v/V10_opensg_elements.md), [V11](../v/V11_curvature_matrix.md) |
| `quad8_mitc9` | `MITC9Quad8ShellElement` | Mindlin-Reissner (MITC9 on 8 nodes) | 8 | curved | yes, more than `quad8_curved` | parity with OpenSG's 8-node MITC9 only | [R3](../r/R3_curved_shells.md) | [V3](../v/V3_shell_obstacle_course.md), [V10](../v/V10_opensg_elements.md), [V11](../v/V11_curvature_matrix.md) |
| `tri6` | `Tri6ShellElement` | Mindlin-Reissner (MITC6) | 6 | curved | no | triangles beside curved Quad8 | [R3](../r/R3_curved_shells.md) | [V3](../v/V3_shell_obstacle_course.md) |
| `quad4_curved` | `CurvedQuad4ShellElement` | Mindlin-Reissner (MITC4) | 4 | curved, by nodal directors | mild membrane locking on the thin cylinder at coarse meshes | a first-order curved shell; warped and twisted geometry | [R3](../r/R3_curved_shells.md) | [V3](../v/V3_shell_obstacle_course.md) |
| `quad4_mitc4p` | `MITC4PlusShellElement` | Mindlin-Reissner (MITC4+) | 4 | curved, by nodal directors | no membrane locking on warped quads (distorted hemisphere 1.01 against 0.68 for MITC4 at R/t = 1000) | a first-order curved shell on unstructured or distorted meshes | [R3](../r/R3_curved_shells.md) | [V3](../v/V3_shell_obstacle_course.md), [V10](../v/V10_opensg_elements.md), [V11](../v/V11_curvature_matrix.md) |
| `quad4` | `Quad4ShellElement` | Mindlin-Reissner (MITC4) | 4 | flat facet | as `quad4_curved`; 26–31% too flexible on the twisted beam | flat plates, coarse first models | [R2](../r/R2_flat_shells.md) | [V2](../v/V2_plates.md), [V3](../v/V3_shell_obstacle_course.md) |
| `tri3_mitc3p` | `MITC3PlusShellElement` | Mindlin-Reissner (MITC3+) | 3 | curved, by nodal directors | not in bending (hemisphere 0.995 against 0.03 for MITC3 at R/t = 1000); slow membrane convergence (roof 0.69 at 8 × 8) | triangles on curved thin shells, beside `quad4_mitc4p` | [R3](../r/R3_curved_shells.md) | [V3](../v/V3_shell_obstacle_course.md), [V10](../v/V10_opensg_elements.md), [V11](../v/V11_curvature_matrix.md) |
| `tri3` | `Tri3ShellElement` | Mindlin-Reissner (MITC3) | 3 | flat facet | yes | filling regions that cannot take quads | [R2](../r/R2_flat_shells.md) | [V3](../v/V3_shell_obstacle_course.md) |
| `quad8` | `Quad8ShellElement` | Mindlin-Reissner | 8 | flat | yes | flat plates with curved in-plane edges | [R2](../r/R2_flat_shells.md) | [V3](../v/V3_shell_obstacle_course.md) |
| `quad4_dkq` | `DKQShellElement` | Kirchhoff-Love | 4 | flat facet | not on the hemisphere; milder than Quad4 on the thin cylinder (0.63 against 0.38 at 8 × 8, R/t = 1000) | thin plates and shells with CLPT sections | [R4](../r/R4_discrete_kirchhoff.md) | [V1](../v/V1_element_tests.md), [V3](../v/V3_shell_obstacle_course.md) |
| `tri3_dkt` | `DKTShellElement` | Kirchhoff-Love | 3 | flat facet | no, but a weak membrane (Scordelis-Lo 0.86 at 16 × 16) | thin plates; triangles with CLPT | [R4](../r/R4_discrete_kirchhoff.md) | [V1](../v/V1_element_tests.md), [V3](../v/V3_shell_obstacle_course.md) |
| `iga3`, ... | `KirchhoffLovePatch` | Kirchhoff-Love, isogeometric | – | exact surface | no (projected membrane) | one smooth patch, exact geometry, thin shells | [R5](../r/R5_isogeometric.md) | [V3](../v/V3_shell_obstacle_course.md), [V11](../v/V11_curvature_matrix.md) |
| `iga3_rm`, ... | `ReissnerMindlinPatch` | Mindlin-Reissner, isogeometric | – | exact surface | no (projected shear and membrane; hemisphere 0.99 at 8 × 8, R/t = 1000) | one smooth patch with transverse shear: thick or sandwich walls, exact geometry | [R5](../r/R5_isogeometric.md) | [R5 §7](../r/R5_isogeometric.md), [V11](../v/V11_curvature_matrix.md) |
| – | `KirchhoffLoveShell`, `KernelBladeShell` | Kirchhoff-Love, isogeometric, joined patches | – | exact surface | no (projected membrane) | a blade or other multi-surface thin shell with few DOFs: one patch per kernel partition | [R5](../r/R5_isogeometric.md) | [V6](../v/V6_blades.md) |
| – | `ReissnerMindlinShell`, `KernelBladeReissnerMindlinShell` | Mindlin-Reissner, isogeometric, joined patches | – | exact surface | no (projected shear and membrane) | a blade with thick or sandwich walls; seams need no penalty | [R5](../r/R5_isogeometric.md) | [V6](../v/V6_blades.md) |

The isogeometric patch is a separate model, not a mesh element: the shell benchmarks
accept its names, but the mesh builders do not.

[V11](../v/V11_curvature_matrix.md) sets the MITC elements and the patch side by side on
flat, singly and doubly curved shells: `quad9_mitc9` and the patch cover all three at
R/t up to 1000, regular and distorted; `quad4_mitc4p` and `tri3_mitc3p` flat and doubly
curved shells, and converge slowly on the thin pinched cylinder, as does the default
`tri6`; the untied Tri6 (`tying="none"`) locks in shear and is for parity with OpenSG
only, and `ModelChecker` warns when it is used on a shell thinner than span/100. Of
the flat Kirchhoff-Love facets, `quad4_dkq` covers all three at 32 × 32 and `tri3_dkt`
flat and doubly curved shells (the thin Scordelis-Lo roof reads 0.87).

## How to choose

1. **Is the laminate thick, sandwich, or analysed with RZT or layerwise theory?** Use
   a Mindlin-Reissner element: it carries transverse shear. Kirchhoff-Love elements
   take `CLPTModel()` only and refuse other kinematics.
2. **Is the surface curved?** Use `quad8_curved` (with `tri6` where the mesh needs
   triangles), or `quad4_mitc4p` for a cheaper first-order mesh (`quad4_curved` is the
same on a mesh along the lines of curvature, and locks on warped quads). Flat facets
   (`quad4`, `tri3`, `quad8`) approximate a curved surface by planes, and `tri3` and
   `quad8` lock on thin curved shells.
3. **Thin shell and Kirchhoff-Love kinematics wanted?** `quad4_dkq` is the better of
   the two discrete Kirchhoff elements; `tri3_dkt` where triangles are needed. For one
   smooth surface with exact geometry, the isogeometric patch; for a whole blade,
   `KernelBladeShell`, which joins one patch per kernel partition (about 3,000 DOFs
   against 54,000 for curved Quad8, with the same bending deflection). Its torsion is
   1.4% stiffer where thick spar caps sit off the skin mid-surface, and closer to a solid section there
   ([bug log SO-006](../d/D6_bug_log.md#so-006)).
4. **Penalty CLPT on a Mindlin-Reissner element** (`CLPTModel()` on `quad4` and the
   others) is a shear penalty, not a Kirchhoff-Love element: it holds up on `quad4`
   only. Use FSDT on curved shells, or a Kirchhoff-Love element.

Every element of a mesh shares the same nodal DOFs, so elements of different types
can be mixed in one mesh where their edges conform (a quadratic edge meets a quadratic
edge).

```{testsetup} u8
from laminate_constitutive_model import Laminate, create_default_library

laminate = Laminate.from_angles(create_default_library().get("T300/5208"), [0, 45, -45, 90], ply_thickness=0.25e-3)
```

```{testcode} u8
from laminate_constitutive_model import CLPTModel, FSDTModel
from shell_fem import RectangularPlateBuilder

mesh = RectangularPlateBuilder(0.4, 0.2, 20, 10, element="quad4_curved").build(laminate, FSDTModel())
kl = RectangularPlateBuilder(0.4, 0.2, 20, 10, element="quad4_dkq").build(laminate, CLPTModel())
```

The layered solids `LayeredHex8Element` and `LayeredHex20Element` are for 3D detail
inside a shell model, such as a ply drop or a bonded joint
([U3](U3_how_to.md#define-a-ply-book), [Example 22](../../examples/22_ply_drop_solid_detail/)).
