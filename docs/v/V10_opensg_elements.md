# V10 · OpenSG's MITC shell elements

## Scope

Checks each flat shell element, one element at a time, against the matching element of
[OpenSG](https://github.com/wenbinyugroup/OpenSG) 2.4.0 (Bagla, Yu and Camarena,
Purdue). OpenSG uses Reissner-Mindlin shell elements for the walls of a structure
genome: MITC3+ triangles {cite:p}`lee2014`, MITC4+ quads {cite:p}`ko2017`, MITC9
quadratic quads with 8 or 9 nodes {cite:p}`bucalem1993` and untied
6-node triangles ([shell theory](https://wenbinyugroup.github.io/OpenSG/theory/shell.html),
[MITC](https://wenbinyugroup.github.io/OpenSG/theory/mitc.html)). The comparison is local:
the strain operators, tying and integration of one element under one wall law, with
nothing assembled, so a difference shows exactly where the formulations part.

OpenSG's elements take one wall normal per element and no curvature terms. The check
therefore covers flat elements only; curved and doubly curved shells, which shell-fem
must also model, are checked against benchmarks in [V3](V3_shell_obstacle_course.md).

## Method

{py:mod}`shell_fem.verification.opensg_elements` builds OpenSG's element stiffness from
OpenSG's own operator functions (`sg_gamma._shell_B` with each element's tying rule,
`_shell_material_turn`, and `_condense` for the MITC3+ bubble) on the nodes of a
shell-fem element, with that element's wall law $[A\,B\,D,\ G]$, and integrates it with
OpenSG's Gauss rules. Both codes use global displacements and global rotation vectors at
each node ($u = u_0 + z\theta_y$, $v = v_0 - z\theta_x$), so the two matrices are
compared entry by entry. shell-fem's transverse shear is ordered $[\gamma_{yz},
\gamma_{xz}]$ and OpenSG's $[2g_{13}, 2g_{23}]$; `wall_law` swaps the rows. The drilling
rotation enters no wall strain of a flat element: OpenSG ties it with Lagrange rows,
shell-fem with a penalty, so the shell-fem element is built with `drilling_factor=0`.

The elements are a distorted quad (corners (0, 0), (1.2, 0.1), (0.9, 1.1), (−0.1, 0.8)),
its 8-node version with straight sides, a triangle and its 6-node version, all with a
T300/5208 laminate, symmetric $[0/45/-45/90]_s$ or unsymmetric $[0/45/-45/90/0/30]$.
The difference is $\|K_{sf} - K_{osg}\| / \|K_{osg}\|$ over the five non-drilling DOFs
per node, for the membrane ($u, v$) and plate ($w, \theta_x, \theta_y$) blocks.

## Results

| shell-fem element | OpenSG element | Membrane | Plate | Zero modes (sf, OpenSG) |
|---|---|---|---|---|
| `quad4`, `membrane="standard"` | MITC4+ | 5e-16 | 2e-16 | 6, 6 |
| `quad4` (default, QM6 incompatible modes) | MITC4+ | 11–12% | 3e-16 (symmetric), 2e-6 (unsymmetric) | 6, 6 |
| `quad4_curved`, flat | MITC4+ | 11–12% | as `quad4` | 6, 6 |
| `quad4_mitc4p` (MITC4+), flat | MITC4+ | 3e-16 | 3e-16 | 6, 6 |
| `tri3_mitc3p` (MITC3+), flat | MITC3+ | 6e-16 (whole matrix, any orientation) | | 6, 6 (+1 at $O(d^2)$) |
| `tri3` (MITC3) | MITC3+ | 3e-16 | 76–125 × | 6, 6 (+1 at $O(d^2)$) |
| `quad8` (selective reduced) | MITC9, 8 nodes | 2.0% | 7.0% | 6, 6 |
| `quad8_curved`, flat | MITC9, 8 nodes | 5.8% | 7.0% | 7, 6 |
| `tri6` (MITC6-type) | Tri6, untied | 8e-16 | 8.8% | 6, 6 |
| `quad9_mitc9`, flat | MITC9, 9 nodes | 5e-16 (whole matrix) | | 6, 6 |
| `quad8_mitc9`, flat | MITC9, 8 nodes | 7e-16 (whole matrix, also with curved in-plane edges) | | 6, 6 |
| `tri6`, `tying="none"` | Tri6, untied | 2e-16 (whole matrix) | | 6, 6 |

`tests/test_opensg_elements.py` asserts the `quad4`, `tri3`, `tri6` and `quad8` rows
(equality to 1e-12 where the table shows round-off, the size of the difference
elsewhere) and the MITC3+ eigenvalue's $d^2$ scaling; the curved rows were measured with
`compare_with_opensg` when this page was written.

## Findings

- **Quad4 is MITC4+ on a flat element.** With the plain bilinear membrane, shell-fem's
  Quad4 equals OpenSG's MITC4+ to round-off: distorted, unsymmetric, in any orientation
  and material axis. On a flat element MITC4+'s membrane tying gives the bilinear
  membrane back, and its shear is MITC4's. The default Quad4 differs only in its
  Wilson-Taylor membrane modes, which act on the plate block only through the $B$
  coupling of unsymmetric laminates (2e-6).
- **The triangles share their membranes.** Tri3 (constant strain) and Tri6 equal OpenSG's
  membranes exactly. Their plate parts differ by design: shell-fem's Tri3 is MITC3
  without a bubble, OpenSG's MITC3+ has a cubic rotation bubble whose tied shear relieves
  a constant shear state on a lone element (energy 0.13% of $G\gamma^2 A$ after
  condensation); shell-fem's Tri6 ties its shear (MITC6-type), OpenSG's is untied.
- **MITC3+'s seventh eigenvalue.** A single MITC3+ element has an in-plane twisting
  eigenvalue $3\times10^{-9}$ of the largest, and it scales as $d^2$ with the offset
  $d = 10^{-4}$ of tying points D–F (checked at $d = 10^{-4}$ and $10^{-3}$). This is
  the element as published: the mode is zero at $d = 0$ and not present in an
  assemblage {cite:p}`jeon2015`.
- **Quad8 against MITC9.** Selective reduced integration and MITC9 tying give the same
  constant membrane and shear states but matrices 2% (membrane) and 7% (plate) apart.
  On a straight-sided distorted element neither reproduces a constant curvature
  exactly, since the serendipity space lacks the full quadratic in $x, y$.

## Gaps this exposes

OpenSG's family is MITC3+, MITC4+, MITC9 (8 and 9 nodes) and Tri6. shell-fem has
MITC4+ as `quad4_mitc4p`, curved by nodal directors (on a warped quad it differs from
OpenSG's flat MITC4+ by its curvature terms, 0.8% of the matrix on a quad warped by
15% of its size), MITC3+ as `tri3_mitc3p`, MITC9 as `quad9_mitc9` and `quad8_mitc9`,
and the untied Tri6 as `tri6` with `tying="none"`, each equal to OpenSG's on flat
elements. Its own curved
elements (`quad8_curved`, `tri6`) use selective reduced integration and MITC6-type
tying. The plan to close
these, with curved versions for doubly curved shells, is in [D9](../d/D9_roadmap.md).

## Limits

The check needs OpenSG (`pip install "shell-fem[opensg]"`, Python 3.11 or newer, JAX);
the tests are marked `external` and skipped without it, so they run on a local machine,
not in CI. It calls OpenSG's internal functions, which are not a public API: the extra
pins the release they were read from. It checks flat elements only.
