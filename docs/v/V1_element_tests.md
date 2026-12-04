# V1 · Element tests

## Scope

Checks the element formulations of [R1](../r/R1_shell_kinematics.md)–[R5](../r/R5_isogeometric.md)
and the constraint elimination of [R6](../r/R6_linear_statics.md) on the properties every
correct element must have, independent of any reference solution.

## Method

- **Rigid-body modes.** The free stiffness of one element, and of small meshes, has
  exactly six zero eigenvalues: on flat, warped and curved geometry, for every element.
  The single curved Quad8 keeps one more (its non-communicable membrane mode, as S8R);
  two or more have six.
- **Membrane patch test.** A patch of distorted elements under the displacement of a
  constant membrane strain reproduces that strain exactly at every point.
- **Bending patch test.** DKT and DKQ reproduce a constant curvature exactly on distorted
  patches.
- **Equilibrium.** The reactions balance the applied loads to round-off, and a rotated
  model gives the same answer as an unrotated one.
- **Tangent.** The corotational tangent against finite differences ([V5](V5_nonlinear.md)).

## Results

| Check | Elements | Result |
|---|---|---|
| Six rigid-body modes | all shells, warped and curved | exact |
| Membrane patch test on distorted quads | Quad4, curved MITC4, Quad8, curved Quad8, DKQ | exact |
| Membrane patch test | Tri3, DKT; Tri6 (MITC6) on straight-sided triangles | exact |
| Constant-curvature patch test | DKT, DKQ | exact |
| Reaction balance, rotated model | all | round-off |

## Limits

With curved in-plane edges the MITC6 Tri6 reproduces a constant membrane strain only
approximately, a few percent on strongly curved edges ([R3](../r/R3_curved_shells.md)).
