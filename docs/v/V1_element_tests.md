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
| In-plane cantilever against beam theory; pressurised cylinder against $pR/t$ | Quad4, Quad8 | agree |
| RBE2 and RBE3 links against hand calculations | links | agree |

## Limits

With curved in-plane edges the MITC6 Tri6 reproduces a constant membrane strain only
approximately, a few percent on strongly curved edges ([R3](../r/R3_curved_shells.md)).

## In CI

"Exact" in the table means to the tolerances the tests assert: six eigenvalues of
the free stiffness below $10^{-10}$ times the largest, each rigid-body mode giving a
residual below $10^{-8}$ of $\lVert\mathbf K\rVert\lVert\mathbf u\rVert$ (below
$10^{-13}$ for DKT), and patch strains and curvatures equal to the imposed ones to
round-off (NumPy's `allclose`; $10^{-12}$ absolute on the shear strains of the bending
patch, $10^{-15}$ on the MITC6 membrane patch). Reactions balance the applied pressure
to a relative $10^{-9}$.

The test: `tests/test_element.py`, `tests/test_dkt.py`, `tests/test_dkq.py`,
`tests/test_curved_mitc4.py`, `tests/test_tri6_mitc.py`, `tests/test_solver.py`
(reaction balance). The tangent check is in V5's test.
