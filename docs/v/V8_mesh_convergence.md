# V8 · Mesh convergence of the blade

## Scope

Checks that the blade results of examples 29 and 32 are converged, and that the grid
convergence procedure of [R11](../r/R11_grid_convergence.md) gives the right order and
error band, on two independent mesh ladders.

## Method

The 10 m blade of example 29 is solved under the ULS combination on a ladder of five
Quad4 meshes (8,922 to 110,130 DOF) and five curved Quad8 meshes (11,586 to 83,220
DOF), refined by a constant ratio. {py:class}`~shell_fem.simulation_runner.convergence.mesh_convergence_study.MeshConvergenceStudy`
with {py:func}`~shell_fem.processing.diagnostics.gci.grid_convergence_index` computes
the observed order $p$, the Richardson extrapolation and the GCI of
{cite:t}`celik2008` over the three finest meshes, and reports a result as not reliable
when the ratios oscillate or the finest triples disagree on $p$.

The procedure itself is checked on a prismatic segment under a uniform torque, whose
tip twist $mL^2/(2GJ)$ is known from beam theory.

```{figure} ../../examples/30_mesh_convergence/figures/mesh_convergence.png
:width: 100%

**Figure V8.1.** Tip deflection, twist, root moment and buckling factor along both
ladders. Drawn by `examples/30_mesh_convergence`.
```

## Results

| Result | Quad4 finest | Quad4 extrapolated | Curved Quad8 finest | Curved Quad8 extrapolated | Quad8 spread over the ladder |
|---|---|---|---|---|---|
| Tip flap deflection | 337.75 mm | not reliable | 337.14 mm | not reliable | 0.03% |
| Tip edge deflection | 4.119 mm | not reliable | 4.069 mm | not reliable | 0.9% |
| Tip twist | −0.3691° | not reliable | −0.3621° | not reliable | 0.7% |
| Root $M_x$ | 103.71 kN m | not reliable | 103.71 kN m | not reliable | 0.04% |
| ULS buckling load factor | 1.622 | 1.597 (p 2.8, not reliable) | 1.576 | 1.575 (p 7.4, GCI 0.08%) | — |

| Procedure check | Result |
|---|---|
| Prismatic segment, extrapolated tip twist against beam theory | within 0.07%; $p = 2.13$, GCI 1.98% |

## Findings

- **The curved Quad8 results are converged on the coarsest mesh.** Static results
  change by 0.03–0.9% over the whole ladder, which is why the extrapolation is "not
  reliable": the changes are at round-off of the mesh mapping, not a trend.
- **The two ladders agree on the buckling limit** (1.597 and 1.575, 1.3% apart). The
  Quad4 meshes approach it from far above and are still 3% high at
  110k DOF; flat facets are too stiff for the panel mode.
- **Root moment is mesh-independent**, as equilibrium requires.

## Limits

The study refines the whole blade uniformly; local refinement at ply drops or the root
is not covered.

The test: `tests/test_mesh_convergence.py`. The example: `examples/30_mesh_convergence`.
