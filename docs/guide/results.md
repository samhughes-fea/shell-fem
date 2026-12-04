# Results and post-processing

## Results at every level

`ResultsExtractor` turns a solution into arrays at each level of fidelity:

```python
from shell_fem import ResultsExtractor, TsaiWuCriterion

ex = ResultsExtractor(result, load_case=loads, criterion=TsaiWuCriterion())
ex.gauss_points()   # strains and N, M, Q at the Gauss points
ex.ply_points()     # ply stresses (global and fibre axes) and failure indices
ex.elements()       # element N, M, Q, strain-energy split, worst ply
ex.nodes()          # displacements, reactions, extrapolated and averaged N, M, Q
ex.totals()         # strain energy, external work, reaction sums, equilibrium residual
ex.formulation()    # B, C_ee, C_ss, N, J, weights at the same recovery points
ex.to_csv("results/")
```

For the bilinear element, moments and stresses are most accurate at element centroids
(O(h²) convergence); nodal values are smoothed for plotting. See
[Example 03](../examples/03_result_fidelity/index.md).

Also on a solution: `deflection_profile` (section translation, rotation and twist along
one axis), `section_loads` (internal forces and moments at span cuts) and
`outer_ply_stress_strain` (stress and strain on the outer ply faces).

## Through-thickness stresses

`ExactStressRecoverer` gives the constitutive ply stresses through the stack.
`ply_stack_stress_strain` returns the same field for every element. The shell stresses
have no σz, and FSDT's interlaminar shear jumps between plies, so
`EquilibriumStressRecoverer` integrates the 3D equilibrium equations through the
thickness for any theory and checks every ply interface for delamination onset:

```python
from shell_fem import EquilibriumStressRecoverer, ply_stack_stress_strain

rec = EquilibriumStressRecoverer(result, loads)
tau_yz, tau_xz, sigma_z = rec.transverse_stresses(element, 0.0, 0.0, z)
worst = rec.critical_interface()     # DelaminationOnsetCriterion by default
ply_stack_stress_strain(result, recoverer=rec)
```

In-plane strains are smoothed to the nodes by superconvergent patch recovery,
differentiated twice, and integrated analytically through each ply. See
[Example 02](../examples/02_through_thickness_stresses/index.md) and
[Example 17](../examples/17_pagano_benchmark/index.md), which checks it against Pagano's
3D solution.

## Failure

Any failure criterion of the constitutive model can be evaluated per ply:
`ply_failure_field(solution, criterion)` gives the index of every ply at every point,
`failure_envelope` the worst over several load cases, and `Layup.ply_failure` the worst
per named ply. Failure criteria report first-ply failure; there is no progressive
damage. See [Example 31](../examples/31_ply_failure/index.md).

## ParaView

```python
from shell_fem import TsaiWuCriterion, write_pvd, write_vtu

write_vtu("out/blade", solution, TsaiWuCriterion(), layered=True)   # model and one cell per ply
write_pvd("out/cases", {"dead": dead_solution, "wind": wind_solution})
```

`write_vtu` writes the deformed model with displacements, stress resultants and failure
indices, plus (with `layered=True`) a second file with one cell per ply, offset through
the thickness. `write_pvd` collects several load cases.

## Plots

`shell_fem.post_processing.plots` draws fringe plots of element values on a blade
surface (`surface_fringe`) and on a section through it (`section_fringe`) with
matplotlib (`pip install -e ".[plots]"`).
