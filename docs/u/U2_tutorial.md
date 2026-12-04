# U2 · Tutorial: a first model

A simply supported quasi-isotropic plate under pressure and a cool-down, solved with
FSDT, with the ply stresses and Hashin failure index through the thickness of one
element:

```python
from shell_fem import (
    DOF, BoundaryConditions, ExactStressRecoverer, FEAMesh, FSDTModel,
    HashinCriterion, HygrothermalState, Laminate, LoadCase,
    StructuralGlobalSolver, create_default_library,
)

card = create_default_library().get("T300/5208")
laminate = Laminate.from_angles(card, [0, 45, -45, 90], ply_thickness=0.25e-3)
mesh = FEAMesh.rectangular_plate(0.2, 0.2, 10, 10, laminate, FSDTModel())

bcs = BoundaryConditions()
edges = {n for axis in (0, 1) for v in (0.0, 0.2) for n in mesh.nodes_on_line(axis, v)}
bcs.fix(edges, [DOF.UZ])
bcs.fix([mesh.closest_node((0, 0))], [DOF.UX, DOF.UY])
bcs.fix([mesh.closest_node((0.2, 0))], [DOF.UY])

loads = LoadCase().add_pressure(1e3).set_hygrothermal(HygrothermalState(delta_temperature=-50))
result = StructuralGlobalSolver().solve(mesh, bcs, loads)

element = mesh.element(56)
profile = ExactStressRecoverer().through_thickness_profile(
    element, result.element_displacements(56), state=loads.state_for(56))
for p in profile:
    print(p.ply_index, p.z, p.stress_material, HashinCriterion("3d").evaluate(
        p.material_stress_3d(), laminate.plies[p.ply_index].material.strength).index)
```

## The workflow

Every analysis follows the same steps, and the package is laid out the same way:

| Step | Package | Main names |
| --- | --- | --- |
| Build the model: mesh, elements, laminates, loads, supports | `shell_fem.pre_processing` | `FEAMesh`, `RectangularPlateBuilder`, `BladeBuilder`, `Layup`, `LoadCase`, `BoundaryConditions` |
| Compute: one class per solve stage, one folder per analysis | `shell_fem.processing` | `AssembleGlobalSystem`, `SolveReducedSystem`, `ResultsExtractor` |
| Run the stages in order and own the results | `shell_fem.simulation_runner` | `LinearStaticRunner`, `LinearBucklingRunner`, `BladeStaticRunner`, `vibration_modes` |
| Export | `shell_fem.post_processing` | `write_vtu`, `beam_section_properties` |
| Check | `shell_fem.verification` | the benchmark problems and `shell-fem-benchmarks` |

Imports point one way only, from pre-processing down to post-processing. Every public
name is re-exported from `shell_fem`, together with the constitutive model's
(`Laminate`, `FSDTModel`, `create_default_library`, ...), so a model can be built from
`shell_fem` alone.

