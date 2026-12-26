# U2 · Tutorial

This tutorial solves a simply supported quasi-isotropic plate under pressure and a
cool-down, then reads the ply stresses and a failure index through the thickness of
one element. It uses the shell kinematics of [R1](../r/R1_shell_kinematics.md), the
Quad4 element of [R2](../r/R2_flat_shells.md), the solve of
[R6](../r/R6_linear_statics.md) and the stress recovery of
[R9](../r/R9_stress_recovery.md).

## 1. The laminate

A material card from the default library (SI units), and a $[0/45/-45/90]$ stack of
0.25 mm plies. Plies are listed bottom to top ([U4](U4_conventions.md)).

```{testcode} tutorial
from laminate_constitutive_model import FSDTModel, Laminate, create_default_library

card = create_default_library().get("T300/5208")
laminate = Laminate.from_angles(card, [0, 45, -45, 90], ply_thickness=0.25e-3)
```

## 2. Mesh, supports and loads

A 200 mm square plate in 10 × 10 Quad4 elements with first-order shear deformation
(FSDT). The edges are held against transverse deflection, and two corner nodes stop
the in-plane rigid-body motion. The load case carries 1 kPa of pressure and a 50 K
cool-down.

```{testcode} tutorial
from laminate_constitutive_model import HygrothermalState
from shell_fem import DOF, BoundaryConditions, FEAMesh, LoadCase

mesh = FEAMesh.rectangular_plate(0.2, 0.2, 10, 10, laminate, FSDTModel())

bcs = BoundaryConditions()
edges = {n for axis in (0, 1) for v in (0.0, 0.2) for n in mesh.nodes_on_line(axis, v)}
bcs.fix(edges, [DOF.UZ])
bcs.fix([mesh.closest_node((0, 0))], [DOF.UX, DOF.UY])
bcs.fix([mesh.closest_node((0.2, 0))], [DOF.UY])

loads = LoadCase().add_pressure(1e3).set_hygrothermal(HygrothermalState(delta_temperature=-50))
```

## 3. Solve and recover the ply stresses

```{testcode} tutorial
from laminate_constitutive_model import HashinCriterion
from shell_fem import ExactStressRecoverer, StructuralGlobalSolver

result = StructuralGlobalSolver().solve(mesh, bcs, loads)

element = mesh.element(56)
profile = ExactStressRecoverer().through_thickness_profile(
    element, result.element_displacements(56), state=loads.state_for(56))
for p in profile:
    print(p.ply_index, p.z, p.stress_material, HashinCriterion("3d").evaluate(
        p.material_stress_3d(), laminate.plies[p.ply_index].material.strength).index)
```

```{testoutput} tutorial
:options: +ELLIPSIS, +NORMALIZE_WHITESPACE

0 -0.0005 [...] 0.022...
...
3 0.0005 [...] 0.184...
```

Each point of the profile gives the ply, its height $z$, the stress in fibre axes and
the Hashin failure index. The shell stresses carry no $\sigma_z$; for that, and for
interlaminar shear continuous across the plies, use `EquilibriumStressRecoverer`
([U3](U3_how_to.md#read-results)).

## 4. Next

- Every result at every level, from Gauss points to global totals:
  [U3, read results](U3_how_to.md#read-results).
- A blade instead of a plate: [U3, build a blade model](U3_how_to.md#build-a-blade-model).
- A different element: [U8](U8_choosing_an_element.md).
