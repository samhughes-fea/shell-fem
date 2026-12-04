# Materials and laminates

The ply and laminate behaviour is
[laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model).
Its public names are re-exported from `shell_fem`, so a model can be built from this
package alone; its own documentation is the reference for the theory.

| Area | Names |
| --- | --- |
| Materials | `ElasticProperties3D`, `StrengthProperties3D`, `MaterialCard`, `MaterialLibrary`, `create_default_library`, `TemperatureDependentMaterial` |
| Laminates | `Ply`, `Laminate` (`Laminate.from_angles`, `with_offset`), `integrate_abd`, `ply_stress_strain` |
| Kinematic theories | `CLPTModel`, `FSDTModel`, `RefinedZigZagModel`, `LayerwiseModel` |
| Environment | `HygrothermalProperties`, `HygrothermalState`, `HygrothermalEngine` |
| Failure | `MaximumStressCriterion`, `TsaiHillCriterion`, `TsaiWuCriterion`, `HashinCriterion`, `PuckCriterion`, `DelaminationOnsetCriterion` |
| Exact solution | `PaganoPlate` |

```python
from shell_fem import FSDTModel, Laminate, create_default_library

library = create_default_library()          # SI units: Pa, m, 1/K
card = library.get("T300/5208")
laminate = Laminate.from_angles(card, [0, 45, -45, 90, 90, -45, 45, 0], ply_thickness=0.125e-3)
offset = laminate.with_offset(laminate.thickness / 2)   # reference surface on the bottom face
```

Plies are listed bottom to top; z is measured from the reference surface, which is the
mid-plane unless the laminate has an `offset`. The ply angle is in degrees,
counter-clockwise about the element normal from the element's material axis (see
[conventions](conventions.md)).

## Ply books

A `Layup` defines a laminate ply by ply over element sets, with ply drops, instead of one
laminate per region:

```python
from shell_fem import Layup, PlyDefinition, TsaiWuCriterion

plies = [PlyDefinition("cap_12", glass, 1.0e-3, 0.0, elements="spar_cap", region=lambda x: x[2] < 4.0), ...]
layup = Layup(plies, reference="top")
layup.apply(mesh, blade.element_sets)
layup.check_drops(mesh, max_per_step=2, element_sets=blade.element_sets)
worst = layup.ply_failure(solution, TsaiWuCriterion())     # per named ply
```

Plies are listed from the inside out; each covers an element set, optionally cut by a
region function. Every element gets the stack of plies over it, `drops` lists the edges
where plies stop and `ply_table` gives each ply's area and mass. See
[Example 21](../examples/21_spar_cap_ply_drops/index.md).

## Material orientation

`material_axis` (a vector, `FixedDirection`, `CylindricalDirection` or
`FieldDirection(f)`) sets each element's 0° direction; by default it is the global x
axis projected onto the element. Blade models take 0° along the span by default.
`ReferenceDirection`, `AngleField` and `TabulatedDrape` vary the ply angle over a ply
book.

## Hygrothermal loads

`LoadCase.set_hygrothermal(HygrothermalState(...))` applies a uniform temperature change,
a face-to-face gradient or a moisture change, per element if needed. Free thermal warping
of unsymmetric laminates matches ABD⁻¹{N_ht; M_ht} exactly. See
[Example 04](../examples/04_thermal_warping/index.md) and
[Example 12](../examples/12_temperature_gradient_and_moisture/index.md).
