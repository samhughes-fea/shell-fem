# D1 · Architecture

## What the package is

`shell_fem` is layered shell and solid finite elements for composite structures, blades
above all: the high-fidelity reference model of the suite. [SCOPE.md](../../SCOPE.md)
says what belongs here and where everything else lives.

## The suite boundary

```{mermaid}
graph LR
    IGK[implicit-geometry-kernel<br/>blade geometry, shell mesh, curvature]
    LCM[laminate-constitutive-model<br/>plies, laminates, ABD, theories, failure]
    SF[shell-fem]
    ASM[anisotropic-section-model]
    FEM1[1d-fem]
    SF --> IGK
    SF --> LCM
    ASM -. compares with .-> SF
    FEM1 -. compares with .-> SF
```

Imports point down: shell-fem uses the geometry kernel and the constitutive model and
never imports the section model or the beam solver (`tests/test_import_boundary.py`
checks every import, including ones inside functions). Geometry comes from the kernel:
a geometry gap found here is a kernel to-do, not a local workaround.

## Layout

Code is laid out by process step, one class per step, and every public name is
re-exported from `shell_fem` ([API reference](../api/index.md)).

| Package | Holds | Theory |
|---|---|---|
| `pre_processing.element_library` | shell elements (Tri3, Quad4, Quad8, curved Quad8, Tri6, curved MITC4, DKT, DKQ), layered solids, links and springs | [R2](../r/R2_flat_shells.md)–[R4](../r/R4_discrete_kirchhoff.md) |
| `pre_processing.property_library` | sections (`PCOMP`) over the constitutive model's laminates and theories | [R1](../r/R1_shell_kinematics.md) |
| `pre_processing.mesh_library` | structured meshes, Gmsh import, the kernel-mesh blade builder | [U3](../u/U3_how_to.md) |
| `pre_processing.load_library`, `containers` | load cases and combinations, blade loads, boundary conditions | [U3](../u/U3_how_to.md) |
| `processing.static`, `buckling`, `vibration`, `nonlinear` | assembly and solution steps | [R6](../r/R6_linear_statics.md)–[R8](../r/R8_corotational.md) |
| `processing.isogeometric` | the Kirchhoff-Love patch | [R5](../r/R5_isogeometric.md) |
| `processing.diagnostics` | GCI and model diagnostics | [R11](../r/R11_grid_convergence.md) |
| `post_processing` | stress recovery, beam section properties, VTK and plots | [R9](../r/R9_stress_recovery.md), [R10](../r/R10_beam_properties.md) |
| `simulation_runner` | runners that chain the steps; external solver backends | [U3](../u/U3_how_to.md) |
| `verification` | the benchmark problems of the V manual | [V](../v/index.md) |

## Extension points

- **A new element** subclasses the element base in `element_library`, registers a
  name, passes the element tests of [V1](../v/V1_element_tests.md) and the obstacle
  course of [V3](../v/V3_shell_obstacle_course.md), and gets a row in
  [U8](../u/U8_choosing_an_element.md).
- **A new external solver** implements {py:class}`~shell_fem.FEAKernel` and registers
  with {py:class}`~shell_fem.KernelRegistry`.
- **A new through-thickness theory** belongs in the constitutive model; shell-fem picks
  it up through its section-model registry.
