# Architecture

How the package is put together: the suite boundary, the process-step layout and
where it can be extended. The reasons behind the big choices are in
[docs/decisions/](docs/decisions/README.md); the theory behind each package is in
the R manual.

## What the package is

`shell_fem` is layered shell and solid finite elements for composite structures, blades
above all: the high-fidelity reference model of the suite. [SCOPE.md](https://github.com/samhughes-fea/shell-fem/blob/main/SCOPE.md)
says what belongs here and where everything else lives.

## The suite boundary

```mermaid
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
a geometry gap found here is a kernel to-do, not a local workaround. The blade mesh
is the kernel's too: shell-fem builds on it and never remeshes
([0002](docs/decisions/0002-blade-mesh-from-the-kernel.md)).

## Layout

Code is laid out by process step, one class per step, and every public name is
re-exported from `shell_fem` ([API reference](docs/api/index.md)).

| Package | Holds | Theory |
|---|---|---|
| `pre_processing.element_library` | shell elements (Tri3, Quad4, Quad8, curved Quad8, Tri6, curved MITC4, DKT, DKQ), layered solids, links and springs | [R2](docs/r/R2_flat_shells.md)–[R4](docs/r/R4_discrete_kirchhoff.md) |
| `pre_processing.property_library` | sections (`PCOMP`) over the constitutive model's laminates and theories | [R1](docs/r/R1_shell_kinematics.md) |
| `pre_processing.mesh_library` | structured meshes, Gmsh import, the kernel-mesh blade builder | [U3](docs/u/U3_how_to.md) |
| `pre_processing.load_library`, `containers` | load cases and combinations, blade loads, boundary conditions | [U3](docs/u/U3_how_to.md) |
| `processing.static`, `buckling`, `vibration`, `nonlinear` | assembly and solution steps | [R6](docs/r/R6_linear_statics.md)–[R8](docs/r/R8_corotational.md) |
| `processing.isogeometric` | the Kirchhoff-Love patch | [R5](docs/r/R5_isogeometric.md) |
| `processing.diagnostics` | GCI and model diagnostics | [R11](docs/r/R11_grid_convergence.md) |
| `post_processing` | stress recovery, beam section properties, VTK and plots | [R9](docs/r/R9_stress_recovery.md), [R10](docs/r/R10_beam_properties.md) |
| `simulation_runner` | runners that chain the steps; external solver backends | [U3](docs/u/U3_how_to.md) |
| `verification` | the benchmark problems of the V manual | [V](docs/v/index.md) |

## Layers inside the package

The subpackages follow the steps of an analysis, and imports should point down this
list:

1. `pre_processing`: the model (containers, meshes, elements, properties, loads). Its
   subpackages import each other and count as one layer.
2. `processing`: assembly and the solution steps.
3. `simulation_runner`: runners that chain the steps, and the external solver backends.
4. `post_processing` and `verification`: results, figures and the V manual's
   benchmarks, built on the layers below.

Each directory's `__init__.py` lists in `__all__` the names it offers, and code outside
the directory imports them from there, not from the module behind it:
`from shell_fem.pre_processing import FEAMesh`. Modules of one directory import each
other directly. `tests/golden/doors.txt` lists what does not follow this yet.

Two imports point up today. They are debts to remove, not patterns to copy:

- `pre_processing.property_library.layup` imports `ExactStressRecoverer` from
  `processing.static` inside a function.
- `simulation_runner.backends` imports `ThicknessProfile` from
  `verification.benchmark_stress`.

`tests/test_import_boundary.py` checks the suite boundary only; it does not yet check
these inner layers.

## Extension points

- **A new element** subclasses the element base in `element_library`, registers a
  name, passes the element tests of [V1](docs/v/V1_element_tests.md) and the obstacle
  course of [V3](docs/v/V3_shell_obstacle_course.md), and gets a row in
  [U8](docs/u/U8_choosing_an_element.md).
- **A new external solver** implements `FEAKernel` and registers
  with `KernelRegistry`.
- **A new through-thickness theory** belongs in the constitutive model; shell-fem picks
  it up through its section-model registry.
