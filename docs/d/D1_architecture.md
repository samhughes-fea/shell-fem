# D1 · Architecture

**Audience: internal.** How the package is laid out and what it may depend on. The
repository's scope, and what belongs in the sibling packages instead, is in
[SCOPE.md](../../SCOPE.md); the suite's layering rules are in the
[architecture standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/architecture.md).

## Packages

The package is laid out in the order an analysis runs ([U2](../u/U2_tutorial.md#the-workflow)):

| Package | Holds |
|---|---|
| `shell_fem.pre_processing` | The mesh, the element library, supports, loads, lay-ups, the meshers and the model checks |
| `shell_fem.processing` | One class per solve stage, one folder per analysis: statics, buckling, vibration, the isogeometric patch |
| `shell_fem.simulation_runner` | The analysis runners, which run the stages in order and own the results, and the CalculiX and Nastran backends |
| `shell_fem.post_processing` | Beam section properties, VTK output and plots |
| `shell_fem.verification` | The benchmark problems and the `shell-fem-benchmarks` runner |

Imports point one way only, from pre-processing down to post-processing. Every public
name is re-exported from `shell_fem`.

## Across the suite

```mermaid
flowchart LR
  IGK[implicit-geometry-kernel] --> SF[shell-fem]
  LCM[laminate-constitutive-model] --> SF
```

shell-fem imports the geometry kernel and the constitutive model, by release tag
(`requirements/geometry.txt`, `requirements/suite.txt`). It never imports the section
model or the beam solver above it; `tests/test_import_boundary.py` checks every
import, including those inside functions.
