# API reference

Generated from the docstrings in `src/shell_fem`. Every public name is also importable
from the top-level package (`from shell_fem import ...`), together with the names of
[laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model)
(materials, laminates, kinematic theories, failure criteria), which are documented there.

| Page | Package |
| --- | --- |
| [Elements](elements.md) | `shell_fem.pre_processing.element_library` |
| [Model building](pre-processing.md) | `shell_fem.pre_processing`: mesh, supports, loads, lay-ups, meshers, model checks |
| [Solvers](processing.md) | `shell_fem.processing`: solve stages, results, stress recovery, buckling, vibration, diagnostics |
| [Runners and backends](simulation-runner.md) | `shell_fem.simulation_runner`: analysis runners, CalculiX and Nastran |
| [Post-processing](post-processing.md) | `shell_fem.post_processing`: beam section properties, VTK, plots |
| [Verification](verification.md) | `shell_fem.verification`: benchmark problems and the benchmark runner |

## Package overview

```{automodule} shell_fem
:no-members:
```

```{toctree}
:hidden:

elements
pre-processing
processing
simulation-runner
post-processing
verification
```
