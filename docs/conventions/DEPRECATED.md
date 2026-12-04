# Currently deprecated

Public names that still work with a `DeprecationWarning`
([API stability](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/api-stability.md)).

| Name | Use instead | Goes in |
|------|-------------|---------|
| `shell_fem.simulation_runner.backends` and its re-exports from `shell_fem`: `AnalysisModel`, `FEAKernel`, `KernelResult`, `KernelStatus`, `KernelRegistry`, `create_kernel`, `NativePythonKernelAdapter`, `CalculiXKernelAdapter`, `CalculiXDeckWriter`, `CalculiXResultReader`, `NastranKernelAdapter`, `NastranDeckWriter`, `NastranF06Reader`, `NastranFieldFormatter`, `ProcessRunner`, `UnsupportedFeatureError` | shell-fem's own solvers (`StructuralGlobalSolver`, `LinearBucklingRunner`, `solve_kernel_pcomp`); decks, runs and readers of other solvers are the suite orchestrator's (`tidalshell.solvers.shell`) | 0.4.0 |
| `shell-fem-benchmarks` (`shell_fem.verification.solver_benchmarks`) | The orchestrator's solver benchmark | 0.4.0 |

The backends go because writing, running and reading other codes is out of scope for
shell-fem ([SCOPE.md](../../SCOPE.md), maintainer's decision 2026-12-04): shell-fem is
the in-house shell solver, and the orchestrator puts it and the external codes behind
one interface on the same model. The CalculiX cross-check examples (07, 25, 32) and the
plate and stress examples that use the native adapter (02, 15) are moved or rewritten
on shell-fem's own solvers in the release that removes the backends.

## Removed

| Name | Use instead | Removed in |
|------|-------------|------------|
| Flat pre-split module paths (`shell_fem.laminate_*`, `shell_fem.kernels`, ...) | The `pre_processing` / `processing` / `simulation_runner` paths | 0.3.0 |
| `shell_fem.processing.buckling.operations` (`AssembleGeometricStiffness`, `SolveBucklingEigenproblem`, also re-exported from `shell_fem.processing.buckling`) | `processing.buckling.geometric.AssembleGeometricStiffness`, `processing.buckling.eigen.SolveBucklingEigenproblem`, or `LinearBucklingRunner` | 0.3.0 |
| `BladeBuilder.from_geometry` (and `GeometryBladeBuilder`) | `BladeBuilder.from_shell_mesh(implicit_geometry_kernel.mesh.shell_mesh(geometry, h=...))` | 0.3.0 |
| `BladeBuilder(stations, regions, webs, ...)`, the station mesher, with `BladeMesh.to_mid_surface` and the `SkinRegion` / `ShearWeb` re-exports | `BladeBuilder.from_shell_mesh(...)`; for curved 8-node quads `BladeBuilder.from_shell_mesh(quadratic_shell_mesh(shell_mesh(geometry, h=...), geometry))` (kernel decision 0021) | 0.3.0 |
| Progressive damage (`DamageState`, `DegradationStrategy`, `SmearedCrackDegradation`, `ProgressiveDamageAnalysis`, `ProgressiveDamageResult`, `DamageStepRecord`), removed without a deprecation cycle | None: out of scope for now (maintainer's decision 2026-12-03) | 0.3.0 |

The blade meshers went because the blade mesh is the geometry kernel's (kernel
decision 0005, maintainer's choice 2026-12-01): `from_geometry` remeshed the
kernel's geometry, and the station mesher was kept for its curved 8-node quads only
until the kernel could supply them (`quadratic_shell_mesh`). Laminates that change
from region to region (sandwich panels, PreComp sectors) go on the kernel mesh with
`build_pcomp`, one assignment per kernel element, using the kernel's stepped
sub-partitions where the regions are not the layout's own.
