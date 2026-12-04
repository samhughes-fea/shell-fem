# simulation_runner

Each runner sequences the processing stages of one analysis and owns its results.

| Folder | Holds |
|---|---|
| `static/` | `LinearStaticRunner`, `StructuralGlobalSolver`, `solve_kernel_pcomp` |
| `buckling/` | `linear_buckling` and `LinearBucklingRunner` |
| `blade/` | `BladeStaticRunner`: load cases on a clamped blade, root loads, deflection |
| `convergence/` | `MeshConvergenceStudy` and `blade_convergence_study` |
| `nonlinear/` | `GeometricNonlinearRunner` (load or displacement control) |
| `vibration/` | `vibration_modes` |
| `backends/` | the native, CalculiX and Nastran solver kernels and deck writers |

Import from the package root: `from shell_fem import LinearStaticRunner`.

- How to run each analysis: [U3](https://samhughes-fea.github.io/shell-fem/u/U3_how_to.html)
- External solvers: [U3, run an external solver](https://samhughes-fea.github.io/shell-fem/u/U3_how_to.html#run-an-external-solver)
