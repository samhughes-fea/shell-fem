# processing

The computations, one folder per analysis type. Each solve is a sequence of stage
classes, one engineering step from one system state to the next; the runners in
`simulation_runner` sequence them.

| Folder | Holds |
|---|---|
| `static/` | the solve stages (`operations/`) and result recovery (`results/`) |
| `buckling/` | geometric stiffness, the buckling eigenproblem and modes |
| `nonlinear/` | Newton equilibrium and corotational shells |
| `vibration/` | shell natural frequencies and mode shapes |
| `isogeometric/` | the Kirchhoff-Love patch, joined patches and the kernel blade shell |
| `diagnostics/` | the ASME grid convergence index |
| `eigenpairs.py` | the dense and ARPACK eigen-solves shared by buckling and vibration |
| `stage_log.py` | wall-clock reports on the `blade.stage` logger |

- Theory: [R6](https://samhughes-fea.github.io/shell-fem/r/R6_linear_statics.html) (statics),
  [R7](https://samhughes-fea.github.io/shell-fem/r/R7_linear_buckling.html), [R8](https://samhughes-fea.github.io/shell-fem/r/R8_corotational.html),
  [R9](https://samhughes-fea.github.io/shell-fem/r/R9_stress_recovery.html), [R11](https://samhughes-fea.github.io/shell-fem/r/R11_grid_convergence.html)
- Stage reference: [API](https://samhughes-fea.github.io/shell-fem/api/index.html)
