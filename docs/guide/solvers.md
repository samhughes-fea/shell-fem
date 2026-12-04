# Solvers

## Linear statics

A linear static solve is a sequence of stage classes in
`shell_fem.processing.static.operations`, each one engineering step from one system state
to the next. `LinearStaticRunner` runs them in order:

| Stage | Step | Output |
|---|---|---|
| `AssembleGlobalSystem` | element stiffness and springs into global K | `GlobalSystem` |
| `ConstrainGlobalSystem` | supports and multi-point constraints as U = T q + g | `ConstrainedSystem` |
| `ReduceConstrainedSystem` | K_r = Tᵀ K T | `ReducedSystem` |
| `SolveReducedSystem` | factorise once, then K_r q = Tᵀ (F − K g) for each load case | `FactorisedSystem`, q |
| `AssembleLoadVector` | nodal, pressure, traction, line, body, centrifugal and hygrothermal loads into F | F |
| `ReconstructGlobalField` | U = T q + g | U |
| `ComputePrimaryResults` | reactions R = K U − F | `SolutionResult` |

```python
from shell_fem import LinearStaticRunner, LoadCombination

results = LinearStaticRunner(mesh, bcs, [dead, wind],
                             [LoadCombination("uls", {"dead": 1.35, "wind": 1.5})]).execute().get_results()
results["uls"].displacements, results.diagnostics.phase_times   # wall time of each stage
```

`StructuralGlobalSolver().solve(...)`, `solve_many` and `solve_combinations` run the same
stages. The linear system is solved by `SparseLinearSolver` (SciPy) when SciPy is
installed and `DenseLinearSolver` (Cholesky) otherwise; pass `linear_solver=` to choose.
See [Example 15](../examples/15_solver_scaling/index.md) for how they scale.

## Linear buckling

`LinearBucklingRunner` runs the static stages for one reference load, assembles the
geometric stiffness of the prestress (membrane resultants on shells, Cauchy stress on
layered solids), and solves (K + λ K_g) φ = 0 with a dense or Lanczos eigensolver:

```python
from shell_fem import LinearBucklingRunner, linear_buckling

factors = linear_buckling(mesh, bcs, load, n_modes=1).load_factors
results = LinearBucklingRunner(mesh, bcs, load, n_modes=4).execute().get_results()
results.critical_load_factor, results[0].displacement_array()   # lowest factor, first mode shape
```

It returns positive load factors by default, or both signs. Every shell element is
checked against classical buckling loads in
[Example 28](../examples/28_linear_buckling/index.md).

## Blade analyses

`BladeStaticRunner` runs load cases and combinations on a clamped blade and reports root
loads, section loads at every span cut, deflection and twist along the span, optional
linear buckling of each case (`buckling_modes=`) and the ply failure field of each case
(`failure_criterion=`):

```python
from shell_fem import BladeStaticRunner, TsaiWuCriterion

results = BladeStaticRunner(blade, [aero, gravity, rotation], [uls], buckling_modes=4,
                            failure_criterion=TsaiWuCriterion()).execute().get_results()
results["ULS"].root_load, results["ULS"].tip_translation, results["ULS"].buckling.critical_load_factor
```

See [Example 29](../examples/29_full_blade_loading/index.md) and
[Example 31](../examples/31_ply_failure/index.md).

## Natural frequencies

`vibration_modes(mesh, bcs, n_modes=6)` gives natural frequencies and mass-normalised mode
shapes, with generalised mass, rigid-body mass participation and per-element modal strain
energy. An optional `StripHeaveAddedMass` adds strip-theory added mass for blades in
water.

## Mesh convergence

`MeshConvergenceStudy` and `blade_convergence_study` run a model on a ladder of refined
meshes and report the observed order, the Richardson extrapolation and the ASME grid
convergence index (Celik et al. 2008) of every result through
`processing.diagnostics.grid_convergence_index`. See
[Example 30](../examples/30_mesh_convergence/index.md) and
[verification](../verification.md#mesh-convergence).

## Geometric nonlinearity

!!! note "In progress"
    A Newton static solver with element-independent corotational shells is in review
    (it will make `GeometricNonlinearRunner` run). Until it merges,
    `GeometricNonlinearRunner.execute()` raises and the analyses here are linear and
    small-deflection; `shell_fem.processing.nonlinear.scope` lists what is still
    missing (follower pressure, arc-length).
