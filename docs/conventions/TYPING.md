# Typing

mypy (pinned in `requirements/lint.txt`) checks `src/shell_fem` in the CI `lint`
job; run `mypy` from the repository root. Levels are those of the shared
[typing standard](standard/typing.md).

| Level | mypy settings | Modules |
|-------|---------------|---------|
| 3, strict | `disallow_untyped_defs`, `disallow_incomplete_defs`, `check_untyped_defs` | none yet |
| 2, checked bodies | `check_untyped_defs`, `warn_unused_ignores` | none yet |
| 1, default | annotated functions only | every module not in the baseline |

mypy checks as Python 3.12 (`python_version` in `pyproject.toml`): with 3.11,
NumPy 2.5's stubs reject `ndarray.min()` with no arguments. The geometry kernel is
read as `Any` (`follow_imports = "skip"`), so the result does not depend on which
kernel version is installed; the CI job installs only NumPy.

## Baseline

These modules had errors when typechecking started and are exempt
(`ignore_errors` in `pyproject.toml`). Most errors are parameters annotated
`Sequence[float]` that receive or are reassigned arrays (annotate `npt.ArrayLike`
and give the array its own name), `Optional` values used without a check, and
`FEAMesh` holding layered solids where its annotations say `ShellElement`. A
module leaves the list in the pull request that makes it pass.

- `shell_fem.post_processing.beam_section_properties`
- `shell_fem.post_processing.vtk`
- `shell_fem.pre_processing.containers.boundary_conditions`
- `shell_fem.pre_processing.containers.mesh`
- `shell_fem.pre_processing.element_library.shell`
- `shell_fem.pre_processing.element_library.solid`
- `shell_fem.pre_processing.load_library.blade_loads`
- `shell_fem.pre_processing.load_library.load_case`
- `shell_fem.pre_processing.mesh_library.blade`
- `shell_fem.pre_processing.mesh_library.blade_geometry`
- `shell_fem.pre_processing.mesh_library.builders`
- `shell_fem.pre_processing.mesh_library.gmsh`
- `shell_fem.pre_processing.property_library.layup`
- `shell_fem.processing.buckling.eigen`
- `shell_fem.processing.buckling.geometric`
- `shell_fem.processing.static.operations.assembly`
- `shell_fem.processing.static.operations.constraints`
- `shell_fem.processing.static.operations.reduction`
- `shell_fem.processing.static.operations.solve_states`
- `shell_fem.processing.static.results.compute_primary`
- `shell_fem.processing.static.results.equilibrium`
- `shell_fem.simulation_runner.backends.calculix`
- `shell_fem.simulation_runner.backends.nastran`
- `shell_fem.simulation_runner.backends.native`
- `shell_fem.simulation_runner.blade.blade_static_simulation`
- `shell_fem.simulation_runner.convergence.mesh_convergence_study`
- `shell_fem.simulation_runner.progressive_damage.progressive_damage_simulation`
- `shell_fem.verification.benchmark_stress`
- `shell_fem.verification.blade_benchmarks`
- `shell_fem.verification.solver_benchmarks`

## Next

1. Empty the baseline, starting with `pre_processing.containers.mesh` (an element
   type covering shells and layered solids clears errors in five other modules).
2. Then the whole package to level 2.
