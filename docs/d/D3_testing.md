# D3 · Testing and CI

## The checks

```bash
pip install -e ".[dev]"
pip install -r requirements/lint.txt
ruff check .
mypy
pytest -q
shell-fem-benchmarks --n 6 --work-dir benchmark_runs
```

System packages: `calculix-ccx` (the CalculiX comparisons), `libglu1-mesa` (the Gmsh
runtime) and `libgeos-dev` (the kernel). Tests that need CalculiX or Gmsh skip without
them.

The docs build is a check too:

```bash
pip install -e ".[docs]"
sphinx-build -W --keep-going -n -b html docs docs/_build/html
```

## The tests and what they back

| Tests | Back |
|---|---|
| `test_element.py`, `test_dkt.py`, `test_dkq.py`, `test_curved_mitc4.py`, `test_tri6_mitc.py` | [V1](../v/V1_element_tests.md) |
| `test_solver.py`, `test_stress_recovery.py`, `test_isogeometric_kirchhoff_love.py` | [V2](../v/V2_plates.md) |
| `test_shell_benchmarks.py`, `test_shell_locking.py`, `test_clpt_curved_shells.py` | [V3](../v/V3_shell_obstacle_course.md) |
| `test_buckling.py`, `test_solid_mass_buckling.py` | [V4](../v/V4_buckling.md) |
| `test_geometric_nonlinearity.py`, `test_nonlinear_newton.py` | [V5](../v/V5_nonlinear.md) |
| `test_blade.py`, `test_blade_loads.py`, `test_blade_from_kernel_mesh.py` | [V6](../v/V6_blades.md) |
| `test_kernels.py` | [V7](../v/V7_calculix.md) |
| `test_mesh_convergence.py` | [V8](../v/V8_mesh_convergence.md) |
| `test_import_boundary.py`, `test_layout.py` | the rules of [D1](D1_architecture.md) |

## The workflows

| Workflow | Runs |
|---|---|
| `tests.yml` | lint and typecheck; pytest and the benchmark ladder on Python 3.11 and 3.12; build and smoke-test the wheel |
| `docs.yml` | the Sphinx build with warnings as errors and a docstring coverage floor; a link check; publishing to GitHub Pages from `main` |
| `pr-title.yml`, `label-sync.yml` | the Conventional Commit title; the shared labels |
| `release.yml` | tags and releases the squash commit of a release pull request |
| `codeql.yml` | code scanning |

The pytest job can approach its 30-minute limit on a slow runner; re-run the failed
job once before looking further.
