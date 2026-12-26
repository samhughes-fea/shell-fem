# D3 · Testing and CI

## The checks

```bash
pip install -e ".[dev]"
pip install -r requirements/lint.txt
ruff check .
mypy
pytest -q
python scripts/snapshots.py   # the public-API snapshot (--update after a deliberate change)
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
| `test_api_snapshot.py` | the public API against `tests/golden/api.json` (below) |

## Public-API snapshot

`tests/golden/api.json` lists every public name with its call signature and its
public methods' signatures: the package's `__all__`, `processing.nonlinear`'s, and the
public classes and functions of each module the [API reference](../api/index.md)
documents in full (`API_MODULES` in `scripts/snapshots.py`). `test_api_snapshot.py`
compares the package with it. Adding a name or an optional parameter after the
existing ones passes; removing or changing one fails until it has been deprecated for
a release
([API stability](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/api-stability.md)).
A new public name goes into the snapshot in the pull request that adds it. After a
deliberate change, run `python scripts/snapshots.py --update`, label the pull request
`golden-change` and say why in `CHANGELOG.md`.

## Typing

mypy checks the whole package in the `lint` job, at the levels of the shared
[typing standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/typing.md),
set in `pyproject.toml`. A subpackage moves up in the pull request that makes it pass,
and never moves down.

| Level | mypy settings | Subpackages |
|-------|---------------|-------------|
| 3, strict | `disallow_untyped_defs`, `disallow_incomplete_defs`, `check_untyped_defs` | none yet |
| 2, checked bodies | `check_untyped_defs`, `warn_unused_ignores` | the package root, `post_processing`, `processing`, `simulation_runner`, `verification` |
| 1, default | annotated functions only | `pre_processing` |

Twenty-eight modules, listed as the baseline in `pyproject.toml`, are not checked yet;
a module leaves the baseline in the pull request that makes it pass at its
subpackage's level.

### Next

1. `pre_processing` to level 2: six errors, in `element_library.kirchhoff_shell`,
   `element_library.curved_shell` and `mesh_library.blade_kernel_mesh` (element
   types passed where a narrower one is declared, and NumPy integers where `int` is).
2. Empty the baseline, starting with `pre_processing.containers.mesh`: an element
   type covering shells and layered solids clears errors in five other modules.
3. `post_processing` to level 3 (seven unannotated signatures), then `simulation_runner` (15).

## The workflows

| Workflow | Runs |
|---|---|
| `tests.yml` | the shared test workflow: lint and typecheck; pytest in parallel on Python 3.11 (3.12 nightly), with one maths thread per worker; the wheel alone; the examples in 6 shards. A pull request leaves out the tests marked `slow` (most are listed in `tests/slow_tests.txt`) and the examples in `SLOW` of `examples/run_all.py`; `main`, the nightly run and the label `full-ci` run everything but Example 35 (`BY_HAND`: about 5 hours) |
| `benchmarks.yml` | the solver benchmark CLI, from the editable install and from the wheel |
| `docs.yml` | the Sphinx build with warnings as errors and a docstring coverage floor; the committed tables of `docs/v/measured/` against the ones the build writes; a link check; publishing to GitHub Pages from `main` |
| `pr-title.yml`, `label-sync.yml` | the Conventional Commit title; the shared labels |
| `release.yml` | tags and releases the squash commit of a release pull request |
| `codeql.yml` | code scanning |

Add a test that takes over about 5 s in CI to `tests/slow_tests.txt`, and list an example that takes over
about a minute in `SLOW`, so that pull requests stay quick.
