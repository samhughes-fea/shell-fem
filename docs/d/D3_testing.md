# D3 · Testing and CI

**Audience: internal.** The checks this repository runs, under the shared
[testing](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/testing.md)
and [CI](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/ci.md)
standards. The commands to run them locally are in [D2](D2_workflow.md#checks).

## Workflows

| Workflow | Runs | When |
|---|---|---|
| `tests.yml` | Ruff and mypy; the test suite and the benchmark ladder on Python 3.11 and 3.12, with CalculiX, the Gmsh runtime and GEOS installed; a clean install of the built wheel | Every pull request and push to `main` |
| `docs.yml` | The Sphinx build with warnings as errors and every cross-reference resolved, docstring coverage, docstring examples, the tracker page, a link check; publishes to Pages from `main` | Every pull request and push to `main`, and weekly for the link check |
| `doc-audit.yml` | The shared documentation audit, once adopted | Push to `main` |
| `release.yml` | Tags and releases a merged release pull request (synced) | Push to `main` |
| `codeql.yml`, `pr-title.yml`, `label-sync.yml` | Code scanning, the Conventional Commit title, the labels (synced) | As each says |

## Tests

The tests are in `tests/`, one file per subject (elements, solvers, recovery, blade
models, kernels, limits). `tests/test_import_boundary.py` keeps the one-way imports of
[D1](D1_architecture.md). Tests that need CalculiX or Gmsh skip when the program is
absent; tests and examples that need private blade data skip without it
([data and security](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/data-and-security.md)).
The evidence the tests and examples keep is collected in [V1](../v/V1_verification.md).
