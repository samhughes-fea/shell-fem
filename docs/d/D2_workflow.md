# D2 · Contributing and workflow

**Audience: internal.**

The rules are in [AGENTS.md](../../AGENTS.md) and the shared standard in
[development guidelines](https://github.com/samhughes-fea/repository-guidelines/tree/main/standards): work through a
pull request with a Conventional Commit title, one concern per pull request, and a
`CHANGELOG.md` line under `## [Unreleased]` ending with the PR number.

## Checks

CI runs the same checks (`tests.yml`). System packages: `calculix-ccx`,
`libglu1-mesa` (Gmsh runtime) and `libgeos-dev`. The geometry kernel and the
constitutive model are installed from their tags, as pinned in `tests.yml`.

```bash
pip install -e ".[dev]"
pip install -r requirements/lint.txt
ruff check .                                           # lint (pinned ruff)
mypy                                                   # typecheck (pinned mypy; level in pyproject.toml)
pytest -q                                              # the test suite
shell-fem-benchmarks --n 6 --work-dir benchmark_runs   # the benchmark ladder
python -m build                                        # sdist and wheel
python -m twine check --strict dist/*
```

Commit regenerated example figures only when the example's subject changed.

## Documentation

The site in `docs/` is built with Sphinx (`docs/conf.py`) and published to GitHub Pages
from `main` by `docs.yml`. It is four manuals, U, R, V and D, under the shared
[documentation standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md).
The example pages are the READMEs in `examples/`, added at build time, and the API pages
come from the docstrings (NumPy style), so edit those rather than copying them into
`docs/`. A pull request must build without warnings and with every cross-reference
resolved:

```bash
pip install -r requirements/geometry.txt -r requirements/suite.txt
pip install -e ".[docs]"
sphinx-build -W --keep-going -n -b html docs docs/_build/html
```
