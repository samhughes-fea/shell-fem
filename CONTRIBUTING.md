# Contributing

The rules are in [AGENTS.md](AGENTS.md) and the shared standard in
[development guidelines](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards): work through a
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

The site in `docs/` is built with MkDocs (`mkdocs.yml`) and published to GitHub Pages
from `main` by `docs.yml`. The example pages are the READMEs in `examples/`, and the API
pages come from the docstrings (NumPy style), so edit those rather than copying them into
`docs/`. A pull request must build without warnings:

```bash
pip install -r requirements/docs.txt
mkdocs build --strict   # or: mkdocs serve, for a live preview
```
