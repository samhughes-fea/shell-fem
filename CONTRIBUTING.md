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

The site in `docs/` follows the shared
[documentation standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md):
Sphinx with Furo and MyST Markdown, four manuals (U user, R reference, V validation,
D development) and an API reference from the NumPy-style docstrings. `docs.yml` builds
it on every pull request and publishes it to GitHub Pages from `main`;
[docs/README.md](docs/README.md) maps the folder. A pull request must build without
warnings and with every cross-reference resolved:

```bash
pip install -e ".[docs]"
interrogate src/shell_fem                                      # docstring coverage floor
sphinx-build -W --keep-going -n -b html docs docs/_build/html  # then open docs/_build/html/index.html
```

A new public name gets a line on its page under `docs/api/`; a new element gets a row in
`docs/u/U8_choosing_an_element.md`, its theory in R and its evidence in V.
