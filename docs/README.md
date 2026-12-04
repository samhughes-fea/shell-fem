# Documentation

The documentation of shell-fem is its site, <https://samhughes-fea.github.io/shell-fem/>,
built from the Markdown in this folder and the docstrings. This file is a map of the
folder; it is not part of the site.

| Path | Holds |
|---|---|
| `index.md` | The landing page, with the "Start here" paths |
| `u/` | U manual: use (installation, tutorial, how-to recipes, conventions, the element chooser, limitations, the example gallery) |
| `r/` | R manual: theory of the elements and solvers, notation and the bibliography |
| `v/` | V manual: validation against closed forms, published solutions and CalculiX |
| `d/` | D manual: development (architecture, workflow, testing, releases, logs, the tracker snapshot, roadmap) |
| `api/` | API reference pages, generated from the docstrings by autodoc |
| `conventions/` | The deprecation register, included in U6 |
| `references.bib` | The bibliography, printed once in R0 |
| `conf.py`, `_ext/`, `_static/` | Sphinx configuration, extensions (repository links, API kind labels) and styles |

The figures come from `examples/*/figures/`, which the examples write; the pages embed
them rather than copying them.

Build it locally:

```bash
pip install -e ".[docs]"
sphinx-build -W --keep-going -n -b html docs docs/_build/html
sphinx-build -W --keep-going -b doctest docs docs/_build/doctest   # the {testcode} blocks
python scripts/tracker.py                                          # refresh D8 from GitHub issues
```

The rules for writing the manual are in the shared
[documentation standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md).
