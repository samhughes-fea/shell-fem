"""Sphinx project for the shell-fem manual and API reference.

Build: ``pip install -e ".[docs]"`` then
``sphinx-build -W --keep-going -b html docs docs/_build/html``.

The manual is the Markdown in ``docs/``, organised as four manuals after the shared
documentation standard: U use, R reference theory, V validation and D development.
``docs/api/`` documents the package with autodoc, so the reference is the docstrings
and nothing is copied. The worked examples are the READMEs in ``examples/``, added
as pages at build time by the ``examples`` extension. Citations come from
``docs/references.bib``. CI builds the site with warnings as errors and
``docs.yml`` publishes it to GitHub Pages from ``main``.
"""

from __future__ import annotations

import ast
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent / "_ext"))
sys.path.insert(0, str(ROOT / "src"))

# The release is read from the source, so the version needs no import.
_init = ast.parse((ROOT / "src" / "shell_fem" / "__init__.py").read_text())
release = next(
    n.value.value
    for n in _init.body
    if isinstance(n, ast.Assign) and any(getattr(t, "id", "") == "__version__" for t in n.targets)
)
version = release

project = "shell-fem"
copyright = "Sam Hughes"
author = "Sam Hughes"

extensions = [
    "myst_parser",
    "sphinxcontrib.mermaid",
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.viewcode",
    "sphinx_copybutton",
    "sphinx_design",
    "sphinxcontrib.bibtex",
    "repo_links",
    "examples",
]

source_suffix = {".md": "markdown"}
root_doc = "index"
exclude_patterns = ["_build", "README.md", "Thumbs.db", ".DS_Store"]

# One bibliography for the four manuals, printed in R0; author-year citations,
# written {cite:t}`key` (textual) or {cite:p}`key` (parenthetical).
bibtex_bibfiles = ["references.bib"]
bibtex_default_style = "plain"
bibtex_reference_style = "author_year"

# API reference: each module's public members, in source order.
autodoc_default_options = {"members": True, "member-order": "bysource", "show-inheritance": True}
autodoc_typehints = "signature"
autodoc_preserve_defaults = True
add_module_names = False
napoleon_google_docstring = False
napoleon_numpy_docstring = True
napoleon_preprocess_types = True
napoleon_type_aliases = {"np.ndarray": "numpy.ndarray"}

# Every cross-reference must resolve (-n), except to the standard library, NumPy,
# SciPy and the sibling packages: the build stays offline, so it has no intersphinx
# inventories to resolve them with.
nitpicky = True
nitpick_ignore_regex = [
    (r"py:(class|obj|exc|func|meth|attr|data)", r"(numpy|np|scipy|typing|abc|enum|collections\.abc|logging|pathlib|os|dataclasses)\..*"),
    (r"py:(class|obj|exc|func|meth|attr|data)", r"(laminate_constitutive_model|implicit_geometry_kernel)\..*"),
    (r"py:class", r"array_like|array-like|sequence|mapping|iterable|callable|optional|.* of .*|.* to .*"),
    (r"py:class", r"shape .*|[0-9.]*\)"),
]

myst_enable_extensions = ["amsmath", "colon_fence", "deflist", "dollarmath"]
myst_fence_as_directive = ["mermaid"]
myst_heading_anchors = 3

html_theme = "furo"
html_title = f"shell-fem {release}"
html_short_title = "shell-fem"
html_copy_source = False
html_show_sourcelink = False
html_static_path = ["_static"]
html_css_files = ["custom.css"]
html_theme_options = {
    "sidebar_hide_name": False,
    "navigation_with_keys": True,
    "source_repository": "https://github.com/samhughes-fea/shell-fem/",
    "source_branch": "main",
    "source_directory": "docs/",
    # The colours of the other suite sites, so the suite reads as one family.
    "light_css_variables": {
        "color-brand-primary": "#041E42",
        "color-brand-content": "#007288",
        "font-stack": "Inter, system-ui, -apple-system, Segoe UI, Roboto, sans-serif",
    },
    "dark_css_variables": {
        "color-brand-primary": "#9DC3E6",
        "color-brand-content": "#5CC2D6",
    },
}
copybutton_prompt_text = r">>> |\$ "
copybutton_prompt_is_regexp = True

# Link check. Links to this repository's own files are relative paths, checked at
# build time by ``repo_links``; GitHub renders heading anchors with JavaScript, so
# anchors on github.com cannot be checked.
linkcheck_ignore = [
    # The maintainer's other repositories (the guidelines, the sibling tools): GitHub
    # rate-limits the runner after a handful of requests and the job then sleeps until
    # it is cancelled. Those files are checked in the repositories that hold them.
    r"https://github\.com/samhughes-fea/",
    # A DOI is a persistent identifier; the publishers it resolves to (Wiley, SAGE,
    # Emerald) answer automated requests with 403, so the check cannot tell a live
    # paper from a dead one.
    r"https://doi\.org/.*",
]
linkcheck_anchors_ignore_for_url = [r"https://github\.com/"]
linkcheck_retries = 2
linkcheck_timeout = 30
