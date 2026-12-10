"""Sphinx project for the shell-fem manual and API reference.

Build: ``pip install -r requirements/geometry.txt -r requirements/suite.txt``,
``pip install -e ".[docs]"``, then
``sphinx-build -W --keep-going -b html docs docs/_build/html``.

The manual is the Markdown in ``docs/``, organised as four manuals after the shared
documentation standard: U use, R reference theory, V validation and D development.
``docs/api/`` documents the package's own public names (``__all__`` less the
re-exported constitutive-model names, which that package documents) and the analysis
modules with autodoc, so the reference is the docstrings and nothing is copied. Citations come from ``docs/references.bib``.
CI builds the site with warnings as errors and ``docs.yml`` publishes it to GitHub
Pages from ``main``.
"""

from __future__ import annotations

import ast
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent / "_ext"))
sys.path.insert(0, str(ROOT / "src"))

# The release is read from the source, so the build does not need the package installed.
_init = ast.parse((ROOT / "src" / "shell_fem" / "__init__.py").read_text(encoding="utf-8"))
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
    "sphinx.ext.doctest",
    "sphinx.ext.napoleon",
    "sphinx.ext.viewcode",
    "sphinx_copybutton",
    "sphinx_design",
    "sphinxcontrib.bibtex",
    "repo_links",
    "api_kinds",
    "example_results",
]

source_suffix = {".md": "markdown"}
root_doc = "index"
exclude_patterns = ["_build", "README.md", "Thumbs.db", ".DS_Store", "conventions", "v/measured"]

# One bibliography for the four manuals, printed in R0; author-year citations,
# written {cite:t}`key` (textual) or {cite:p}`key` (parenthetical).
bibtex_bibfiles = ["references.bib"]
bibtex_default_style = "plain"
bibtex_reference_style = "author_year"

# API reference: the package's ``__all__``, in source order.
autodoc_default_options = {"members": True, "member-order": "bysource", "show-inheritance": True}
autodoc_typehints = "signature"
autodoc_preserve_defaults = True
add_module_names = False
# "On this page" lists methods by their own name under their class.
toc_object_entries_show_parents = "hide"
napoleon_google_docstring = False
napoleon_numpy_docstring = True
# "float, optional", "default 1.0", "{'a', 'b'}" and "array_like" are read as NumPy
# docstring types rather than cross-referenced as classes.
napoleon_preprocess_types = True
napoleon_type_aliases = {"np.ndarray": "numpy.ndarray"}

# Every cross-reference must resolve (-n), except to the standard library and NumPy:
# the build stays offline, so it has no intersphinx inventories to resolve them with.
nitpicky = True
nitpick_ignore_regex = [
    (r"py:(class|obj)", r"(numpy|np|typing|abc|enum|collections\.abc|logging|pathlib|os|subprocess)\..*"),
    # String annotations that autodoc splits at their commas, and a Sphinx-internal alias name.
    (r"py:class", r"'?(Dict|List|Tuple|Optional)\[.*|TypeAliasForwardRef|Identity"),
    # Private helpers named in signatures and base classes.
    (r"py:class", r"shell_fem\..*\._[A-Za-z]\w*"),
    (r"py:class", r"array_like|sequence|mapping|iterable|callable|.* to .*"),
    # "shape (..., 6)": napoleon splits a type at commas, including the shape's.
    (r"py:class", r"shape .*|[0-9.]*\)"),
    # The suite packages below shell-fem document their own names.
    (r"py:(class|obj|func|meth|attr|exc)", r"(laminate_constitutive_model|implicit_geometry_kernel)\..*"),
]

# The doctest builder runs the {testcode} blocks of the pages (the tutorial and other
# complete examples). The ">>>" lines in docstrings are illustrations with free
# names, so they are not run.
doctest_test_doctest_blocks = ""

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
html_js_files = ["api-badges.js"]
html_theme_options = {
    "sidebar_hide_name": False,
    "navigation_with_keys": True,
    "source_repository": "https://github.com/samhughes-fea/shell-fem/",
    "source_branch": "main",
    "source_directory": "docs/",
    # The colours of the implicit-geometry-kernel site, so the suite reads as one family.
    "light_css_variables": {
        "color-brand-primary": "#041E42",
        "color-brand-content": "#007288",
        "font-stack": "Inter, system-ui, -apple-system, Segoe UI, Roboto, sans-serif",
    },
    "dark_css_variables": {
        "color-brand-primary": "#9DC3E6",
        "color-brand-content": "#5CC2D6",
    },
    "footer_icons": [
        {
            "name": "GitHub",
            "url": "https://github.com/samhughes-fea/shell-fem",
            "html": '<svg stroke="currentColor" fill="currentColor" stroke-width="0" viewBox="0 0 16 16"><path fill-rule="evenodd" d="M8 0C3.58 0 0 3.58 0 8c0 3.54 2.29 6.53 5.47 7.59.4.07.55-.17.55-.38 0-.19-.01-.82-.01-1.49-2.01.37-2.53-.49-2.69-.94-.09-.23-.48-.94-.82-1.13-.28-.15-.68-.52-.01-.53.63-.01 1.08.58 1.23.82.72 1.21 1.87.87 2.33.66.07-.52.28-.87.51-1.07-1.78-.2-3.64-.89-3.64-3.95 0-.87.31-1.59.82-2.15-.08-.2-.36-1.02.08-2.12 0 0 .67-.21 2.2.82.64-.18 1.32-.27 2-.27.68 0 1.36.09 2 .27 1.53-1.04 2.2-.82 2.2-.82.44 1.1.16 1.92.08 2.12.51.56.82 1.27.82 2.15 0 3.07-1.87 3.75-3.65 3.95.29.25.54.73.54 1.48 0 1.07-.01 1.93-.01 2.2 0 .21.15.46.55.38A8.013 8.013 0 0016 8c0-4.42-3.58-8-8-8z"></path></svg>',
            "class": "",
        },
    ],
}
copybutton_prompt_text = r">>> |\$ "
copybutton_prompt_is_regexp = True

# Link check. Links to this repository's own files are written as relative paths and
# checked at build time by ``repo_links`` (a missing file is a build warning), so they
# are not fetched again; GitHub renders heading anchors with JavaScript, so anchors on
# github.com cannot be checked. Links to the maintainer's other repositories (the
# guidelines and the sibling tools) are not fetched either: GitHub rate-limits the
# runner after a handful of requests and the job then sleeps until it is cancelled.
# Those files are checked in the repositories that hold them.
linkcheck_ignore = [r"https://github\.com/samhughes-fea/"]
linkcheck_anchors_ignore_for_url = [r"https://github\.com/"]
linkcheck_retries = 2
linkcheck_timeout = 30
