"""The shell FE's boundaries with the packages around it.

    implicit_geometry_kernel, laminate_constitutive_model  <-  shell_fem

shell-fem builds on the geometry kernel and the constitutive model. It never imports
the section model (anisotropic_section_model, which stays independent of shell
models), the tools in higher layers of the suite (``layer`` in the guidelines'
repos.yml) or the old package names. Every import is checked, including ones inside
functions.
"""

import ast
import subprocess
import sys
from pathlib import Path

PACKAGE = "shell_fem"
ROOT = Path(__file__).resolve().parents[1] / "src" / PACKAGE
FORBIDDEN = {"anisotropic_section_model", "laminate_modelling_package", "composite_laminate_model", "onedfem",
             "rotor_dynamics"}


def _imports(path):
    for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"), filename=str(path))):
        if isinstance(node, ast.Import):
            for alias in node.names:
                yield alias.name, node.lineno
        elif isinstance(node, ast.ImportFrom) and not node.level and node.module:
            yield node.module, node.lineno


def test_never_imports_the_section_model_or_old_names():
    found = [f"{p.relative_to(ROOT.parent)}:{line} imports {target}"
             for p in sorted(ROOT.rglob("*.py")) for target, line in _imports(p)
             if target.split(".")[0] in FORBIDDEN]
    assert found == []


def test_imports_without_the_section_model():
    code = ("import sys, shell_fem; "
            "print(sorted({m.split('.')[0] for m in sys.modules} & {'anisotropic_section_model', 'composite_laminate_model'}))")
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
    assert out.stdout.strip() == "[]"


# names shell-fem defines itself because they need its mesh or load case (issue 57)
OWNED = {"apply_operating_temperature"}


def test_constitutive_names_are_deprecated_reexports():
    import warnings

    import laminate_constitutive_model
    import shell_fem

    assert not set(shell_fem.__deprecated__) & set(shell_fem.__all__)
    for name in shell_fem.__deprecated__:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            assert getattr(shell_fem, name) is getattr(laminate_constitutive_model, name)
        assert any(issubclass(w.category, DeprecationWarning) for w in caught), name


def test_owns_the_mesh_level_names():
    import shell_fem

    assert all(getattr(shell_fem, name).__module__.startswith("shell_fem.") for name in OWNED)
    uses = [f"{p.relative_to(ROOT.parent)}:{line}" for p in sorted(ROOT.rglob("*.py"))
            for node in ast.walk(ast.parse(p.read_text(encoding="utf-8"))) if isinstance(node, ast.ImportFrom)
            and (node.module or "").startswith("laminate_constitutive_model")
            for line, alias in ((node.lineno, a) for a in node.names) if alias.name in OWNED]
    assert uses == []


def test_imports_every_module_without_the_geometry_kernel():
    """The kernel is the optional ``blade`` extra: plates, panels and solids need none of it.

    Every module imports with the kernel blocked; only the calls that build on its shell
    mesh need it, and they import it where they are called.
    """
    code = (
        "import importlib, importlib.abc, pkgutil, sys\n"
        "class Block(importlib.abc.MetaPathFinder):\n"
        "    def find_spec(self, name, path, target=None):\n"
        "        if name.split('.')[0] == 'implicit_geometry_kernel':\n"
        "            raise ModuleNotFoundError(name)\n"
        "sys.meta_path.insert(0, Block())\n"
        "import shell_fem\n"
        "bad = []\n"
        "for m in pkgutil.walk_packages(shell_fem.__path__, 'shell_fem.'):\n"
        "    try:\n"
        "        importlib.import_module(m.name)\n"
        "    except ModuleNotFoundError as e:\n"
        "        if 'implicit_geometry_kernel' in str(e):\n"
        "            bad.append(m.name)\n"
        "print(bad)\n"
    )
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
    assert out.stdout.strip() == "[]"


def test_kernel_names_are_deprecated_reexports():
    import warnings

    import implicit_geometry_kernel
    import shell_fem

    assert "Airfoil" not in shell_fem.__all__ and "Station" not in shell_fem.__all__
    for name in ("Airfoil", "Station"):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            assert getattr(shell_fem, name) is getattr(implicit_geometry_kernel, name)
        assert any(issubclass(w.category, DeprecationWarning) for w in caught)
