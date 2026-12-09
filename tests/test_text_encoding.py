"""Text files are read and written as UTF-8 on every platform.

``Path.read_text()``, ``write_text()`` and ``open()`` without ``encoding`` use the
locale's code page, which is cp1252 on most Windows machines: UTF-8 source and data
then fail to decode, or files written there differ from those written elsewhere
(issue 96). Every text-mode call in the repository names its encoding.
"""

import ast
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
TREES = ("src", "tests", "examples", "scripts", "docs")
TEXT_CALLS = {"read_text", "write_text", "open"}
NOT_FILES = {"gmsh"}  # gmsh.open(path) opens a model, not a text stream


def _mode(call):
    for kw in call.keywords:
        if kw.arg == "mode" and isinstance(kw.value, ast.Constant):
            return kw.value.value
    positional = call.args[1:] if isinstance(call.func, ast.Name) else call.args
    if positional and isinstance(positional[0], ast.Constant) and isinstance(positional[0].value, str):
        return positional[0].value
    return "r"


def _unspecified(path):
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        func = node.func
        if isinstance(func, ast.Attribute):
            name = func.attr
            if name not in TEXT_CALLS or (isinstance(func.value, ast.Name) and func.value.id in NOT_FILES):
                continue
        elif isinstance(func, ast.Name) and func.id == "open":
            name = "open"
        else:
            continue
        if name == "open" and "b" in _mode(node):
            continue
        if not any(kw.arg in ("encoding", None) for kw in node.keywords):
            yield node.lineno


def test_text_io_names_its_encoding():
    found = [f"{p.relative_to(REPO)}:{line}" for tree in TREES for p in sorted((REPO / tree).rglob("*.py"))
             for line in _unspecified(p)]
    assert found == []
