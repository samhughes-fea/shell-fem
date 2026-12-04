"""Mark each API object with its kind, for the coloured labels of the API reference.

Sphinx's Python domain knows only a few object types (class, method, function,
attribute, property, data, exception). This extension inspects the documented
object itself and adds a finer kind to its description, as the class
``sf-kind-<kind>``: ``exception``, ``enum``, ``dataclass``, ``abc`` (abstract base
class), ``alias`` (the same object under another public name), ``cmeth`` and
``smeth`` (class and static methods), ``const`` (an upper-case module constant) and
``deprecated``. ``custom.css`` draws the label and ``api-badges.js`` copies it into
the page contents. Nothing is written by hand, so a label cannot go stale.
"""

from __future__ import annotations

import dataclasses
import enum
import importlib
import inspect

from docutils import nodes
from sphinx import addnodes


def _resolve(module: str, fullname: str):
    """The object and its owner (class or module) for a documented name, or (None, None)."""
    try:
        owner = importlib.import_module(module)
    except ImportError:
        return None, None
    obj = owner
    parent = owner
    for part in fullname.split("."):
        parent = obj
        try:
            obj = inspect.getattr_static(obj, part) if inspect.isclass(obj) else getattr(obj, part)
        except AttributeError:
            return None, None
    return obj, parent


def _deprecated(obj) -> bool:
    target = obj.__func__ if isinstance(obj, (classmethod, staticmethod)) else obj
    if getattr(target, "__deprecated__", None):
        return True
    return ".. deprecated::" in (inspect.getdoc(target) or "")


def _kind(objtype: str, obj, parent, name: str) -> str | None:
    if obj is None:
        return None
    if _deprecated(obj):
        return "deprecated"
    short = name.rsplit(".", 1)[-1]
    if (inspect.isclass(obj) or inspect.isfunction(obj)) and getattr(obj, "__name__", short) != short:
        return "alias"
    if objtype in ("class", "exception") and inspect.isclass(obj):
        if issubclass(obj, BaseException):
            return "exception"
        if issubclass(obj, enum.Enum):
            return "enum"
        if inspect.isabstract(obj):
            return "abc"
        if dataclasses.is_dataclass(obj):
            return "dataclass"
        return None
    if objtype == "method":
        if isinstance(obj, classmethod):
            return "cmeth"
        if isinstance(obj, staticmethod):
            return "smeth"
        return None
    if objtype == "data" and name.rsplit(".", 1)[-1].isupper():
        return "const"
    return None


def _mark(app, doctree: nodes.document) -> None:
    for desc in doctree.findall(addnodes.desc):
        if desc.get("domain") != "py":
            continue
        for sig in desc.findall(addnodes.desc_signature):
            module, fullname = sig.get("module"), sig.get("fullname")
            if not module or not fullname:
                continue
            obj, parent = _resolve(module, fullname)
            kind = _kind(desc.get("objtype", ""), obj, parent, fullname)
            if kind:
                desc["classes"].append(f"sf-kind-{kind}")
            break


def setup(app):
    app.connect("doctree-read", _mark)
    return {"parallel_read_safe": True, "parallel_write_safe": True}
