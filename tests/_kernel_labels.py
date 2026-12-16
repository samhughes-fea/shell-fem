"""Laminate maps by the kernel mesh's own wall labels, for tests.

``KernelMeshBladeBuilder.build`` no longer falls back from a wall label to its kind
(deprecated, removed in 0.4.0). The tests give a laminate per kind for brevity;
``by_label`` spells that out as the label map ``build`` wants.
"""

from __future__ import annotations


def by_label(mesh, **kinds):
    """``{label: laminate}`` for every wall label of ``mesh`` whose kind is in ``kinds``.

    Kinds are ``skin``, ``cap`` (a skin element's layers inside its last), ``web``,
    ``rib`` and ``tip_closure`` (``skin`` when not given). Keys are the label before
    ``:``, and ``tip_closure`` for the tip closure. A value given under a label name is kept as it is.
    """
    sm = getattr(mesh, "linear", mesh)
    out = {k: v for k, v in kinds.items() if k not in ("skin", "cap", "web", "rib", "tip_closure")}
    for surface, layers in zip(sm.surface, sm.layers):
        for k, label in enumerate(layers):
            if surface == "tip_closure":
                kind = "tip_closure" if "tip_closure" in kinds else "skin"
            elif surface == "skin":
                kind = "cap" if k < len(layers) - 1 else "skin"
            else:
                kind = surface
            if kind in kinds:
                key = "tip_closure" if surface == "tip_closure" else label.split(":")[0]
                out.setdefault(key, kinds[kind])
    return out
