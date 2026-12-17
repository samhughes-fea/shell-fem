"""A blade as isogeometric Kirchhoff-Love patches on the geometry kernel's partitions.

Each loop partition (skin runs and spar caps) and each shear web of the kernel's
shell graph becomes one :class:`KernelPatchSurface` (the kernel's ``PartitionPatch``,
exact to second derivatives) carrying a :class:`KirchhoffLovePatch`. The patches
share the span parameter, so every seam (partition boundary, trailing edge, web on
skin) is matched and :class:`KirchhoffLoveShell` joins them, keeping the angles at
kinks and webs.

Skin patches have their normal out of the section, as in the kernel's shell mesh, so
a spar cap stacked on the skin (cap inside, then skin) takes the kernel's offset
``-eccentricity`` and its mid-plane lies inside the skin mid-surface. Laminates are
looked up as in :mod:`shell_fem.pre_processing.mesh_library.blade_kernel_mesh`: by
wall label, the label before ``:``, then kind (``skin``, ``cap``, ``web``). One
laminate per partition: a value may not vary along the span here.

The tip closure and ribs are not modelled; the tip is open.
"""

from __future__ import annotations

from typing import Callable, Dict, List, Mapping, Optional, Sequence

import numpy as np

from laminate_constitutive_model.laminate_mechanics import Laminate
from shell_fem.processing.isogeometric.kirchhoff_love import KirchhoffLovePatch
from shell_fem.processing.isogeometric.multipatch import KirchhoffLoveShell, ReissnerMindlinShell
from shell_fem.processing.isogeometric.reissner_mindlin import ReissnerMindlinPatch
from shell_fem.processing.isogeometric.surface import KernelPatchSurface


def _lookup(laminates: Mapping[str, Laminate], keys: Sequence[str]) -> Laminate:
    for key in keys:
        if key in laminates:
            lam = laminates[key]
            if callable(lam) and not isinstance(lam, Laminate):
                raise TypeError(f"the laminate for {key!r} varies along the span; "
                                "the isogeometric blade takes one laminate per partition")
            return lam
    raise KeyError(f"no laminate for {keys[0]!r} (tried {', '.join(map(repr, keys))})")


def _run_laminate(run, laminates: Mapping[str, Laminate]) -> Laminate:
    layers = tuple(run.layers)
    parts = []
    for k, label in enumerate(layers):
        kind = "web" if run.surface == "web" else ("cap" if k < len(layers) - 1 else "skin")
        parts.append(_lookup(laminates, tuple(dict.fromkeys((label, label.split(":")[0], kind)))))
    if len(parts) == 1:
        return parts[0]
    offset = parts[-1].offset - float(run.eccentricity_m)
    return Laminate([ply for p in parts for ply in p.plies], "+".join(p.name for p in parts), offset=offset)


class _KernelBlade:
    """What the two blade shells share: the partitions as patches, their names and the blade's loads."""

    names: List[str]
    kinds: Dict[str, str]
    laminates: Dict[str, Laminate]
    patches: list

    def _build_patches(self, geometry, laminates: Mapping[str, Laminate], zs: Sequence[float], spans_along: int,
                       h_around: float, min_around: int, make_patch: Callable) -> list:
        """One patch per kernel partition, from ``make_patch(surface, laminate, spans)``."""
        from implicit_geometry_kernel.blade.patch import PartitionPatch

        zs = [float(z) for z in zs]
        graph = geometry.section_at(zs[0]).shell_graph()
        centre = np.mean(np.vstack([np.asarray(r.points, float)[:, :2] for r in graph.loop]), axis=0)
        self.names = []
        self.kinds = {}
        self.laminates = {}
        patches = []
        for run in graph.loop + graph.webs:
            partition = PartitionPatch(geometry, run.name, zs)
            surface = KernelPatchSurface(partition)
            if run.surface != "web":
                g = surface.derivatives(0.5, 0.0)
                outward = np.asarray(g["x"][:2], float) - centre
                if float(np.cross(g["x_s"], g["x_t"])[:2] @ outward) < 0.0:
                    surface = KernelPatchSurface(partition, reverse=True)
            points = np.asarray(run.points, float)[:, :2]
            width = float(np.sum(np.linalg.norm(np.diff(points, axis=0), axis=1)))
            around = max(int(min_around), int(np.ceil(width / float(h_around))))
            lam = _run_laminate(run, laminates)
            patches.append(make_patch(surface, lam, (around, int(spans_along))))
            self.names.append(run.name)
            self.kinds[run.name] = "web" if run.surface == "web" else ("cap" if run.kind == "cap" else "skin")
            self.laminates[run.name] = lam
        return patches

    def patch(self, name: str):
        """The patch of the kernel partition ``name``."""
        return self.patches[self.names.index(name)]

    def clamp_root(self):
        """Clamp every patch at the first station (t = 0)."""
        for p in self.patches:
            p.clamp("t0")
        return self

    def add_traction(self, traction, kinds: Optional[Sequence[str]] = None):
        """A load per unit area (global 3-vector, or function of the point) on the patches of ``kinds``.

        ``kinds`` picks from ``skin``, ``cap`` and ``web`` (all of them by default).
        """
        for name, p in zip(self.names, self.patches):
            if kinds is None or self.kinds[name] in kinds:
                p.add_area_load(traction)
        return self


class KernelBladeShell(_KernelBlade, KirchhoffLoveShell):
    """The blade's partitions as joined Kirchhoff-Love patches.

    Parameters
    ----------
    geometry:
        A kernel ``BladeGeometry``.
    laminates:
        Laminates by wall label, label before ``:`` or kind (``skin``, ``cap``, ``web``).
    zs:
        Span stations the kernel samples each partition at (dense enough for its
        PCHIP check); the model runs from the first to the last.
    spans_along:
        Knot spans along the span, the same on every patch. A multiple of
        ``len(zs) - 1`` puts knots on the stations, where the kernel's spanwise
        curvature may jump.
    h_around:
        Target knot-span length across each partition at the first station; every
        patch gets at least ``min_around`` spans.
    degree, membrane, alpha:
        As for :class:`KirchhoffLovePatch` and :class:`KirchhoffLoveShell`.
    material_axis:
        Global 0-degree direction (the span by default).
    """

    def __init__(self, geometry, laminates: Mapping[str, Laminate], zs: Sequence[float], spans_along: int,
                 h_around: float, degree: int = 3, membrane: str = "projected", alpha: float = 1.0e3,
                 material_axis: Sequence[float] = (0.0, 0.0, 1.0), min_around: int = 2) -> None:
        patches = self._build_patches(
            geometry, laminates, zs, spans_along, h_around, min_around,
            lambda surface, lam, spans: KirchhoffLovePatch(surface, lam, spans=spans, degree=degree,
                                                           material_axis=material_axis, membrane=membrane))
        KirchhoffLoveShell.__init__(self, patches, alpha=alpha)
        self.connect()


class KernelBladeReissnerMindlinShell(_KernelBlade, ReissnerMindlinShell):
    """The blade's partitions as joined Reissner-Mindlin patches.

    The shear-deformable counterpart of :class:`KernelBladeShell`, with the same
    partitions, seams, laminate lookup and loads. The patches share their rotations
    along every seam, so the trailing-edge kink and the web junctions need no penalty,
    and the transverse shear through the wall (and through spar caps stacked off the
    skin mid-surface) is carried.

    Parameters
    ----------
    geometry, laminates, zs, spans_along, h_around, material_axis, min_around:
        As for :class:`KernelBladeShell`.
    degree, membrane, shear, drilling_factor, kinematics:
        As for :class:`~shell_fem.ReissnerMindlinPatch`.
    """

    def __init__(self, geometry, laminates: Mapping[str, Laminate], zs: Sequence[float], spans_along: int,
                 h_around: float, degree: int = 3, membrane: str = "projected", shear: str = "projected",
                 material_axis: Sequence[float] = (0.0, 0.0, 1.0), min_around: int = 2,
                 drilling_factor: float = 1.0e-3, kinematics=None) -> None:
        patches = self._build_patches(
            geometry, laminates, zs, spans_along, h_around, min_around,
            lambda surface, lam, spans: ReissnerMindlinPatch(
                surface, lam, spans=spans, degree=degree, material_axis=material_axis, membrane=membrane,
                shear=shear, drilling_factor=drilling_factor, kinematics=kinematics))
        ReissnerMindlinShell.__init__(self, patches)
        self.connect()


__all__ = ["KernelBladeReissnerMindlinShell", "KernelBladeShell"]
