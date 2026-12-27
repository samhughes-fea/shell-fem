"""A section of a blade shell model, read from the geometry kernel's mesh probe.

``BladeMesh.section(z)`` (or ``section(origin=..., normal=...)`` for any plane) asks
the kernel's mesh probe (``implicit_geometry_kernel.mesh.probe_mesh``; ``mesh.probe``
before kernel 0.9.15; kernel decision 0041)
where the plane crosses the skin and web elements. Each crossing is a kernel
``MeshSegment``: the element, its partition and laminate data, and for each end the
mesh edge it lies on with its weight. Nothing is found by its distance from the plane.

At a mesh station every segment end is a node, so the section is a set of nodes
(``nodes``): the skin and web nodes of the station, the mid-side nodes on its edges
(curved second-order meshes), and every node of a rib or of the tip closure the kernel
puts at that station (by the element's owning station, ``ShellMesh.owner_z``).
Between stations the section is a set of edge points; ``interpolate`` reads a nodal
field there and ``node_weights`` spreads a contour integral onto the edge nodes.

A ``BladeMesh`` that was not built on a kernel mesh (the verification tubes and boxes)
has no probe; there the section is the nodes on the plane, as before.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Dict, Optional, Sequence, Tuple

import numpy as np

#: kernel surfaces that lie in a plane of constant z (a rib, the tip closure)
FLAT_SURFACES = ("rib", "tip_closure")


@dataclass(frozen=True)
class SectionSegment:
    """Where the plane crosses one kernel element, in the shell model's node ids.

    ``element`` is the kernel element index and ``shell_elements`` the shell elements
    built from it. ``points`` ``(2, 3)`` are the two ends; ``edges`` ``(2, 2)`` the node
    ids of the mesh edge each end lies on and ``weights`` ``(2,)`` the weight of the
    edge's second node. ``mid_nodes`` holds, for an end-to-end segment along a curved
    element's edge (a station of a second-order mesh), that edge's mid-side node.
    """

    element: int
    shell_elements: Tuple[int, ...]
    partition: str
    surface: str
    points: np.ndarray
    edges: np.ndarray
    weights: np.ndarray
    layers: Tuple[str, ...] = ()
    layer_thicknesses: Tuple[float, ...] = ()
    mid_node: Optional[int] = None

    @property
    def length(self) -> float:
        return float(np.linalg.norm(self.points[1] - self.points[0]))

    @property
    def end_nodes(self) -> Tuple[Optional[int], Optional[int]]:
        """The node each end sits on, or ``None`` for an end inside an edge."""
        out = []
        for (a, b), w in zip(self.edges, self.weights):
            out.append(int(a) if w == 0.0 else int(b) if w == 1.0 else None)
        return tuple(out)  # type: ignore[return-value]


@dataclass(frozen=True)
class BladeSection:
    """The section of a ``BladeMesh`` in one plane. See ``BladeMesh.section``."""

    origin: np.ndarray
    normal: np.ndarray
    segments: Tuple[SectionSegment, ...]
    at_station: bool
    flat_nodes: Tuple[int, ...] = ()
    probed: bool = True
    _plane_nodes: Tuple[int, ...] = field(default=(), repr=False)

    @property
    def z(self) -> float:
        return float(self.origin[2])

    @property
    def contour_nodes(self) -> Tuple[int, ...]:
        """The skin and web nodes of a station section, in segment order (with mid-side nodes)."""
        if not self.probed:
            return self._plane_nodes
        self._require_station("contour_nodes")
        out: Dict[int, None] = {}
        for s in self.segments:
            a, b = s.end_nodes
            out[a] = None  # type: ignore[index]
            if s.mid_node is not None:
                out[s.mid_node] = None
            out[b] = None  # type: ignore[index]
        return tuple(out)

    @property
    def nodes(self) -> Tuple[int, ...]:
        """Every node of a station section, the contour first and then rib or tip-closure nodes there."""
        if not self.probed:
            return self._plane_nodes
        return tuple(dict.fromkeys(self.contour_nodes + self.flat_nodes))

    def interpolate(self, nodal: Callable[[int], np.ndarray]) -> np.ndarray:
        """A nodal field at the two ends of every segment, ``(n_segments, 2, ...)``.

        ``nodal(node_id)`` returns the field at a node (for example
        ``solution.node_displacement``).
        """
        if not self.probed:
            raise ValueError("interpolation needs a section from the kernel's mesh probe")
        rows = []
        for s in self.segments:
            ends = []
            for (a, b), w in zip(s.edges, s.weights):
                fa = np.asarray(nodal(int(a)), dtype=float)
                ends.append(fa if w == 0.0 else (1.0 - w) * fa + w * np.asarray(nodal(int(b)), dtype=float))
            rows.append(ends)
        return np.asarray(rows)

    def node_weights(self, density: Optional[Callable[[SectionSegment], float]] = None) -> Dict[int, float]:
        """Each node's share of ``∫ density ds`` around the section contour.

        ``density(segment)`` is the line density on a segment (1 by default, so the
        shares add to the contour length). A straight segment gives half its integral to
        each end; one along a curved element's edge gives 1/6, 4/6 and 1/6 to its ends
        and mid-side node (Simpson). An end inside an edge is shared between that edge's
        nodes by its weight.
        """
        if not self.probed:
            raise ValueError("contour weights need a section from the kernel's mesh probe")
        out: Dict[int, float] = {}

        def add(node: int, value: float) -> None:
            out[node] = out.get(node, 0.0) + value

        for s in self.segments:
            total = (1.0 if density is None else float(density(s))) * s.length
            ends = (1.0 / 6.0, 1.0 / 6.0) if s.mid_node is not None else (0.5, 0.5)
            if s.mid_node is not None:
                add(s.mid_node, 4.0 / 6.0 * total)
            for (a, b), w, share in zip(s.edges, s.weights, ends):
                add(int(a), (1.0 - w) * share * total)
                if w != 0.0:
                    add(int(b), w * share * total)
        return out

    def _require_station(self, what: str) -> None:
        if not self.at_station:
            raise ValueError(f"the plane through {tuple(np.round(self.origin, 9))} is not a mesh station, so it "
                             f"has no {what}: read fields there with interpolate()")


def probe_blade(blade, z: Optional[float] = None, *, origin: Optional[Sequence[float]] = None,
                normal: Optional[Sequence[float]] = None) -> BladeSection:
    """The section of ``blade`` (a ``BladeMesh``) in a plane; see ``BladeMesh.section``."""
    sm = blade.shell_mesh
    if (z is None) == (origin is None):
        raise ValueError("give z, or origin and normal")
    if sm is None:
        return _plane_section(blade, z, origin, normal)
    try:  # kernel >= 0.9.15 names it probe_mesh; mesh.probe is gone from 0.9.18
        from implicit_geometry_kernel.mesh import probe_mesh as probe
    except ImportError:
        from implicit_geometry_kernel.mesh import probe
    from implicit_geometry_kernel.tolerance import DEFAULT_TOLERANCES

    linear = getattr(sm, "linear", sm)
    ms = probe(linear, z, origin=origin, normal=normal)
    source = blade.source_elements
    present = set(blade.mesh.node_ids)
    mid: Dict[frozenset, int] = {}
    if linear is not sm:
        n_linear = len(linear.nodes)
        mid = {frozenset(map(int, e)): n_linear + k for k, e in enumerate(np.asarray(sm.mid_edge, dtype=int))}
    segments = []
    for s in ms.segments:
        built = source[s.element] if source else ()
        if source and not built:
            continue  # left out of the model (``exclude``)
        mid_node = None
        if mid and np.all((s.weights == 0.0) | (s.weights == 1.0)):
            ends = [int(e[0]) if w == 0.0 else int(e[1]) for e, w in zip(s.edges, s.weights)]
            k = mid.get(frozenset(ends))
            mid_node = None if k is None else k + 1
        segments.append(SectionSegment(
            element=s.element, shell_elements=tuple(built), partition=s.partition, surface=s.surface,
            points=s.points, edges=np.asarray(s.edges, dtype=int) + 1, weights=np.asarray(s.weights, dtype=float),
            layers=tuple(s.layers), layer_thicknesses=tuple(s.layer_thicknesses), mid_node=mid_node))
    flat: Tuple[int, ...] = ()
    owner = getattr(linear, "owner_z", ())
    if ms.at_station and origin is None and len(owner) == len(linear.surface):
        tol = DEFAULT_TOLERANCES.coincident_at(max(1.0, abs(ms.z)))
        found: Dict[int, None] = {}
        for i, surface in enumerate(linear.surface):
            if surface in FLAT_SURFACES and abs(float(owner[i]) - ms.z) <= tol:
                for eid in (source[i] if source else ()):
                    for n in blade.mesh.element(eid).node_ids:
                        found[int(n)] = None
        flat = tuple(found)
    section = BladeSection(np.asarray(ms.origin, dtype=float), np.asarray(ms.normal, dtype=float), tuple(segments),
                           bool(ms.at_station), flat)
    if section.at_station:
        missing = [n for n in section.nodes if n not in present]
        if missing:
            raise ValueError(f"the probe reached nodes {missing[:5]} that the shell model does not have")
    return section


def _plane_section(blade, z, origin, normal) -> BladeSection:
    """A section of a mesh with no kernel probe: the nodes on the plane."""
    o = np.array([0.0, 0.0, float(z)]) if origin is None else np.asarray(origin, dtype=float).reshape(3)
    nv = np.array([0.0, 0.0, 1.0]) if origin is None else np.asarray(normal, dtype=float).reshape(3)
    nv = nv / np.linalg.norm(nv)
    ids = blade.node_sets.get("all") or blade.mesh.node_ids
    X = np.array([blade.mesh.node_coordinates(n) for n in ids])
    h = (X - o) @ nv
    tol = 1e-9 * max(1.0, float(np.abs(X).max()) if len(X) else 1.0)
    on = tuple(int(n) for n, d in zip(ids, h) if abs(d) <= tol)
    return BladeSection(o, nv, (), bool(on), (), probed=False, _plane_nodes=on)


__all__ = ["BladeSection", "SectionSegment", "probe_blade"]
