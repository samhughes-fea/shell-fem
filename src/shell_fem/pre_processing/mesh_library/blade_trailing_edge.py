"""Laminates at a kernel blade's medial trailing edge: the bond, and the skins just ahead of it.

From geometry kernel 0.9.15 a blade's trailing edge is ``"medial"`` by default (kernel
decision 0030). The two skins' mid-surfaces meet ahead of the trailing-edge point, and
from there aft one wall on the section's mid-line, the ``trailing_edge_bond``, stands for
both. The rule here is the section model's: both skin stacks are pressed into the room
there is, every ply kept with its material and angle.

**Bond.** The laminate holds both skins' stacks, each ply's thickness scaled by
``h / (T_top + T_bottom)``, ``h`` being the bond's thickness on the element, centred on
the nodes. The skin whose outward normal is on the side of the bond's normal is on top,
in its own order (inside first). The other skin's normal is opposite to the bond's, so
its plies come first in reverse order, and each angle changes sign: an angle is measured
from the span axis about the element normal.

**Skins ahead of the bond.** Where a skin's depth ``d``, from the outer mould line to the
section's mid-line (the kernel's ``ShellRun.available_depth_m``), is less than its stack
``T``, two full stacks would overlap and count that material twice. The stack is pressed
into the depth with its outer face kept on the mould line. An element is usually wider
than this zone, so it takes the mean of ``min(d, T)`` over its width at its owning station.

The two sides are taken from the skin elements that join the bond, not from the layer list
the mesh gives the bond, which names both sides' layers without saying which face each is on.
"""

from __future__ import annotations

from typing import Callable, Dict, List, Tuple

import numpy as np

from laminate_constitutive_model.laminate_mechanics import Laminate, Ply

BOND = "trailing_edge_bond"


def _scaled(ply: Ply, scale: float, sign: float = 1.0) -> Ply:
    """``ply`` at ``scale`` of its thickness and ``sign`` times its angle; a name of its own is kept."""
    default = Ply(ply.material, ply.thickness, ply.angle).name
    return Ply(ply.material, ply.thickness * scale, sign * ply.angle, None if ply.name == default else ply.name)


def pressed_bond_laminate(top: Laminate, bottom: Laminate, thickness: float, name: str = BOND) -> Laminate:
    """Both skin stacks pressed into a bond of ``thickness``, centred, bottom ply first.

    Parameters
    ----------
    top : Laminate
        The skin on the bond's ``+n`` face, its plies inside first.
    bottom : Laminate
        The skin on the ``-n`` face, its plies inside first about its own outward normal.
    thickness : float
        The bond's thickness [m].
    name : str, optional
        Name of the laminate.

    Returns
    -------
    Laminate
        ``bottom`` reversed with its angles negated, then ``top``, scaled to ``thickness``.
    """
    if not (np.isfinite(thickness) and thickness > 0.0):
        raise ValueError(f"the bond thickness must be positive, got {thickness!r}")
    scale = float(thickness) / (top.thickness + bottom.thickness)
    plies = [_scaled(p, scale, -1.0) for p in reversed(bottom.plies)]
    plies += [_scaled(p, scale) for p in top.plies]
    return Laminate(plies, name)


def pressed_skin_laminate(laminate: Laminate, fraction: float) -> Laminate:
    """A skin stack pressed to ``fraction`` of its thickness, its outer (top) face where it was."""
    if not 0.0 < fraction <= 1.0:
        raise ValueError(f"the pressed fraction must be in (0, 1], got {fraction!r}")
    return Laminate([_scaled(p, fraction) for p in laminate.plies], laminate.name,
                    offset=laminate.offset + 0.5 * (1.0 - fraction) * laminate.thickness)


def _normal(points: np.ndarray) -> np.ndarray:
    """Area vector of a polygon."""
    return 0.5 * np.sum(np.cross(points, np.roll(points, -1, axis=0)), axis=0)


def bond_sides(mesh) -> Dict[int, Tuple[int, int]]:
    """``{bond element: (top skin element, bottom skin element)}`` on the kernel's linear shell mesh.

    The skins are the two elements that share the bond's forward edge in its bay; the top
    one is on the side the bond's normal points to.
    """
    bonds = [i for i, s in enumerate(mesh.surface) if s == BOND]
    if not bonds:
        return {}
    xyz = np.asarray(mesh.nodes, dtype=float)
    edges: Dict[frozenset, List[int]] = {}
    for i, conn in enumerate(mesh.elements):
        if mesh.surface[i] in ("skin", BOND):
            for a, b in zip(conn, tuple(conn[1:]) + tuple(conn[:1])):
                edges.setdefault(frozenset((a, b)), []).append(i)
    joined: Dict[int, List[int]] = {i: [] for i in bonds}  # bond to bond, across the strip
    skins: Dict[int, List[int]] = {i: [] for i in bonds}
    for members in edges.values():
        for i in members:
            if mesh.surface[i] == BOND:
                for j in members:
                    if j != i and mesh.bay[j] == mesh.bay[i]:
                        (joined if mesh.surface[j] == BOND else skins)[i].append(j)
    out: Dict[int, Tuple[int, int]] = {}
    for first in bonds:
        if first in out:
            continue
        strip = [first]
        for i in strip:
            strip.extend(j for j in joined[i] if j not in strip)
        sides = list(dict.fromkeys(j for i in strip for j in skins[i]))
        n = np.sum([_normal(xyz[list(mesh.elements[i])]) for i in strip], axis=0)
        up = [j for j in sides if _normal(xyz[list(mesh.elements[j])]) @ n > 0.0]
        down = [j for j in sides if j not in up]
        if len(up) != 1 or len(down) != 1:
            raise ValueError(f"the trailing-edge bond at z = {mesh.owner_z[first]:g} joins {len(sides)} skin "
                             "elements in its bay, not one on each side")
        out.update({i: (up[0], down[0]) for i in strip})
    return out


def _mean_pressed(points: np.ndarray, depth: np.ndarray, full: float, a: np.ndarray, b: np.ndarray) -> float:
    """Mean of ``min(depth, full)`` along the run ``points`` between its points nearest ``a`` and ``b``."""
    steps = np.diff(points, axis=0)
    arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(steps, axis=1))])

    def at(p):
        t = np.clip(np.einsum("ij,ij->i", p - points[:-1], steps) / np.einsum("ij,ij->i", steps, steps), 0.0, 1.0)
        k = int(np.argmin(np.linalg.norm(points[:-1] + t[:, None] * steps - p, axis=1)))
        return arc[k] + t[k] * (arc[k + 1] - arc[k])

    s0, s1 = sorted((at(a), at(b)))
    if s1 - s0 <= 1e-9 * arc[-1]:
        return full
    # the depth crosses the stack's thickness inside a segment: a fine grid beside the run's own points
    s = np.unique(np.concatenate([np.linspace(s0, s1, 201), arc[(arc > s0) & (arc < s1)]]))
    known = np.where(np.isfinite(depth), depth, np.max(depth[np.isfinite(depth)]) + full)
    pressed = np.minimum(np.interp(s, arc, known), full)
    return float(0.5 * np.sum((pressed[1:] + pressed[:-1]) * np.diff(s)) / (s1 - s0))


def pressed_fractions(mesh, geometry) -> Dict[int, float]:
    """``{skin element: pressed / full thickness}`` where the skins ahead of the trailing edge overlap.

    Read from the kernel's section at each station that owns an element beside the bond.
    Elements with room for their whole stack are left out. Empty without ``geometry``.
    """
    if geometry is None:
        return {}
    xyz = np.asarray(mesh.nodes, dtype=float)
    stations = sorted({float(mesh.owner_z[i]) for i, s in enumerate(mesh.surface) if s == BOND})
    rows: Dict[float, List[int]] = {z: [] for z in stations}
    for i, surface in enumerate(mesh.surface):
        if surface == "skin" and float(mesh.owner_z[i]) in rows:
            rows[float(mesh.owner_z[i])].append(i)
    out: Dict[int, float] = {}
    for z in stations:
        graph = geometry.section_at(z).shell_graph()
        runs = {}
        for r in graph.loop:
            depth = np.asarray(getattr(r, "available_depth_m", ()), dtype=float)
            if len(depth) == len(r.points) and np.any(np.isfinite(depth)):
                runs[r.name] = (np.asarray(r.points, dtype=float)[:, :2], depth)
        for i in rows[z]:
            if mesh.partition[i] not in runs:
                continue
            points, depth = runs[mesh.partition[i]]
            p = xyz[list(mesh.elements[i])]
            row = p[np.abs(p[:, 2] - z) <= 1e-6 * max(1.0, abs(z))]
            full = float(sum(mesh.layer_thicknesses[i]))
            if len(row) != 2 or np.nanmin(depth) >= full:
                continue
            fraction = _mean_pressed(points, depth, full, row[0, :2], row[1, :2]) / full
            if fraction < 1.0 - 1e-9:
                out[i] = fraction
    return out


def with_trailing_edge(mesh, geometry, laminate_for: Callable[[int, float], Laminate],
                       exclude=()) -> Callable[[int, float], Laminate]:
    """``laminate_for(i, z)`` with the trailing-edge rule applied over the caller's own.

    ``laminate_for`` is asked for whole skin stacks only, never for the bond. A mesh with
    no bond, or whose bond is excluded, gives ``laminate_for`` back as it is.
    """
    linear = getattr(mesh, "linear", mesh)
    if BOND in exclude:
        return laminate_for
    sides = bond_sides(linear)
    if not sides:
        return laminate_for
    fractions = pressed_fractions(linear, geometry)
    made: Dict[Tuple, Tuple] = {}  # the source laminates are kept with the result, so an id stays theirs

    def laminate(i: int, z: float) -> Laminate:
        if i in sides:
            top, bottom = (laminate_for(j, z) for j in sides[i])
            h = float(linear.thickness[i])
            key: Tuple = (id(top), id(bottom), round(h, 12))
            if key not in made:
                made[key] = (pressed_bond_laminate(top, bottom, h), top, bottom)
            return made[key][0]
        lam = laminate_for(i, z)
        if i in fractions:
            key = (id(lam), round(fractions[i], 12))
            if key not in made:
                made[key] = (pressed_skin_laminate(lam, fractions[i]), lam)
            return made[key][0]
        return lam

    return laminate


__all__ = ["bond_sides", "pressed_bond_laminate", "pressed_fractions", "pressed_skin_laminate", "with_trailing_edge"]
