"""Structured mesh builders for plates and cylindrical panels.

Builders create the nodes and elements of simple geometries and record named node
sets for the edges, so boundary conditions and line loads can be applied by name.
General geometry is meshed with Gmsh (``laminate_gmsh``).

``element`` selects the element type: ``"quad8_curved"`` (curved 8-node shell, the
default), ``"quad4"``, ``"quad4_curved"`` (the MITC4 degenerated shell, its nodal
directors the normals of the exact surface), ``"quad4_mitc4p"`` (the same with the MITC4+
membrane), ``"tri3"`` (each cell split along its diagonal), ``"tri3_mitc3p"`` (the same triangles as
MITC3+ shells with the exact surface's normals as directors), ``"tri3_dkt"`` (the same
triangles as Kirchhoff-Love DKT shells, which need ``CLPTModel``), ``"quad4_dkq"`` (the
Kirchhoff-Love quad, also ``CLPTModel``), ``"quad8"``
(flat 8-node), ``"quad8_mitc9"`` and ``"quad9_mitc9"`` (MITC9 tying on the curved 8- and
9-node quads) or ``"tri6"`` (curved 6-node triangles). Quadratic elements put their
mid-side nodes on the exact geometry, so the curved elements follow it.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

from laminate_constitutive_model import KinematicModel, Laminate

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from shell_fem.pre_processing.containers import FEAMesh


@dataclass
class NamedMesh:
    """A mesh with named node and element sets."""

    mesh: "FEAMesh"  # noqa: F821
    node_sets: Dict[str, List[int]] = field(default_factory=dict)
    element_sets: Dict[str, List[int]] = field(default_factory=dict)

    def nodes(self, name: str) -> List[int]:
        try:
            return self.node_sets[name]
        except KeyError as exc:
            raise KeyError(f"No node set '{name}'. Available: {', '.join(self.node_sets)}") from exc

    def elements(self, name: str) -> List[int]:
        try:
            return self.element_sets[name]
        except KeyError as exc:
            raise KeyError(f"No element set '{name}'. Available: {', '.join(self.element_sets)}") from exc


ELEMENT_CHOICES = ("quad4", "quad4_curved", "quad4_mitc4p", "quad4_dkq", "tri3", "tri3_dkt", "tri3_mitc3p", "quad8", "quad8_curved",
                   "quad8_mitc9", "quad9_mitc9", "tri6")


def _surface_normal(point: Callable[[float, float], np.ndarray], s: float, t: float, h: float = 1e-6) -> np.ndarray:
    """Unit normal of the mapped surface at (s, t), by differences kept inside [0, 1]^2."""
    s0, s1 = max(s - h, 0.0), min(s + h, 1.0)
    t0, t1 = max(t - h, 0.0), min(t + h, 1.0)
    a_s = (np.asarray(point(s1, t)) - np.asarray(point(s0, t))) / (s1 - s0)
    a_t = (np.asarray(point(s, t1)) - np.asarray(point(s, t0))) / (t1 - t0)
    n = np.cross(a_s, a_t)
    return n / np.linalg.norm(n)


def _distort(point: Callable[[float, float], np.ndarray], ds: float, dt: float) -> Callable[[float, float], np.ndarray]:
    """``point`` on the parameters s + ds sin(2 pi s) sin(pi t), t + dt sin(pi s) sin(2 pi t).

    The shift vanishes on the four edges and at the centre, so edge node sets, load
    points and symmetry planes are unchanged, while interior quads turn into general
    quadrilaterals: on a curved surface they are warped, which a mesh along the
    lines of curvature never is.
    """

    def distorted(s: float, t: float) -> np.ndarray:
        return point(s + ds * np.sin(2.0 * np.pi * s) * np.sin(np.pi * t),
                     t + dt * np.sin(np.pi * s) * np.sin(2.0 * np.pi * t))

    return distorted


def structured_mesh(
    nu: int,
    nv: int,
    point: Callable[[float, float], np.ndarray],
    laminate: Laminate,
    kinematics: KinematicModel,
    element: str,
    edge_names: Tuple[str, str, str, str],
    element_options: Optional[dict] = None,
    periodic_u: bool = False,
    distortion: float = 0.0,
) -> NamedMesh:
    """Mesh the parameter square [0, 1]^2 mapped by ``point(s, t)``; edges named (s=0, s=1, t=0, t=1).

    ``periodic_u`` closes the mesh in s (s = 1 is s = 0), for full barrels; the s
    edges then have no names. ``distortion`` moves the interior nodes off the
    parameter lines, by up to that fraction of an element; the boundary nodes and
    the centre stay where they are. ``element_options`` go to every element.
    """
    element_options = element_options or {}
    if distortion:
        if periodic_u:
            raise ValueError("a closed mesh cannot be distorted")
        point = _distort(point, distortion / nu, distortion / nv)
    from shell_fem.pre_processing.containers import FEAMesh

    if nu < 1 or nv < 1:
        raise ValueError("the number of elements in each direction must be >= 1")
    if element not in ELEMENT_CHOICES:
        raise ValueError(f"element must be one of {', '.join(ELEMENT_CHOICES)}")
    if periodic_u and nu < 3:
        raise ValueError("a closed mesh needs at least 3 elements around")
    mesh = FEAMesh()
    quadratic = element in ("quad8", "quad8_curved", "quad8_mitc9", "quad9_mitc9", "tri6")
    step = 2 if quadratic else 1
    imax, jmax = step * nu, step * nv
    grid: Dict[Tuple[int, int], int] = {}
    node = 1
    for j in range(jmax + 1):
        for i in range(imax + (0 if periodic_u else 1)):
            if element in ("quad8", "quad8_curved", "quad8_mitc9") and i % 2 == 1 and j % 2 == 1:
                continue  # serendipity: no centre node
            mesh.add_node(node, point(i / imax, j / jmax))
            grid[(i, j)] = node
            node += 1

    def g(i, j):
        return grid[(i % imax if periodic_u else i, j)]

    element_type = element if element in ("quad4_curved", "quad4_mitc4p", "quad8_curved", "quad8_mitc9",
                                          "quad9_mitc9", "tri3_dkt", "tri3_mitc3p", "quad4_dkq") else None
    normals: Dict[Tuple[int, int], np.ndarray] = {}
    if element in ("quad4_curved", "quad4_mitc4p", "tri3_mitc3p"):  # curvature from the exact surface's normals
        normals = {(i, j): _surface_normal(point, i / imax, j / jmax) for (i, j) in grid}
    eid = 1
    for j in range(nv):
        for i in range(nu):
            if quadratic:
                a, b = 2 * i, 2 * j
                if element == "tri6":
                    mesh.add_element(eid, [g(a, b), g(a + 2, b), g(a + 2, b + 2), g(a + 1, b), g(a + 2, b + 1),
                                           g(a + 1, b + 1)], laminate, kinematics, **element_options)
                    mesh.add_element(eid + 1, [g(a, b), g(a + 2, b + 2), g(a, b + 2), g(a + 1, b + 1),
                                               g(a + 1, b + 2), g(a, b + 1)], laminate, kinematics, **element_options)
                    eid += 2
                else:
                    conn = [g(a, b), g(a + 2, b), g(a + 2, b + 2), g(a, b + 2),
                            g(a + 1, b), g(a + 2, b + 1), g(a + 1, b + 2), g(a, b + 1)]
                    if element == "quad9_mitc9":
                        conn.append(g(a + 1, b + 1))
                    mesh.add_element(eid, conn, laminate, kinematics, element_type=element_type, **element_options)
                    eid += 1
                continue
            n1, n2, n3, n4 = g(i, j), g(i + 1, j), g(i + 1, j + 1), g(i, j + 1)
            if element in ("quad4_curved", "quad4_mitc4p"):
                cells = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)]
                directors = [normals[(c % imax if periodic_u else c, d)] for c, d in cells]
                mesh.add_element(eid, (n1, n2, n3, n4), laminate, kinematics, element_type=element_type,
                                 directors=directors, **element_options)
                eid += 1
            elif element in ("quad4", "quad4_dkq"):
                mesh.add_element(eid, (n1, n2, n3, n4), laminate, kinematics, element_type=element_type,
                                 **element_options)
                eid += 1
            elif element == "tri3_mitc3p":
                c = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)]
                dirs = [normals[(a % imax if periodic_u else a, b)] for a, b in c]
                mesh.add_element(eid, (n1, n2, n3), laminate, kinematics, element_type=element_type,
                                 directors=[dirs[0], dirs[1], dirs[2]], **element_options)
                mesh.add_element(eid + 1, (n1, n3, n4), laminate, kinematics, element_type=element_type,
                                 directors=[dirs[0], dirs[2], dirs[3]], **element_options)
                eid += 2
            else:
                mesh.add_element(eid, (n1, n2, n3), laminate, kinematics, element_type=element_type, **element_options)
                mesh.add_element(eid + 1, (n1, n3, n4), laminate, kinematics, element_type=element_type,
                                 **element_options)
                eid += 2
    sets = {}
    if not periodic_u:
        sets[edge_names[0]] = [n for (i, j), n in grid.items() if i == 0]
        sets[edge_names[1]] = [n for (i, j), n in grid.items() if i == imax]
    sets[edge_names[2]] = [n for (i, j), n in grid.items() if j == 0]
    sets[edge_names[3]] = [n for (i, j), n in grid.items() if j == jmax]
    sets["all"] = list(grid.values())
    return NamedMesh(mesh, sets, {"all": mesh.element_ids})


def __getattr__(name: str):
    """``_structured``, the private name of ``structured_mesh`` until 0.3.0 (removed in 0.4.0)."""
    if name == "_structured":
        warnings.warn("_structured is now shell_fem.structured_mesh; the old name goes in 0.4.0", DeprecationWarning,
                      stacklevel=2)
        return structured_mesh
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


@dataclass
class RectangularPlateBuilder:
    """nx-by-ny plate in the plane z = origin_z; node ids start at 1, row by row.

    Edge node sets: ``left`` (x = x0), ``right``, ``bottom`` (y = y0) and ``top``.
    """

    length_x: float
    length_y: float
    nx: int
    ny: int
    origin: Sequence[float] = (0.0, 0.0, 0.0)
    element: str = "quad8_curved"

    def build_named(self, laminate: Laminate, kinematics: KinematicModel, **element_options) -> NamedMesh:
        x0, y0, z0 = (list(self.origin) + [0.0, 0.0, 0.0])[:3]
        point = lambda s, t: np.array([x0 + s * self.length_x, y0 + t * self.length_y, z0])  # noqa: E731
        return structured_mesh(self.nx, self.ny, point, laminate, kinematics, self.element,
                               ("left", "right", "bottom", "top"), element_options)

    def build(self, laminate: Laminate, kinematics: KinematicModel, **element_options):
        return self.build_named(laminate, kinematics, **element_options).mesh


@dataclass
class CylindricalPanelBuilder:
    """Cylindrical panel (or full barrel) about the global x axis.

    Nodes sit at (x, R cos(phi), R sin(phi)) for x in [0, length] and phi in
    [phi_start, phi_end] (degrees). Element normals point outward. ``n_hoop`` elements
    span the arc and ``n_axial`` the length. A full 360-degree span closes the seam.

    Node sets: ``x0`` and ``x1`` (the two ends) and, for open panels, ``phi0`` and
    ``phi1`` (the straight edges). ``distortion`` moves an open panel's interior
    nodes off the grid lines (see ``structured_mesh``).
    """

    radius: float
    length: float
    n_axial: int
    n_hoop: int
    phi_start: float = 0.0
    phi_end: float = 90.0
    element: str = "quad8_curved"
    distortion: float = 0.0

    def build_named(self, laminate: Laminate, kinematics: KinematicModel, **element_options) -> NamedMesh:
        span = self.phi_end - self.phi_start
        closed = abs(abs(span) - 360.0) < 1e-9
        if closed:
            return self._closed(laminate, kinematics, element_options)

        def point(s, t):
            phi = np.radians(self.phi_start + s * span)
            return np.array([t * self.length, self.radius * np.cos(phi), self.radius * np.sin(phi)])

        named = structured_mesh(self.n_hoop, self.n_axial, point, laminate, kinematics, self.element,
                                ("phi0", "phi1", "x0", "x1"), element_options, distortion=self.distortion)
        return named

    def _closed(self, laminate, kinematics, element_options) -> NamedMesh:
        def point(s, t):
            phi = np.radians(self.phi_start + 360.0 * s)
            return np.array([t * self.length, self.radius * np.cos(phi), self.radius * np.sin(phi)])

        return structured_mesh(self.n_hoop, self.n_axial, point, laminate, kinematics, self.element,
                               ("phi0", "phi1", "x0", "x1"), element_options, periodic_u=True)

    def build(self, laminate: Laminate, kinematics: KinematicModel, **element_options):
        return self.build_named(laminate, kinematics, **element_options).mesh
