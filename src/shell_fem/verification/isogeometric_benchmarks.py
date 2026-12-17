"""The shell obstacle course on the isogeometric Kirchhoff-Love and Reissner-Mindlin patches.

Each problem matches its counterpart in :mod:`shell_fem.verification.shell_benchmarks`
(geometry, material, supports, load and the quantity reported), on one spline patch
of ``degree`` with n x n knot spans over the exact surface. The element names
``"iga2"``, ``"iga3"`` and ``"iga4"`` route the obstacle-course functions here, so
``locking_sweep`` and the examples run the patch beside the finite elements; extra
keyword arguments (``membrane="standard"``, ``material_axis``) go to the patch. The names
``"iga2_rm"``, ``"iga3_rm"``, ... run the Reissner-Mindlin patch on the same problems;
each function's first argument is the element name, or a bare degree for the
Kirchhoff-Love patch.
``distortion`` maps the parameter square onto itself unevenly (the shift that
distorts a finite element mesh, zero on the edges and at the centre, with the parameter
lines kept normal to the edges, see ``_distort_square``), so the knot spans no longer
follow the lines of curvature while the geometry stays exact.

Kirchhoff-Love theory has no transverse shear, so the converged values sit a little
below the Reissner-Mindlin references: Scordelis-Lo converges to 0.3006 (Kiendl et
al. 2009) against the 0.3024 the obstacle course quotes, a ratio of 0.994.
"""

from __future__ import annotations

import re
from typing import Optional, Tuple, Union

import numpy as np

from shell_fem.processing.isogeometric import KirchhoffLovePatch, ParametricSurface, ReissnerMindlinPatch

_NAME = re.compile(r"^iga([2-9])(_rm)?$")


def iga_degree(element: str) -> Optional[int]:
    """The spline degree of an ``"iga<p>"`` or ``"iga<p>_rm"`` element name, or None for a finite element."""
    m = _NAME.match(element)
    return int(m.group(1)) if m else None


def iga_shear_deformable(element: str) -> bool:
    """Whether an element name is the Reissner-Mindlin patch (``"iga<p>_rm"``)."""
    m = _NAME.match(element)
    return bool(m and m.group(2))


def _patch(element: Union[int, str], surface, laminate, spans, **options):
    """The patch an element name stands for; a bare degree is the Kirchhoff-Love patch."""
    if isinstance(element, str):
        degree = iga_degree(element)
        if degree is None:
            raise ValueError(f"'{element}' is not an isogeometric element name (iga<p> or iga<p>_rm)")
        if iga_shear_deformable(element):
            return ReissnerMindlinPatch(surface, laminate, spans, degree, **options)
        return KirchhoffLovePatch(surface, laminate, spans, degree, **options)
    return KirchhoffLovePatch(surface, laminate, spans, int(element), **options)


def _distort_square(point, ds: float, dt: float):
    """``point`` on s + ds sin(2 pi s) sin^2(pi t), t + dt sin^2(pi s) sin(2 pi t).

    The finite element meshes' shift (``builders._distort``) with the cross terms
    squared, so that it still vanishes on the edges and at the centre and the parameter
    lines also still cross each edge at the angle they did: the patch's symmetry ties
    (second row of control points to the first) hold the slope across an edge along
    that parameter line, which must stay normal to a symmetry plane.
    """

    def distorted(s, t):
        return point(s + ds * np.sin(2.0 * np.pi * s) * np.sin(np.pi * t) ** 2,
                     t + dt * np.sin(np.pi * s) ** 2 * np.sin(2.0 * np.pi * t))

    return distorted


def _surface(point, distortion: float, n) -> ParametricSurface:
    if distortion:
        nu, nv = (int(n), int(n)) if isinstance(n, (int, np.integer)) else (int(n[0]), int(n[1]))
        point = _distort_square(point, distortion / nu, distortion / nv)
    return ParametricSurface(point)


def scordelis_lo(degree: Union[int, str], n: int, laminate, distortion: float = 0.0, **options) -> Tuple[float, int]:
    R, L = 25.0, 50.0

    def point(s, t):
        phi = np.radians(50.0 + 80.0 * s)
        return np.array([t * L, R * np.cos(phi), R * np.sin(phi)])

    patch = _patch(degree, _surface(point, distortion, n), laminate, n, **options)
    patch.fix("t0", ("y", "z")).fix("t1", ("y", "z")).fix_point(0.0, 0.0, ("x",))
    patch.add_area_load((0.0, 0.0, -90.0))
    return -float(patch.solve().displacement(0.0, 0.5)[2]), patch.n_dof


def pinched_cylinder(degree: Union[int, str], n: int, laminate, distortion: float = 0.0, **options) -> Tuple[float, int]:
    R, L = 300.0, 600.0

    def point(s, t):
        phi = 0.5 * np.pi * s
        return np.array([t * L / 2, R * np.cos(phi), R * np.sin(phi)])

    patch = _patch(degree, _surface(point, distortion, n), laminate, n, **options)
    patch.fix("t0", ("y", "z")).symmetry("t1", "x").symmetry("s0", "z").symmetry("s1", "y")
    patch.add_point_load(1.0, 1.0, (0.0, 0.0, -0.25))
    return -float(patch.solve().displacement(1.0, 1.0)[2]), patch.n_dof


def pinched_hemisphere(degree: Union[int, str], n: int, laminate, distortion: float = 0.0, **options) -> Tuple[float, int]:
    R, theta0 = 10.0, np.radians(18.0)

    def point(s, t):
        phi = 0.5 * np.pi * s
        theta = theta0 + (0.5 * np.pi - theta0) * t
        return np.array([R * np.sin(theta) * np.cos(phi), R * np.sin(theta) * np.sin(phi), R * np.cos(theta)])

    patch = _patch(degree, _surface(point, distortion, n), laminate, n, **options)
    patch.symmetry("s0", "y").symmetry("s1", "x").fix_point(0.0, 1.0, ("z",))
    patch.add_point_load(0.0, 1.0, (1.0, 0.0, 0.0)).add_point_load(1.0, 1.0, (0.0, -1.0, 0.0))
    return float(patch.solve().displacement(0.0, 1.0)[0]), patch.n_dof


def simply_supported_plate(degree: Union[int, str], n: int, laminate, span: float, pressure: float, distortion: float = 0.0,
                           **options) -> Tuple[float, int]:
    def point(s, t):
        return np.array([s * span, t * span, 0.0])

    patch = _patch(degree, _surface(point, distortion, n), laminate, n, **options)
    for edge in ("s0", "s1", "t0", "t1"):
        patch.fix(edge)  # w = 0; the in-plane hold does not touch w on a flat symmetric plate
        if isinstance(patch, ReissnerMindlinPatch):  # the hard support: no rotation along the edge
            patch.fix(edge, ("rx",) if edge in ("s0", "s1") else ("ry",))
    patch.add_pressure(pressure)
    return float(patch.solve().displacement(0.5, 0.5)[2]), patch.n_dof


def hyperboloid(degree: Union[int, str], n: int, laminate, ends: str, pressure: float, distortion: float = 0.0,
                **options) -> Tuple[float, int]:
    def point(s, t):
        theta, y = 0.5 * np.pi * s, t
        r = np.sqrt(1.0 + y * y)
        return np.array([r * np.cos(theta), y, r * np.sin(theta)])

    def traction(x):  # p0 cos(2 theta) along the unit normal, grad(x^2 + z^2 - y^2)
        normal = np.array([x[0], -x[1], x[2]])
        return pressure * np.cos(2.0 * np.arctan2(x[2], x[0])) * normal / np.linalg.norm(normal)

    patch = _patch(degree, _surface(point, distortion, n), laminate, n, **options)
    patch.symmetry("s0", "z").symmetry("s1", "x").symmetry("t0", "y")
    if ends == "clamped":
        patch.clamp("t1")
    patch.add_area_load(traction)
    return 8.0 * patch.solve().external_work, patch.n_dof


def twisted_beam(degree: Union[int, str], n: int, laminate, direction: str, **options) -> Tuple[float, int]:
    L, width = 12.0, 1.1

    def point(s, t):
        y = (s - 0.5) * width
        twist = 0.5 * np.pi * t
        return np.array([t * L, y * np.cos(twist), y * np.sin(twist)])

    patch = _patch(degree, ParametricSurface(point), laminate, (max(1, n // 6), n), **options)
    patch.clamp("t0")
    k = 2 if direction == "in_plane" else 1
    patch.add_edge_load("t1", [1.0 if c == k else 0.0 for c in range(3)])
    return float(patch.solve().displacement(0.5, 1.0)[k]), patch.n_dof


__all__ = ["hyperboloid", "iga_degree", "iga_shear_deformable", "pinched_cylinder", "pinched_hemisphere", "scordelis_lo",
           "simply_supported_plate", "twisted_beam"]
