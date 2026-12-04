"""The shell obstacle course on the isogeometric Kirchhoff-Love patch.

Each problem matches its counterpart in :mod:`shell_fem.verification.shell_benchmarks`
(geometry, material, supports, load and the quantity reported), on one spline patch
of ``degree`` with n x n knot spans over the exact surface. The element names
``"iga2"``, ``"iga3"`` and ``"iga4"`` route the obstacle-course functions here, so
``locking_sweep`` and the examples run the patch beside the finite elements; extra
keyword arguments (``membrane="standard"``, ``material_axis``) go to the patch.

Kirchhoff-Love theory has no transverse shear, so the converged values sit a little
below the Reissner-Mindlin references: Scordelis-Lo converges to 0.3006 (Kiendl et
al. 2009) against the 0.3024 the obstacle course quotes, a ratio of 0.994.
"""

from __future__ import annotations

import re
from typing import Optional, Tuple

import numpy as np

from shell_fem.processing.isogeometric import KirchhoffLovePatch, ParametricSurface

_NAME = re.compile(r"^iga([2-9])$")


def iga_degree(element: str) -> Optional[int]:
    """The spline degree of an ``"iga<p>"`` element name, or None for a finite element."""
    m = _NAME.match(element)
    return int(m.group(1)) if m else None


def scordelis_lo(degree: int, n: int, laminate, **options) -> Tuple[float, int]:
    R, L = 25.0, 50.0

    def point(s, t):
        phi = np.radians(50.0 + 80.0 * s)
        return np.array([t * L, R * np.cos(phi), R * np.sin(phi)])

    patch = KirchhoffLovePatch(ParametricSurface(point), laminate, n, degree, **options)
    patch.fix("t0", ("y", "z")).fix("t1", ("y", "z")).fix_point(0.0, 0.0, ("x",))
    patch.add_area_load((0.0, 0.0, -90.0))
    return -float(patch.solve().displacement(0.0, 0.5)[2]), patch.n_dof


def pinched_cylinder(degree: int, n: int, laminate, **options) -> Tuple[float, int]:
    R, L = 300.0, 600.0

    def point(s, t):
        phi = 0.5 * np.pi * s
        return np.array([t * L / 2, R * np.cos(phi), R * np.sin(phi)])

    patch = KirchhoffLovePatch(ParametricSurface(point), laminate, n, degree, **options)
    patch.fix("t0", ("y", "z")).symmetry("t1", "x").symmetry("s0", "z").symmetry("s1", "y")
    patch.add_point_load(1.0, 1.0, (0.0, 0.0, -0.25))
    return -float(patch.solve().displacement(1.0, 1.0)[2]), patch.n_dof


def pinched_hemisphere(degree: int, n: int, laminate, **options) -> Tuple[float, int]:
    R, theta0 = 10.0, np.radians(18.0)

    def point(s, t):
        phi = 0.5 * np.pi * s
        theta = theta0 + (0.5 * np.pi - theta0) * t
        return np.array([R * np.sin(theta) * np.cos(phi), R * np.sin(theta) * np.sin(phi), R * np.cos(theta)])

    patch = KirchhoffLovePatch(ParametricSurface(point), laminate, n, degree, **options)
    patch.symmetry("s0", "y").symmetry("s1", "x").fix_point(0.0, 1.0, ("z",))
    patch.add_point_load(0.0, 1.0, (1.0, 0.0, 0.0)).add_point_load(1.0, 1.0, (0.0, -1.0, 0.0))
    return float(patch.solve().displacement(0.0, 1.0)[0]), patch.n_dof


def twisted_beam(degree: int, n: int, laminate, direction: str, **options) -> Tuple[float, int]:
    L, width = 12.0, 1.1

    def point(s, t):
        y = (s - 0.5) * width
        twist = 0.5 * np.pi * t
        return np.array([t * L, y * np.cos(twist), y * np.sin(twist)])

    patch = KirchhoffLovePatch(ParametricSurface(point), laminate, (max(1, n // 6), n), degree, **options)
    patch.clamp("t0")
    k = 2 if direction == "in_plane" else 1
    patch.add_edge_load("t1", [1.0 if c == k else 0.0 for c in range(3)])
    return float(patch.solve().displacement(0.5, 1.0)[k]), patch.n_dof


__all__ = ["iga_degree", "pinched_cylinder", "pinched_hemisphere", "scordelis_lo", "twisted_beam"]
