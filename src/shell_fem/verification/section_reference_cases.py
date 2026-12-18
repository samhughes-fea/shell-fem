"""Reference cases for the generalised section model (roadmap D9, R1 to R7).

The anisotropic-section-model compares its sectional answers with shell models of
the same structures. Each case here is one such structure with its loads, solved
with shell elements and checked on this side by mesh convergence and, where one
exists, a closed form. The numbers are compared by the section model, never read
by it as inputs (SCOPE.md).

**R1: short cantilever boxes under pressure, gravity and rotation.** A rectangular
box of width b (x), height h (y), wall t and length L (z), clamped at z = 0 and open
at the tip, with aluminium walls. It is short (L = 3b) so that the clamp's restraint of
warping and of the Poisson contraction is part of the answer.

=====================  ==========================================  ===================================================
case                   load                                        measured, and its check
=====================  ==========================================  ===================================================
``box_gravity``        gravity along -y                            tip deflection; beam theory, mesh convergence
``box_centrifugal``    rotation about the y axis through the root  tip extension; rho Omega^2 L^3 / (3 E)
``box_pressure``       internal pressure on the four walls         bulge of the wide wall at mid-span; mesh convergence
``tube_pressure``      internal pressure on a circular tube        radial growth at the tip; p R^2 / (E t)
=====================  ==========================================  ===================================================

Section motion is the mean of the four corners, which move with the webs; the mean
over every node of a section also holds the sag of the walls between the corners,
which under gravity is a fifth of the tip deflection of this box.

``box_gravity`` is set beside the Timoshenko cantilever, g rho A (L^4 / (8 EI) +
L^2 / (2 kGA)) with the thin-wall EI and the two webs as shear area. The shell is 5%
more flexible at this length (shear lag in the flanges) and within 0.05% at L = 12b.
``box_centrifugal`` is 2.4% stiffer than the bar formula through Poisson's ratio and
equal to it at nu = 0. ``box_pressure`` has no closed form (the walls bend as plates between the
corners): its check is the grid convergence index of three meshes.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Dict, Sequence

import numpy as np

from laminate_constitutive_model.laminate_kinematics import FSDTModel
from shell_fem.pre_processing.load_library.load_case import LoadCase
from shell_fem.pre_processing.mesh_library.blade import BladeMesh
from shell_fem.pre_processing.mesh_library.builders import _structured
from shell_fem.processing.diagnostics.gci import GCIResult, grid_convergence_index
from shell_fem.simulation_runner.blade.blade_static_simulation import BladeStaticRunner
from shell_fem.verification import blade_benchmarks as _tube
from shell_fem.verification.shell_benchmarks import BenchmarkResult, isotropic_laminate

#: Width, height, wall thickness and length of the R1 box (m).
BOX = dict(width=0.4, height=0.2, thickness=0.008, length=1.2)
E, NU, RHO = 70.0e9, 0.3, 2700.0
GRAVITY = 9.81

#: Bulge of the wide wall at mid-span per unit internal pressure (m/Pa), the Richardson limit of
#: Quad8 on n = 2, 4 and 8.
BOX_PRESSURE_BULGE = 4.02548e-8


@dataclass(frozen=True)
class BoxSection:
    """Thin-wall properties of the rectangular box about its centre (mid-surface dimensions)."""

    width: float
    height: float
    thickness: float

    @property
    def area(self) -> float:
        return 2.0 * (self.width + self.height) * self.thickness

    @property
    def second_moment_x(self) -> float:
        """Second moment about the x axis, for bending in y, from the two flanges at +-h/2 and the two webs."""
        b, h, t = self.width, self.height, self.thickness
        return 2.0 * b * t * (h / 2.0) ** 2 + 2.0 * t * h ** 3 / 12.0

    @property
    def shear_area_y(self) -> float:
        """The two webs, which carry the shear force along y."""
        return 2.0 * self.height * self.thickness


def box_blade(element: str = "quad8", n: int = 4, width: float = BOX["width"], height: float = BOX["height"],
              thickness: float = BOX["thickness"], length: float = BOX["length"], laminate=None,
              **element_options) -> BladeMesh:
    """The cantilever box along z as a ``BladeMesh``, centred on the z axis.

    Each wall has elements of about the same size: ``n`` across the height, ``n`` times
    width / height across the width and ``n`` times length / height along the span
    (rounded). The mesh runs anticlockwise seen from +z, so element normals point
    out and a negative pressure acts from inside. Sets: nodes ``root`` and ``tip``;
    elements ``skin`` (all), ``top``, ``bottom``, ``left`` and ``right``.
    """
    lam = laminate if laminate is not None else isotropic_laminate(E, NU, thickness, density=RHO)
    nw, nh = max(1, round(n * width / height)), n
    nz = max(1, round(n * length / height))
    b, h = width / 2.0, height / 2.0
    corners = np.array([[b, -h], [b, h], [-b, h], [-b, -h], [b, -h]])       # right, top, left, bottom
    counts = np.array([nh, nw, nh, nw])
    breaks = np.concatenate([[0.0], np.cumsum(counts)]) / counts.sum()

    def point(s, t):
        k = min(int(np.searchsorted(breaks, s, side="right")) - 1, 3)
        f = (s - breaks[k]) / (breaks[k + 1] - breaks[k])
        xy = (1.0 - f) * corners[k] + f * corners[k + 1]
        return np.array([xy[0], xy[1], length * t])

    named = _structured(int(counts.sum()), nz, point, lam, FSDTModel(), element, ("", "", "root", "tip"),
                        element_options, periodic_u=True)
    sets: Dict[str, list] = {"skin": list(named.element_sets["all"]), "all": list(named.element_sets["all"]),
                             "right": [], "top": [], "left": [], "bottom": []}
    tol = 1e-9 * max(width, height)
    for e in named.element_sets["all"]:
        x, y, _ = np.asarray(named.mesh.element(e).centroid)
        name = ("right" if abs(x - b) < tol else "left" if abs(x + b) < tol else "top" if abs(y - h) < tol else "bottom")
        sets[name].append(e)
    return BladeMesh(named.mesh, dict(named.node_sets), sets, (), np.linspace(0.0, length, nz + 1))


def _run(blade: BladeMesh, load: LoadCase):
    return BladeStaticRunner(blade, [load]).execute().get_results()[load.name]


def _node_at(blade: BladeMesh, target: Sequence[float]) -> int:
    mesh = blade.mesh
    point = np.asarray(target, dtype=float)
    node = min(mesh.node_ids, key=lambda k: float(np.linalg.norm(np.asarray(mesh.node_coordinates(k)) - point)))
    if np.linalg.norm(np.asarray(mesh.node_coordinates(node)) - point) > 1e-9:
        raise ValueError(f"the mesh has no node at {tuple(point)}")
    return int(node)


def corner_translation(blade: BladeMesh, result, z: float) -> np.ndarray:
    """Mean translation of the four corners of the R1 box section at the station z.

    The corners move with the webs, so this is the motion of the section as a beam.
    The mean over every node of the section (``tip_translation``) also holds the sag
    or bulge of the walls between the corners.
    """
    b, h = BOX["width"] / 2.0, BOX["height"] / 2.0
    nodes = [_node_at(blade, (x, y, z)) for x in (-b, b) for y in (-h, h)]
    return np.mean([result.solution.node_displacement(k)[:3] for k in nodes], axis=0)


def box_gravity(element: str = "quad8", n: int = 4, length: float = BOX["length"]) -> BenchmarkResult:
    """Tip deflection (downward, positive) of the box under gravity along -y, over the Timoshenko cantilever.

    The deflection is that of the corners. At the R1 length (L = 3b) the shell is 5%
    more flexible than the beam: shear lag in the wide flanges, which leaves as the
    box lengthens (1% at L = 6b, 0.05% at L = 12b; pass ``length``).
    """
    blade = box_blade(element, n, length=length)
    result = _run(blade, LoadCase("gravity").add_body_load((0.0, -GRAVITY, 0.0)))
    v = -corner_translation(blade, result, length)[1]
    s = BoxSection(BOX["width"], BOX["height"], BOX["thickness"])
    q = RHO * s.area * GRAVITY
    G = E / (2.0 * (1.0 + NU))
    return BenchmarkResult("box_gravity", element, n, blade.mesh.n_dof, float(v),
                           q * length ** 4 / (8.0 * E * s.second_moment_x)
                           + q * length ** 2 / (2.0 * G * s.shear_area_y))


def box_centrifugal(element: str = "quad8", n: int = 4, omega: float = 20.0, poisson: float = NU) -> BenchmarkResult:
    """Tip extension of the box rotating about the y axis through the root, over rho Omega^2 L^3 / (3 E).

    The bar formula has no Poisson effect; with ``poisson=0`` the shell matches it to
    1e-6. At 0.3 the shell is 2.4% stiffer: the load's component across the section
    stretches the walls sideways, which shortens them along the span, and the clamp
    holds the root section's shape.
    """
    laminate = isotropic_laminate(E, poisson, BOX["thickness"], density=RHO)
    blade = box_blade(element, n, laminate=laminate)
    load = LoadCase("rotation").add_centrifugal(omega, origin=(0.0, 0.0, 0.0), axis=(0.0, 1.0, 0.0))
    w = corner_translation(blade, _run(blade, load), BOX["length"])[2]
    return BenchmarkResult("box_centrifugal", element, n, blade.mesh.n_dof, float(w),
                           RHO * omega ** 2 * BOX["length"] ** 3 / (3.0 * E))


def _bulge(blade: BladeMesh, result, z: float) -> float:
    """Outward displacement of the middle of the top wall at the station z, relative to the corners."""
    centre = result.solution.node_displacement(_node_at(blade, (0.0, BOX["height"] / 2.0, z)))[1]
    return float(centre - corner_translation(blade, result, z)[1])


def box_pressure(element: str = "quad8", n: int = 4, pressure: float = 1.0e4) -> BenchmarkResult:
    """Bulge of the wide wall at mid-span under internal pressure, over ``BOX_PRESSURE_BULGE``.

    The bulge is the outward displacement of the middle of the top wall relative to
    the corners. There is no closed form; the reference is the Richardson limit of
    the Quad8 meshes n = 2, 4 and 8 (``box_convergence``), per unit pressure.
    """
    blade = box_blade(element, n)
    result = _run(blade, LoadCase("pressure").add_pressure(pressure))
    return BenchmarkResult("box_pressure", element, n, blade.mesh.n_dof,
                           _bulge(blade, result, BOX["length"] / 2.0), BOX_PRESSURE_BULGE * pressure)


def tube_pressure(element: str = "quad8_curved", n_around: int = 16, n_span: int = 20,
                  pressure: float = 1.0e5) -> BenchmarkResult:
    """Radial growth at the free tip of the open tube of ``blade_benchmarks`` under internal pressure, over p R^2 / (E t)."""
    blade = _tube.tube_blade(element, n_around, n_span)
    result = _run(blade, LoadCase("pressure").add_pressure(pressure))
    mesh = blade.mesh
    growth = np.mean([float(np.dot(result.solution.node_displacement(k)[:2], np.asarray(mesh.node_coordinates(k))[:2]))
                      / _tube.R for k in blade.node_sets["tip"]])
    return BenchmarkResult("tube_pressure", element, n_span, mesh.n_dof, float(growth),
                           pressure * _tube.R ** 2 / (_tube.E * _tube.T))


def box_convergence(case: str, element: str = "quad8", ns: Sequence[int] = (8, 4, 2)) -> GCIResult:
    """Grid convergence index of a box case over three meshes, fine first (``ns`` elements across the height)."""
    if case not in ("box_gravity", "box_centrifugal", "box_pressure"):
        raise ValueError("case must be box_gravity, box_centrifugal or box_pressure")
    return grid_convergence_index([BOX["height"] / m for m in ns], [PROBLEMS[case](element, m).value for m in ns])


PROBLEMS: Dict[str, Callable[..., BenchmarkResult]] = {"box_gravity": box_gravity, "box_centrifugal": box_centrifugal, "box_pressure": box_pressure,
            "tube_pressure": tube_pressure}

__all__ = ["BOX", "BOX_PRESSURE_BULGE", "BoxSection", "PROBLEMS", "box_blade", "corner_translation", "box_centrifugal", "box_convergence", "box_gravity",
           "box_pressure", "tube_pressure"]
