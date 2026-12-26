"""Geometrically nonlinear benchmarks of Sze, Liu and Lo (2004).

Each function builds one problem for an element type and mesh, runs
``GeometricNonlinearRunner`` and returns a ``NonlinearBenchmark`` with the computed
load-deflection path and the reference points:

==========================  =========================================  ==============================
problem                     what it tests                              reference
==========================  =========================================  ==============================
``cantilever_end_moment``   rolls a strip into a full ring (2 pi);     closed form (circular arc)
                            pure large rotation, no strain growth
``cantilever_end_shear``    large deflection of a strip under a dead   the elastica (computed here)
                            tip force                                  and Sze et al. Table 2a
``slit_annular_plate``      large out-of-plane twist of a slit ring,   Sze et al. Table 4a
                            coupled bending and torsion
``pinched_hemisphere``      large inextensional bending of a doubly    Sze et al. Table 5a
                            curved shell with rigid-body rotations
``hinged_roof``             snap-through of a shallow cylindrical      Sze et al. Table 9a
                            roof, traced by displacement control
``hinged_roof_arc_length``  the same roof at h = 6.35: snap-through    Sze et al. Table 9d
                            and snap-back, traced by arc length
==========================  =========================================  ==============================

The materials are isotropic single-ply laminates under FSDT, in each problem's own
consistent units. Sze et al. computed their reference paths with ABAQUS S4R on
fine meshes (16 x 1 for the cantilevers, 10 x 80 for the slit plate, 16 x 16 for
the hemisphere and the roof).

Reference: K. Y. Sze, X. H. Liu and S. H. Lo, "Popular benchmark problems for
geometric nonlinear analysis of shells", Finite Elements in Analysis and Design 40
(2004) 1551-1569.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any, Dict, Mapping, Sequence, Tuple

import numpy as np

from laminate_constitutive_model.laminate_kinematics import FSDTModel
from shell_fem.pre_processing.containers.boundary_conditions import BoundaryConditions
from shell_fem.pre_processing.containers.mesh import DOF
from shell_fem.pre_processing.load_library.load_case import LoadCase
from shell_fem.pre_processing.mesh_library.builders import NamedMesh, _structured
from shell_fem.simulation_runner.nonlinear.geometric_nonlinear_simulation import (
    GeometricNonlinearRunner,
    NonlinearStaticResults,
)
from shell_fem.verification.shell_benchmarks import isotropic_laminate

__all__ = [
    "ArcLengthBenchmark", "NonlinearBenchmark", "cantilever_end_moment", "cantilever_end_shear",
    "elastica_tip", "hinged_roof", "hinged_roof_arc_length", "path_distances", "pinched_hemisphere",
    "roof_load_at", "slit_annular_plate",
]

if TYPE_CHECKING:
    from shell_fem.simulation_runner.nonlinear.arc_length_simulation import ArcLengthResults

# Sze, Liu and Lo (2004): (fraction of the maximum load, monitored displacements)
SZE_END_SHEAR = {0.25: (0.563, 3.015), 0.5: (1.604, 4.933), 1.0: (3.286, 6.698)}  # Table 2a: -U_tip, W_tip
SZE_SLIT_PLATE = {0.1: (4.277, 5.876), 0.3: (8.340, 11.213), 0.5: (10.468, 13.768),
                  1.0: (13.891, 17.528)}  # Table 4a: W_A (inner), W_B (outer)
SZE_HEMISPHERE = {0.05: (0.855, 0.955), 0.25: (2.596, 3.833), 0.5: (3.406, 5.902),
                  1.0: (4.067, 8.178)}  # Table 5a: outward V_A, inward -U_B
SZE_ROOF = ((0.0877, 0.693), (0.3473, 3.087), (0.5647, 5.802), (0.7421, 11.293), (0.3245, 16.590),
            (0.1729, 19.852), (0.3871, 24.049), (0.8549, 27.964), (1.0835, 29.374))  # Table 9a: (P/Pmax, -W_C)


@dataclass
class NonlinearBenchmark:
    """A computed load-deflection path and the reference points it is checked against.

    ``load`` and every column of ``values`` start at the undeformed state.
    ``reference`` maps a load (in the problem's units) to the reference values of the
    same columns.
    """

    problem: str
    element: str
    n_dof: int
    columns: Tuple[str, ...]
    load: np.ndarray
    values: np.ndarray  # (n_points, n_columns)
    reference: Mapping[float, Sequence[float]]
    results: NonlinearStaticResults = field(repr=False)

    def value_at(self, load: float) -> np.ndarray:
        """The computed columns at a load the path passes through (a target load factor)."""
        i = int(np.argmin(np.abs(self.load - load)))
        if abs(self.load[i] - load) > 1e-9 * max(1.0, abs(load)):
            raise KeyError(f"the path has no point at load {load}")
        return self.values[i]

    def errors(self) -> Dict[float, np.ndarray]:
        """Relative error of each column at each reference load."""
        return {p: self.value_at(p) / np.asarray(ref) - 1.0 for p, ref in self.reference.items()}


def _strip(length: float, width: float, n: int, element: str, thickness: float, E: float) -> NamedMesh:
    lam = isotropic_laminate(E, 0.0, thickness)

    def point(s, t):  # s across the width, t along the length
        return np.array([t * length, (s - 0.5) * width, 0.0])

    return _structured(1, n, point, lam, FSDTModel(), element, ("side0", "side1", "root", "tip"), {})


def _edge_weights(named: NamedMesh, nodes: Sequence[int], axis: int) -> Dict[int, float]:
    """Consistent nodal weights of a unit total force spread evenly along a straight edge."""
    coords = np.array([named.mesh.node_coordinates(n)[axis] for n in nodes])
    order = np.argsort(coords)
    nodes = [nodes[i] for i in order]
    coords = coords[order]
    quadratic = len(nodes) % 2 == 1 and len(nodes) > 2 and named.mesh.elements[0].N_NODES in (6, 8)
    w = np.zeros(len(nodes))
    step = 2 if quadratic else 1
    for i in range(0, len(nodes) - 1, step):
        if quadratic:
            h = coords[i + 2] - coords[i]
            w[i : i + 3] += h * np.array([1.0, 4.0, 1.0]) / 6.0
        else:
            h = coords[i + 1] - coords[i]
            w[i : i + 2] += 0.5 * h
    w /= w.sum()
    return dict(zip(nodes, w))


def _run(named: NamedMesh, bcs, load, load_factors, **runner_options) -> NonlinearStaticResults:
    return GeometricNonlinearRunner(named.mesh, bcs, load, load_factors=load_factors,
                                    **runner_options).execute().get_results()


def cantilever_end_moment(element: str = "quad4", n: int = 16, steps: int = 20, **runner_options) -> NonlinearBenchmark:
    """Strip L = 12, b = 1, h = 0.1, E = 1.2e6, nu = 0, clamped, with an end moment up to 2 pi EI / L.

    At the full moment the strip closes into a ring: the tip returns to the root.
    Columns: -U_tip, W_tip and the tip rotation (radians, unwrapped), against
    ``-U = L - (EI/M) sin(ML/EI)``, ``W = (EI/M)(1 - cos(ML/EI))`` and ``ML/EI``.
    """
    L, b, h, E = 12.0, 1.0, 0.1, 1.2e6
    EI = E * b * h**3 / 12.0
    M_max = 2.0 * np.pi * EI / L
    named = _strip(L, b, n, element, h, E)
    bcs = BoundaryConditions().clamp(named.nodes("root"))
    load = LoadCase("end moment")
    for node, share in _edge_weights(named, named.nodes("tip"), 1).items():
        load.add_nodal_load(node, DOF.RY, -M_max * share)  # bends the strip towards +z
    factors = np.linspace(1.0 / steps, 1.0, steps)
    results = _run(named, bcs, load, factors, **runner_options)
    tip = named.mesh.closest_node((L, 0.0, 0.0))
    lam_, u = results.node_path(tip, DOF.UX)
    _, w = results.node_path(tip, DOF.UZ)
    row = named.mesh.node_ids.index(tip)
    phi = np.unwrap(np.concatenate([[0.0], [np.arctan2(-s.rotations[row][0, 2], s.rotations[row][0, 0])
                                            for s in results.steps]]))
    reference: Dict[float, Tuple[float, ...]] = {}
    for p in (0.25, 0.5, 0.75):
        k = p * M_max * L / EI
        reference[p * M_max] = (float(L - np.sin(k) / k * L), float(L * (1.0 - np.cos(k)) / k), float(k))
    return NonlinearBenchmark("cantilever_end_moment", element, named.mesh.n_dof, ("-U_tip", "W_tip", "rotation"),
                              lam_ * M_max, np.column_stack([-u, w, phi]), reference, results)


def elastica_tip(load_parameter: float, n: int = 2000) -> Tuple[float, float]:
    """(-U_tip / L, W_tip / L) of a clamped elastica under a dead transverse tip force, k = P L^2 / EI.

    Solves EI theta'' = -P cos(theta), theta(0) = 0, theta'(L) = 0 by shooting on
    theta'(0) with RK4 (an exact reference for a strip with nu = 0).
    """
    k = float(load_parameter)
    if k == 0.0:
        return 0.0, 0.0
    ds = 1.0 / n

    def integrate(kappa0):
        y = np.array([0.0, kappa0, 0.0, 0.0])  # theta, theta', x, z

        def rhs(v):
            return np.array([v[1], -k * np.cos(v[0]), np.cos(v[0]), np.sin(v[0])])

        for _ in range(n):
            k1 = rhs(y)
            k2 = rhs(y + 0.5 * ds * k1)
            k3 = rhs(y + 0.5 * ds * k2)
            k4 = rhs(y + ds * k3)
            y = y + ds / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
        return y

    lo, hi = 0.0, k  # theta'(L) is positive at lo and negative at hi
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if integrate(mid)[1] > 0.0:
            hi = mid
        else:
            lo = mid
    y = integrate(0.5 * (lo + hi))
    return 1.0 - y[2], y[3]


def cantilever_end_shear(element: str = "quad4", n: int = 16, steps: int = 20, **runner_options) -> NonlinearBenchmark:
    """Strip L = 10, b = 1, h = 0.1, E = 1.2e6, nu = 0, clamped, with a dead tip force up to 4 (PL^2/EI = 4).

    Columns -U_tip and W_tip against Sze et al. (S4R 16 x 1) at a quarter, half and
    the full load. ``elastica_tip`` gives the exact path.
    """
    L, b, h, E, P = 10.0, 1.0, 0.1, 1.2e6, 4.0
    named = _strip(L, b, n, element, h, E)
    bcs = BoundaryConditions().clamp(named.nodes("root"))
    load = LoadCase("end shear")
    for node, share in _edge_weights(named, named.nodes("tip"), 1).items():
        load.add_nodal_load(node, DOF.UZ, P * share)
    results = _run(named, bcs, load, np.linspace(1.0 / steps, 1.0, steps), **runner_options)
    tip = named.mesh.closest_node((L, 0.0, 0.0))
    lam_, u = results.node_path(tip, DOF.UX)
    _, w = results.node_path(tip, DOF.UZ)
    reference = {p * P: v for p, v in SZE_END_SHEAR.items()}
    return NonlinearBenchmark("cantilever_end_shear", element, named.mesh.n_dof, ("-U_tip", "W_tip"), lam_ * P,
                              np.column_stack([-u, w]), reference, results)


def slit_annular_plate(element: str = "quad4", n_radial: int = 6, n_hoop: int = 30, steps: int = 40,
                       **runner_options) -> NonlinearBenchmark:
    """Slit ring R_i = 6, R_o = 10, h = 0.03, E = 21e6, nu = 0; one slit edge clamped, the other lifted.

    A line force up to 0.8 per unit length acts upward along the free slit edge.
    Columns: W_A (inner radius) and W_B (outer radius) on the loaded edge.
    """
    Ri, Ro, h, E, q = 6.0, 10.0, 0.03, 21.0e6, 0.8
    lam = isotropic_laminate(E, 0.0, h)

    def point(s, t):  # s from the inner to the outer radius, t once round from the clamped slit edge
        r, phi = Ri + (Ro - Ri) * s, 2.0 * np.pi * t
        return np.array([r * np.cos(phi), r * np.sin(phi), 0.0])

    named = _structured(n_radial, n_hoop, point, lam, FSDTModel(), element, ("inner", "outer", "clamped", "loaded"),
                        {})
    bcs = BoundaryConditions().clamp(named.nodes("clamped"))
    load = LoadCase("lifting line force").add_line_load(named.nodes("loaded"), (0.0, 0.0, q))
    results = _run(named, bcs, load, _merge_targets(steps, SZE_SLIT_PLATE), **runner_options)
    loaded = set(named.nodes("loaded"))
    A = min(loaded, key=lambda n: np.linalg.norm(named.mesh.node_coordinates(n)))
    B = max(loaded, key=lambda n: np.linalg.norm(named.mesh.node_coordinates(n)))
    lam_, wa = results.node_path(A, DOF.UZ)
    _, wb = results.node_path(B, DOF.UZ)
    reference = {p * q: v for p, v in SZE_SLIT_PLATE.items()}
    return NonlinearBenchmark("slit_annular_plate", element, named.mesh.n_dof, ("W_A", "W_B"), lam_ * q,
                              np.column_stack([wa, wb]), reference, results)


def _merge_targets(steps: int, table: Mapping[float, Sequence[float]]) -> np.ndarray:
    return np.unique(np.round(np.concatenate([np.linspace(1.0 / steps, 1.0, steps), list(table)]), 12))


def pinched_hemisphere(element: str = "quad8_curved", n: int = 8, steps: int = 20, **runner_options) -> NonlinearBenchmark:
    """Hemisphere R = 10, h = 0.04, E = 6.825e7, nu = 0.3 with an 18 degree hole, pinched by forces up to 400.

    Forces of P alternate outward and inward every 90 degrees round the equator; one
    quadrant is meshed with symmetry, so each load point there takes P/2. Columns:
    outward V_A at the pulled point and inward -U_B at the pushed point.
    """
    R, P = 10.0, 400.0
    lam = isotropic_laminate(6.825e7, 0.3, 0.04)
    theta0 = np.radians(18.0)

    def point(s, t):  # s round the quadrant, t from the hole to the equator
        phi = 0.5 * np.pi * s
        theta = theta0 + (0.5 * np.pi - theta0) * t
        return np.array([R * np.sin(theta) * np.cos(phi), R * np.sin(theta) * np.sin(phi), R * np.cos(theta)])

    named = _structured(n, n, point, lam, FSDTModel(), element, ("phi0", "phi90", "hole", "equator"), {})
    bcs = BoundaryConditions()
    bcs.fix(named.nodes("phi0"), [DOF.UY, DOF.RX, DOF.RZ])
    bcs.fix(named.nodes("phi90"), [DOF.UX, DOF.RY, DOF.RZ])
    a, b = named.mesh.closest_node((0.0, R, 0.0)), named.mesh.closest_node((R, 0.0, 0.0))
    bcs.fix([b], [DOF.UZ])
    load = LoadCase("pinch").add_nodal_load(a, DOF.UY, 0.5 * P).add_nodal_load(b, DOF.UX, -0.5 * P)
    results = _run(named, bcs, load, _merge_targets(steps, SZE_HEMISPHERE), **runner_options)
    lam_, va = results.node_path(a, DOF.UY)
    _, ub = results.node_path(b, DOF.UX)
    reference = {p * P: v for p, v in SZE_HEMISPHERE.items()}
    return NonlinearBenchmark("pinched_hemisphere", element, named.mesh.n_dof, ("V_A", "-U_B"), lam_ * P,
                              np.column_stack([va, -ub]), reference, results)


def hinged_roof(element: str = "quad8_curved", n: int = 8, w_max: float = 30.0, steps: int = 60,
                **runner_options) -> NonlinearBenchmark:
    """Shallow cylindrical roof R = 2540, half-angle 0.1 rad, length 508, h = 12.7, E = 3102.75, nu = 0.3.

    Straight edges hinged (translations held), curved edges free, a point load P at
    the centre. One quadrant is meshed with symmetry. The centre is pushed down by
    displacement control to ``w_max``, which follows the snap-through. Columns:
    P (the total load on the whole roof, four times the quadrant's reaction) as a
    function of -W_C; the reference is Sze et al. Table 9a as (-W_C: P).
    """
    R, half_angle, half_length, h, E, nu, P_max = 2540.0, 0.1, 254.0, 12.7, 3102.75, 0.3, 3000.0
    lam = isotropic_laminate(E, nu, h)

    def point(s, t):  # s from the crown to the hinged edge, t from the middle to the free end
        phi = half_angle * s
        return np.array([t * half_length, R * np.sin(phi), R * np.cos(phi) - R])

    named = _structured(n, n, point, lam, FSDTModel(), element, ("crown", "hinged", "middle", "free"), {})
    bcs = BoundaryConditions()
    bcs.fix(named.nodes("hinged"), [DOF.UX, DOF.UY, DOF.UZ])
    bcs.fix(named.nodes("crown"), [DOF.UY, DOF.RX, DOF.RZ])     # symmetry plane y = 0
    bcs.fix(named.nodes("middle"), [DOF.UX, DOF.RY, DOF.RZ])    # symmetry plane x = 0
    centre = named.mesh.closest_node((0.0, 0.0, 0.0))
    bcs.fix([centre], [DOF.UZ], value=-w_max)
    results = _run(named, bcs, LoadCase("displacement control"), np.linspace(1.0 / steps, 1.0, steps),
                   **runner_options)
    lam_, w = results.node_path(centre, DOF.UZ)
    _, reaction = results.reaction_path(centre, DOF.UZ)
    P = -4.0 * reaction
    reference = {wc: (p * P_max,) for p, wc in SZE_ROOF}
    bench = NonlinearBenchmark("hinged_roof", element, named.mesh.n_dof, ("P",), -w, P[:, None], reference, results)
    return bench


def roof_load_at(bench: NonlinearBenchmark, deflection: float) -> float:
    """Total roof load P at a centre deflection -W_C, interpolated along the computed path."""
    return float(np.interp(deflection, bench.load, bench.values[:, 0]))


# Sze et al. Table 9d (h = 6.35, S4R 24 x 24): (total load P, centre deflection -W_C), in path order.
SZE_ROOF_THIN = (
    (155.1, 1.846), (354.6, 5.271), (474.9, 8.257), (551.1, 10.799), (574.2, 11.904), (585.9, 12.892),
    (585.0, 13.752), (570.3, 14.472), (541.8, 15.050), (501.3, 15.501), (396.9, 16.145), (276.9, 16.602),
    (151.2, 16.915), (24.9, 17.008), (-93.6, 16.697), (-186.6, 15.780), (-221.7, 15.206), (-258.3, 14.767),
    (-300.3, 14.520), (-342.6, 14.451), (-374.1, 14.862), (-386.4, 15.778), (-381.3, 16.961), (-358.8, 18.320),
    (-316.5, 19.817), (-247.5, 21.420), (-145.2, 23.100), (-1.8, 24.824), (187.8, 26.565), (428.1, 28.302),
    (720.9, 30.023), (1067.7, 31.720), (1469.4, 33.388), (1925.1, 35.024), (2434.2, 36.626), (3093.9, 38.450),
)


@dataclass
class ArcLengthBenchmark:
    """A computed path that may turn in load and in deflection, and reference points along it.

    ``path`` (n, 2) and ``reference`` (m, 2) hold (load, deflection) pairs in path
    order. ``scale`` is the (load, deflection) pair that normalises distances.
    """

    problem: str
    element: str
    n_dof: int
    path: np.ndarray
    reference: np.ndarray
    scale: Tuple[float, float]
    results: "ArcLengthResults" = field(repr=False)

    def distances(self) -> np.ndarray:
        """Distance of each reference point from the computed path, in units of ``scale``."""
        return path_distances(self.path, self.reference, self.scale)


def path_distances(path: np.ndarray, points: np.ndarray, scale: Tuple[float, float]) -> np.ndarray:
    """Shortest distance from each point to a polyline, with both axes divided by ``scale``."""
    P = np.asarray(path, dtype=float) / np.asarray(scale, dtype=float)
    Q = np.asarray(points, dtype=float) / np.asarray(scale, dtype=float)
    a, b = P[:-1], P[1:]
    ab = b - a
    length2 = np.maximum(np.einsum("ij,ij->i", ab, ab), 1e-300)
    out = np.empty(len(Q))
    for i, q in enumerate(Q):
        t = np.clip(np.einsum("ij,ij->i", q - a, ab) / length2, 0.0, 1.0)
        out[i] = np.sqrt(np.min(np.sum((a + t[:, None] * ab - q) ** 2, axis=1)))
    return out


def hinged_roof_arc_length(element: str = "quad8_curved", n: int = 12, thickness: float = 6.35,
                           max_deflection: float = 40.0, max_steps: int = 200,
                           **runner_options) -> ArcLengthBenchmark:
    """The hinged roof of ``hinged_roof`` at h = 6.35 under a point load, traced by arc length.

    The thin roof snaps through and then back in the centre deflection, so neither load
    nor displacement control can follow it. The reference load is 1000 on the whole
    roof (the quadrant takes a quarter); the path is followed until the centre has
    moved ``max_deflection``. ``path`` holds (P, -W_C) with P the total load;
    ``reference`` is Sze et al. Table 9d; distances are scaled by the first limit load
    of the table and its largest deflection.
    """
    from shell_fem.simulation_runner.nonlinear.arc_length_simulation import ArcLengthRunner

    R, half_angle, half_length, E, nu, P_ref = 2540.0, 0.1, 254.0, 3102.75, 0.3, 1000.0
    lam = isotropic_laminate(E, nu, thickness)

    def point(s, t):
        phi = half_angle * s
        return np.array([t * half_length, R * np.sin(phi), R * np.cos(phi) - R])

    named = _structured(n, n, point, lam, FSDTModel(), element, ("crown", "hinged", "middle", "free"), {})
    bcs = BoundaryConditions()
    bcs.fix(named.nodes("hinged"), [DOF.UX, DOF.UY, DOF.UZ])
    bcs.fix(named.nodes("crown"), [DOF.UY, DOF.RX, DOF.RZ])
    bcs.fix(named.nodes("middle"), [DOF.UX, DOF.RY, DOF.RZ])
    centre = named.mesh.closest_node((0.0, 0.0, 0.0))
    load = LoadCase("point load").add_nodal_load(centre, DOF.UZ, -0.25 * P_ref)
    options: Dict[str, Any] = {"initial_load_factor": 0.05, "max_steps": max_steps, "max_displacement": max_deflection}
    options.update(runner_options)
    results = ArcLengthRunner(named.mesh, bcs, load, **options).execute().get_results()
    lam_, w = results.node_path(centre, DOF.UZ)
    path = np.column_stack([lam_ * P_ref, -w])
    reference = np.array(SZE_ROOF_THIN)
    scale = (max(p for p, _ in SZE_ROOF_THIN[:8]), max(w for _, w in SZE_ROOF_THIN))
    return ArcLengthBenchmark("hinged_roof_arc_length", element, named.mesh.n_dof, path, reference, scale, results)
