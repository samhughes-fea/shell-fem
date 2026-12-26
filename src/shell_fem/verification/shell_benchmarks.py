"""The standard shell obstacle course: reference problems with published answers.

Each function builds one problem for a given element type and mesh density, solves
it with the native solver and returns a ``BenchmarkResult`` whose ``ratio`` is the
computed value over the reference (1.0 is exact). Together they test membrane and
bending behaviour, curved geometry, warped elements and locking:

======================  ==========================================  =======================
problem                 tests                                       reference
======================  ==========================================  =======================
``simply_supported_``   flat: bending and transverse shear, no      Navier series (CLPT for
``plate``               curvature                                   Kirchhoff-Love, FSDT
                                                                    otherwise)
``scordelis_lo``        membrane-dominated curved shell             MacNeal & Harder (1985)
``pinched_cylinder``    inextensional bending with membrane         Belytschko et al. (1985)
                        locking risk
``pinched_hemisphere``  inextensional bending, rigid rotations,     MacNeal & Harder (1985)
                        doubly curved
``twisted_beam``        warped (non-planar) elements                MacNeal & Harder (1985)
``hyperboloid``         doubly curved, negative Gaussian            Lee & Bathe (2004), by
                        curvature; membrane (clamped) or bending    a fine mesh
                        (free) dominated
======================  ==========================================  =======================

The element names ``"iga2"`` to ``"iga9"`` run the same problems on the
isogeometric Kirchhoff-Love patch of that spline degree, n x n knot spans, and
``"iga2_rm"`` to ``"iga9_rm"`` on the isogeometric Reissner-Mindlin patch
(:mod:`shell_fem.verification.isogeometric_benchmarks`).

``locking_sweep`` runs the curved shells at R/t = 10, 100 and 1000 against a fine
curved Quad8 at the same thickness: the test for membrane and shear locking. Every
curved problem takes ``distortion``, which moves the interior nodes off the grid lines
so that the quads are warped.

References: R. H. MacNeal and R. L. Harder, "A proposed standard set of problems to
test finite element accuracy", Finite Elements in Analysis and Design 1 (1985) 3-20;
T. Belytschko et al., "Stress projection for membrane and shear locking in shell
finite elements", Comput. Methods Appl. Mech. Engrg. 51 (1985) 221-258.

The materials are isotropic single-ply laminates under FSDT (or the ``kinematics``
model passed in); every quantity is in the problem's own consistent units. Extra keyword arguments (``drilling_factor``,
``warping_correction``, ...) are passed to every element.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from typing import Callable, Dict, List, Optional, Sequence

import numpy as np

from laminate_constitutive_model import (ElasticProperties3D, HygrothermalProperties, Laminate, MaterialCard,
                                         StrengthProperties3D)
from laminate_constitutive_model.laminate_kinematics import CLPTModel, FSDTModel, KinematicModel
from shell_fem.pre_processing.containers.boundary_conditions import BoundaryConditions
from shell_fem.pre_processing.containers.mesh import DOF
from shell_fem.pre_processing.element_library.connectors import add_reference_node, distributing_link
from shell_fem.pre_processing.load_library.load_case import LoadCase
from shell_fem.pre_processing.mesh_library.builders import CylindricalPanelBuilder, NamedMesh, _structured
from shell_fem.simulation_runner.static.linear_static_simulation import StructuralGlobalSolver
from shell_fem.verification import isogeometric_benchmarks as _iga

ELEMENTS = ("quad4", "tri3", "quad8", "quad8_curved", "tri6")


@dataclass(frozen=True)
class BenchmarkResult:
    problem: str
    element: str
    n: int  # elements along each edge of the mesh
    n_dof: int
    value: float
    reference: float

    @property
    def ratio(self) -> float:
        return self.value / self.reference


def isotropic_laminate(E: float, nu: float, t: float, alpha: float = 0.0, density: float = 1.0) -> Laminate:
    """One isotropic ply of thickness t (thermal expansion ``alpha``, mass ``density``, no strength limits)."""
    G = E / (2.0 * (1.0 + nu))
    thermal = HygrothermalProperties(alpha, alpha, alpha) if alpha else None
    card = MaterialCard("isotropic", ElasticProperties3D(E1=E, E2=E, E3=E, v12=nu, v13=nu, v23=nu, G12=G, G13=G, G23=G),
                        StrengthProperties3D(1e30, 1e30, 1e30, 1e30, 1e30), thermal, density=density)
    return Laminate.from_angles(card, [0], t)


def _closest(named: NamedMesh, point) -> int:
    return named.mesh.closest_node(point)


def navier_plate_centre(laminate: Laminate, span: float, pressure: float,
                        kinematics: Optional[KinematicModel] = None, terms: int = 101) -> float:
    """Centre deflection of a simply supported square plate under uniform pressure (Navier series).

    Specially orthotropic lay-ups (D16 = D26 = 0). With ``CLPTModel`` the Kirchhoff
    series; with an FSDT model the Reissner-Mindlin series of Reddy (2004, sec. 6.3)
    with that model's transverse shear stiffness, for the hard support (w = 0 and the
    rotation along the edge held).
    """
    kinematics = kinematics or FSDTModel()
    from laminate_constitutive_model import integrate_abd

    D = integrate_abd(laminate)[3:, 3:]
    shear = None if isinstance(kinematics, CLPTModel) else kinematics.transverse_shear_matrix(laminate)
    w = 0.0
    for m in range(1, terms + 1, 2):
        for n in range(1, terms + 1, 2):
            al, be = m * np.pi / span, n * np.pi / span
            q = 16.0 * pressure / (np.pi ** 2 * m * n)
            sign = np.sin(m * np.pi / 2) * np.sin(n * np.pi / 2)
            bending = D[0, 0] * al ** 4 + 2 * (D[0, 1] + 2 * D[2, 2]) * al ** 2 * be ** 2 + D[1, 1] * be ** 4
            if shear is None:
                w += q / bending * sign
                continue
            A44, A55 = shear[0, 0], shear[1, 1]  # [yz, xz]
            K = np.array([[A55 * al ** 2 + A44 * be ** 2, A55 * al, A44 * be],
                          [A55 * al, D[0, 0] * al ** 2 + D[2, 2] * be ** 2 + A55, (D[0, 1] + D[2, 2]) * al * be],
                          [A44 * be, (D[0, 1] + D[2, 2]) * al * be, D[2, 2] * al ** 2 + D[1, 1] * be ** 2 + A44]])
            w += np.linalg.solve(K, np.array([q, 0.0, 0.0]))[0] * sign
    return float(w)


def simply_supported_plate(element: str, n: int, kinematics: Optional[KinematicModel] = None, thickness: float = 0.01,
                           distortion: float = 0.0, **element_options) -> BenchmarkResult:
    """Square plate, simply supported on all four edges, under uniform pressure; centre deflection.

    a = 1, E = 1e7, nu = 0.3, pressure t^3 (so the answer stays of order one as the
    plate thins). The full plate is meshed. The support is the hard one of the
    Navier solution: w = 0 and the rotation along each edge held (the in-plane
    displacements are held too, which a flat symmetric plate does not feel). The
    reference is the Navier series of the element's own theory: Kirchhoff (CLPT) for
    the isogeometric Kirchhoff-Love patch and for ``CLPTModel``, Reissner-Mindlin
    (FSDT) otherwise, so it is exact at every a/t. ``thickness`` sets a/t.
    """
    a = 1.0
    lam = isotropic_laminate(1.0e7, 0.3, thickness)
    q = thickness ** 3
    if _iga.iga_degree(element) is not None:
        value, n_dof = _iga.simply_supported_plate(element, n, lam, a, q, distortion=distortion, **element_options)
        return BenchmarkResult("simply_supported_plate", element, n, n_dof, value,
                               navier_plate_centre(lam, a, q, FSDTModel() if _iga.iga_shear_deformable(element)
                                                   else CLPTModel()))
    kinematics = kinematics or FSDTModel()

    def point(s, t):
        return np.array([a * s, a * t, 0.0])

    named = _structured(n, n, point, lam, kinematics, element, ("x0", "x1", "y0", "y1"), element_options,
                        distortion=distortion)
    mesh = named.mesh
    bcs = BoundaryConditions()
    bcs.fix(named.nodes("x0") + named.nodes("x1"), [DOF.UX, DOF.UY, DOF.UZ, DOF.RX])
    bcs.fix(named.nodes("y0") + named.nodes("y1"), [DOF.UX, DOF.UY, DOF.UZ, DOF.RY])
    sol = StructuralGlobalSolver().solve(mesh, bcs, LoadCase().add_pressure(q))
    w = abs(sol.node_displacement(_closest(named, (a / 2, a / 2, 0.0)))[2])
    return BenchmarkResult("simply_supported_plate", element, n, mesh.n_dof, w, navier_plate_centre(lam, a, q, kinematics))


def scordelis_lo(element: str, n: int, kinematics: Optional[KinematicModel] = None, thickness: float = 0.25,
                 distortion: float = 0.0, **element_options) -> BenchmarkResult:
    """Barrel vault under its own weight; vertical deflection at the middle of the free edge.

    R = 25, L = 50, t = 0.25, 80 degree arc, E = 4.32e8, nu = 0, weight 90 per unit
    area. The ends rest on rigid diaphragms (v = w = 0). Full model, n x n mesh.
    Reference 0.3024 (MacNeal & Harder use 0.3086 for the deep-shell limit; 0.3024
    is the shallow value most element papers quote).
    """
    R, L = 25.0, 50.0
    lam = isotropic_laminate(4.32e8, 0.0, thickness)
    if _iga.iga_degree(element) is not None:
        value, n_dof = _iga.scordelis_lo(element, n, lam, distortion=distortion, **element_options)
        return BenchmarkResult("scordelis_lo", element, n, n_dof, value, 0.3024)
    named = CylindricalPanelBuilder(R, L, n, n, 50.0, 130.0, element=element, distortion=distortion).build_named(
        lam, kinematics or FSDTModel(), **element_options)
    mesh = named.mesh
    bcs = BoundaryConditions().fix(named.nodes("x0") + named.nodes("x1"), [DOF.UY, DOF.UZ])
    bcs.fix([_closest(named, (L / 2, 0.0, R))], [DOF.UX])
    load = LoadCase().add_body_load((0.0, 0.0, -90.0 / thickness))  # weight per volume = 90 / t
    sol = StructuralGlobalSolver().solve(mesh, bcs, load)
    phi = np.radians(50.0)
    w = sol.node_displacement(_closest(named, (L / 2, R * np.cos(phi), R * np.sin(phi))))[2]
    return BenchmarkResult("scordelis_lo", element, n, mesh.n_dof, -w, 0.3024)


def pinched_cylinder(element: str, n: int, kinematics: Optional[KinematicModel] = None, thickness: float = 3.0,
                     distortion: float = 0.0, grading: float = 1.0, **element_options) -> BenchmarkResult:
    """Cylinder with rigid end diaphragms pinched by two opposite unit loads; deflection under the load.

    R = 300, L = 600, t = 3, E = 3e6, nu = 0.3. One octant is meshed (x from the
    diaphragm to mid-length, 90 degrees of arc) with symmetry on the three cut planes,
    and a quarter of the load. Reference 1.8248e-5.

    ``grading`` above 1 draws the mesh lines toward the load: line k of n sits at
    1 - (1 - k/n)^grading of the way along the arc and along the axis, so the element
    at the load is smaller than a uniform mesh's by the factor n^(grading - 1). The
    load makes a local dimple of size about sqrt(R t), which a uniform mesh of linear
    elements resolves slowly on a thin shell (V11); 1.5 to 2 is the useful range.
    Finite elements only.
    """
    R, L = 300.0, 600.0
    lam = isotropic_laminate(3.0e6, 0.3, thickness)
    if grading < 1.0:
        raise ValueError("grading must be 1 (uniform) or more")
    if _iga.iga_degree(element) is not None:
        if grading != 1.0:
            raise ValueError("grading applies to the finite element meshes, not to the isogeometric patches")
        value, n_dof = _iga.pinched_cylinder(element, n, lam, distortion=distortion, **element_options)
        return BenchmarkResult("pinched_cylinder", element, n, n_dof, value, 1.8248e-5)
    if grading == 1.0:
        named = CylindricalPanelBuilder(R, L / 2, n, n, 0.0, 90.0, element=element, distortion=distortion).build_named(
            lam, kinematics or FSDTModel(), **element_options)
    else:
        def point(s, t):
            phi = 0.5 * np.pi * (1.0 - (1.0 - s) ** grading)
            return np.array([(1.0 - (1.0 - t) ** grading) * L / 2, R * np.cos(phi), R * np.sin(phi)])

        named = _structured(n, n, point, lam, kinematics or FSDTModel(), element, ("phi0", "phi1", "x0", "x1"),
                            element_options, distortion=distortion)
    mesh = named.mesh
    bcs = BoundaryConditions()
    bcs.fix(named.nodes("x0"), [DOF.UY, DOF.UZ, DOF.RX])          # diaphragm
    bcs.fix(named.nodes("x1"), [DOF.UX, DOF.RY, DOF.RZ])          # plane x = L/2
    bcs.fix(named.nodes("phi0"), [DOF.UZ, DOF.RX, DOF.RY])        # plane z = 0
    bcs.fix(named.nodes("phi1"), [DOF.UY, DOF.RX, DOF.RZ])        # plane y = 0
    top = _closest(named, (L / 2, 0.0, R))
    sol = StructuralGlobalSolver().solve(mesh, bcs, LoadCase().add_nodal_load(top, DOF.UZ, -0.25))
    return BenchmarkResult("pinched_cylinder", element, n, mesh.n_dof, -sol.node_displacement(top)[2], 1.8248e-5)


def pinched_hemisphere(element: str, n: int, kinematics: Optional[KinematicModel] = None, thickness: float = 0.04,
                       distortion: float = 0.0, **element_options) -> BenchmarkResult:
    """Hemisphere with an 18 degree hole at the pole, pinched at the equator; radial deflection under a load.

    R = 10, t = 0.04, E = 6.825e7, nu = 0.3, loads of 2 alternating in and out every
    90 degrees round the equator. One quadrant is meshed with symmetry on its two
    cut planes (each load point lies on one plane, so it takes half its load).
    Reference 0.094.
    """
    R = 10.0
    lam = isotropic_laminate(6.825e7, 0.3, thickness)
    if _iga.iga_degree(element) is not None:
        value, n_dof = _iga.pinched_hemisphere(element, n, lam, distortion=distortion, **element_options)
        return BenchmarkResult("pinched_hemisphere", element, n, n_dof, value, 0.094)
    theta0 = np.radians(18.0)

    def point(s, t):  # s round the quadrant (azimuth), t from the hole to the equator (polar angle)
        phi = 0.5 * np.pi * s
        theta = theta0 + (0.5 * np.pi - theta0) * t
        return np.array([R * np.sin(theta) * np.cos(phi), R * np.sin(theta) * np.sin(phi), R * np.cos(theta)])

    named = _structured(n, n, point, lam, kinematics or FSDTModel(), element, ("phi0", "phi90", "hole", "equator"),
                        element_options, distortion=distortion)
    mesh = named.mesh
    bcs = BoundaryConditions()
    bcs.fix(named.nodes("phi0"), [DOF.UY, DOF.RX, DOF.RZ])        # plane y = 0
    bcs.fix(named.nodes("phi90"), [DOF.UX, DOF.RY, DOF.RZ])       # plane x = 0
    a, b = _closest(named, (R, 0.0, 0.0)), _closest(named, (0.0, R, 0.0))
    bcs.fix([a], [DOF.UZ])                                         # the vertical rigid-body motion
    load = LoadCase().add_nodal_load(a, DOF.UX, 1.0).add_nodal_load(b, DOF.UY, -1.0)
    sol = StructuralGlobalSolver().solve(mesh, bcs, load)
    return BenchmarkResult("pinched_hemisphere", element, n, mesh.n_dof, sol.node_displacement(a)[0], 0.094)


def hyperboloid(element: str, n: int, ends: str = "clamped", kinematics: Optional[KinematicModel] = None,
                thickness: float = 0.01, distortion: float = 0.0, **element_options) -> BenchmarkResult:
    """Hyperboloid shell x^2 + z^2 = 1 + y^2, y in [-1, 1], under the pressure p0 cos(2 theta).

    The doubly curved shell of negative Gaussian curvature that Lee and Bathe (2004)
    and Ko, Lee and Bathe (2017) use for locking: with ``ends="clamped"`` the shell
    carries the load as membrane, with ``ends="free"`` in bending. E = 2e11, nu = 1/3,
    p0 = 1e6 (scaled by t^3 for the free ends, t for the clamped ones, so the answers
    stay of order one as the shell thins). One eighth is meshed (theta in [0, 90
    degrees], y in [0, 1]) with symmetry on the three cut planes; the value is the
    strain energy of the full shell, 8 x (1/2) u.f. There is no closed form: compare
    with a fine mesh (``locking_sweep``).
    """
    if ends not in ("clamped", "free"):
        raise ValueError("ends must be 'clamped' or 'free'")
    lam = isotropic_laminate(2.0e11, 1.0 / 3.0, thickness)
    p0 = 1.0e6 * (thickness ** 3 if ends == "free" else thickness)
    if _iga.iga_degree(element) is not None:
        value, n_dof = _iga.hyperboloid(element, n, lam, ends, p0, distortion=distortion, **element_options)
        return BenchmarkResult(f"hyperboloid_{ends}", element, n, n_dof, value, float("nan"))

    def point(s, t):  # s round the eighth (theta from the x axis to the z axis), t along y
        theta, y = 0.5 * np.pi * s, t
        r = np.sqrt(1.0 + y * y)
        return np.array([r * np.cos(theta), y, r * np.sin(theta)])

    named = _structured(n, n, point, lam, kinematics or FSDTModel(), element, ("theta0", "theta90", "y0", "y1"),
                        element_options, distortion=distortion)
    mesh = named.mesh
    bcs = BoundaryConditions()
    bcs.fix(named.nodes("theta0"), [DOF.UZ, DOF.RX, DOF.RY])     # plane z = 0
    bcs.fix(named.nodes("theta90"), [DOF.UX, DOF.RY, DOF.RZ])    # plane x = 0
    bcs.fix(named.nodes("y0"), [DOF.UY, DOF.RX, DOF.RZ])         # plane y = 0
    if ends == "clamped":
        bcs.clamp(named.nodes("y1"))
    load = LoadCase().add_pressure(lambda x: p0 * np.cos(2.0 * np.arctan2(x[2], x[0])))
    sol = StructuralGlobalSolver().solve(mesh, bcs, load)
    return BenchmarkResult(f"hyperboloid_{ends}", element, n, mesh.n_dof, 8.0 * sol.external_work, float("nan"))


def twisted_beam(element: str, n: int, direction: str = "in_plane", kinematics: Optional[KinematicModel] = None,
                 **element_options) -> BenchmarkResult:
    """Cantilever strip twisted through 90 degrees, unit tip load; tip deflection along the load.

    L = 12, width 1.1, t = 0.32, E = 29e6, nu = 0.22. The load acts at the tip
    centre (through a distributing link) in the plane of the tip (its width
    direction, ``"in_plane"``, reference 5.424e-3) or normal to it
    (``"out_of_plane"``, reference 1.754e-3). The mesh has n elements along the
    length and max(1, n // 6) across the width (MacNeal & Harder's 12 x 2).
    """
    L, width = 12.0, 1.1
    lam = isotropic_laminate(29.0e6, 0.22, 0.32)
    if _iga.iga_degree(element) is not None:
        reference = 5.424e-3 if direction == "in_plane" else 1.754e-3
        value, n_dof = _iga.twisted_beam(element, n, lam, direction, **element_options)
        return BenchmarkResult(f"twisted_beam_{direction}", element, n, n_dof, value, reference)

    def point(s, t):  # s across the width, t along the length
        y = (s - 0.5) * width
        twist = 0.5 * np.pi * t
        return np.array([t * L, y * np.cos(twist), y * np.sin(twist)])

    named = _structured(max(1, n // 6), n, point, lam, kinematics or FSDTModel(), element, ("e0", "e1", "root", "tip"),
                        element_options)
    mesh = named.mesh
    bcs = BoundaryConditions().clamp(named.nodes("root"))
    ref = add_reference_node(mesh, (L, 0.0, 0.0))
    distributing_link(mesh, bcs, ref, named.nodes("tip"), rotations=False)
    dof, reference = (DOF.UZ, 5.424e-3) if direction == "in_plane" else (DOF.UY, 1.754e-3)
    sol = StructuralGlobalSolver().solve(mesh, bcs, LoadCase().add_nodal_load(ref, dof, 1.0))
    return BenchmarkResult(f"twisted_beam_{direction}", element, n, mesh.n_dof, sol.node_displacement(ref)[int(dof)],
                           reference)


PROBLEMS: Dict[str, Callable[..., BenchmarkResult]] = {
    "scordelis_lo": scordelis_lo,
    "pinched_cylinder": pinched_cylinder,
    "pinched_hemisphere": pinched_hemisphere,
    "twisted_beam_in_plane": lambda e, n, **o: twisted_beam(e, n, "in_plane", **o),
    "twisted_beam_out_of_plane": lambda e, n, **o: twisted_beam(e, n, "out_of_plane", **o),
}


SLENDERNESS = (10.0, 100.0, 1000.0)
LOCKING_PROBLEMS: Dict[str, tuple] = {
    "simply_supported_plate": (simply_supported_plate, 1.0),
    "scordelis_lo": (scordelis_lo, 25.0),
    "pinched_cylinder": (pinched_cylinder, 300.0),
    "pinched_hemisphere": (pinched_hemisphere, 10.0),
    "hyperboloid_clamped": (lambda e, n, **o: hyperboloid(e, n, "clamped", **o), 1.0),
    "hyperboloid_free": (lambda e, n, **o: hyperboloid(e, n, "free", **o), 1.0),
}


@dataclass(frozen=True)
class LockingPoint:
    problem: str
    element: str
    n: int
    slenderness: float  # R / t
    value: float
    reference: float

    @property
    def ratio(self) -> float:
        return self.value / self.reference


@lru_cache(maxsize=None)
def _locking_reference(problem: str, slenderness: float, reference_n: int) -> float:
    build, radius = LOCKING_PROBLEMS[problem]
    if problem == "simply_supported_plate":  # a closed form: no fine mesh needed
        return build("quad4", 1, thickness=radius / slenderness).reference
    return build("quad8_curved", reference_n, thickness=radius / slenderness).value


def locking_sweep(problem: str, element: str, n: int = 8, slenderness: Sequence[float] = SLENDERNESS,
                  kinematics: Optional[KinematicModel] = None, reference_n: int = 48, distortion: float = 0.0,
                  **element_options) -> List[LockingPoint]:
    """One curved problem at falling thickness: the locking test of a shell element.

    The thickness of ``scordelis_lo``, ``pinched_cylinder`` or ``pinched_hemisphere``
    is set to R / slenderness and the problem solved on an n x n mesh. Each value is
    divided by the curved Quad8 (FSDT) on a ``reference_n`` mesh at the same
    thickness, so 1.0 is the converged answer whatever the regime (membrane or
    bending dominated). An element free of locking keeps its ratio as the shell
    thins; a locking element stiffens, and its ratio falls towards zero. At R/t up to
    1000 the 48 x 48 reference agrees with 32 x 32 within about 1% and with Quad4 at
    96 x 96 within about 1%. ``distortion`` distorts the n x n mesh (never the
    reference): a mesh along the lines of curvature has flat quads, and only a
    distorted one tests an element on warped quads. The two hyperboloids (R = 1 at
    the waist) are the doubly curved cases of negative Gaussian curvature.
    """
    build, radius = LOCKING_PROBLEMS[problem]
    points = []
    for ratio in slenderness:
        value = build(element, n, kinematics=kinematics, thickness=radius / ratio, distortion=distortion,
                      **element_options).value
        points.append(LockingPoint(problem, element, n, float(ratio), value,
                                   _locking_reference(problem, float(ratio), reference_n)))
    return points


def run_obstacle_course(meshes: Sequence[int] = (4, 8, 16), elements: Sequence[str] = ELEMENTS,
                        problems: Sequence[str] = tuple(PROBLEMS), **element_options) -> List[BenchmarkResult]:
    """Every problem with every element on each mesh density (``element_options`` go to every element)."""
    return [PROBLEMS[p](e, n, **element_options) for p in problems for e in elements for n in meshes]


__all__ = ["BenchmarkResult", "ELEMENTS", "LOCKING_PROBLEMS", "LockingPoint", "PROBLEMS", "SLENDERNESS",
           "hyperboloid", "isotropic_laminate", "locking_sweep", "navier_plate_centre", "pinched_cylinder",
           "pinched_hemisphere", "run_obstacle_course", "scordelis_lo", "simply_supported_plate", "twisted_beam"]
