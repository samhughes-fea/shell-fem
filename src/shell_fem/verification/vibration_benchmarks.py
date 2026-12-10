"""Free vibration reference problems with published or closed-form frequencies.

Each function builds one problem for a given element type and mesh density, runs
``vibration_modes`` and returns a ``ModalBenchmarkResult`` holding the first six
natural frequencies (rad/s), their references and the ratios computed / reference
(1.0 is exact):

- ``plate_simply_supported``: square aluminium plate, all edges simply supported,
  a/t = 100; omega = pi^2 (m^2 + n^2) sqrt(D / rho t) / a^2 (Leissa 1969).
- ``plate_clamped``: the same plate, all edges clamped; Leissa (1969), Table 4.23.
- ``plate_cantilever``: the same plate, one edge clamped; Leissa (1973), C-F-F-F, nu = 0.3.
- ``cross_ply_plate``: simply supported [0/90]s T300/5208 plate, a/t = 200; the Navier
  series for a specially orthotropic plate (Leissa 1969).
- ``cylinder``: simply supported (shear diaphragm) aluminium cylinder, R/t = 100,
  L/R = 2; the exact solution of Sanders' shell equations for those ends (Leissa 1973).

The plate references are Kirchhoff (thin plate) results with no rotary inertia;
the Reissner-Mindlin elements sit up to 0.4 % below them at these thicknesses
because of transverse shear. Leissa's cantilever values come from a Ritz solution,
an upper bound that is about 0.6 % above the converged answer. Kirchhoff-Love
elements (``tri3_dkt``, ``quad4_dkq``) run with CLPT and the others with FSDT,
unless ``kinematics`` is passed.

The plates are meshed n x n and only their bending is free: the in-plane
translations and the drilling rotation are held at every node, which leaves the
transverse modes unchanged. "Simply supported" is the hard support: w = 0 and no
rotation about the edge normal. The cylinder is one quarter, half the length and
half the circumference, with symmetry on the cut planes; it has n elements along
its half length and 3n round its half circumference. Its symmetry admits the modes
with an odd number m of axial half-waves and every circumferential wave number,
one of each degenerate pair, and the reference is restricted to the same set.

``mass`` is ``"consistent"`` or ``"lumped"`` (HRZ), as in ``vibration_modes``.

References: A. W. Leissa, Vibration of Plates, NASA SP-160 (1969); A. W. Leissa,
"The free vibration of rectangular plates", J. Sound Vib. 31 (1973) 257-293;
A. W. Leissa, Vibration of Shells, NASA SP-288 (1973); J. L. Sanders, "An improved
first-approximation theory for thin shells", NASA TR R-24 (1959).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Dict, Optional, Sequence

import numpy as np

from laminate_constitutive_model import Laminate
from laminate_constitutive_model.laminate_kinematics import CLPTModel, FSDTModel, KinematicModel
from shell_fem.pre_processing.containers.boundary_conditions import BoundaryConditions
from shell_fem.pre_processing.containers.mesh import DOF
from shell_fem.pre_processing.mesh_library.builders import CylindricalPanelBuilder, NamedMesh, RectangularPlateBuilder
from shell_fem.simulation_runner.vibration.vibration_simulation import VibrationModes, vibration_modes
from shell_fem.verification.shell_benchmarks import isotropic_laminate

E_AL, NU_AL, RHO_AL = 70.0e9, 0.3, 2700.0
SIDE, PLATE_T = 0.5, 0.005
CYLINDER = dict(radius=0.5, length=1.0, thickness=0.005)
N_MODES = 6
KIRCHHOFF_ELEMENTS = ("tri3_dkt", "quad4_dkq")

# Frequency parameters omega a^2 sqrt(rho t / D) of the first six modes of a square plate
LEISSA_CLAMPED = (35.992, 73.413, 73.413, 108.27, 131.64, 132.24)       # Leissa (1969) Table 4.23
LEISSA_CANTILEVER = (3.4917, 8.5246, 21.429, 27.331, 31.111, 54.443)    # Leissa (1973), C-F-F-F, nu = 0.3


@dataclass(frozen=True)
class ModalBenchmarkResult:
    """First natural frequencies of one benchmark run against their references (rad/s)."""

    problem: str
    element: str
    n: int  # elements along each plate edge; along the half length of the cylinder
    n_dof: int
    mass: str
    values: np.ndarray
    references: np.ndarray

    @property
    def ratios(self) -> np.ndarray:
        return self.values / self.references

    @property
    def worst_error(self) -> float:
        """Largest ``|computed / reference - 1|`` over the modes."""
        return float(np.max(np.abs(self.ratios - 1.0)))

    def frequencies_hz(self) -> np.ndarray:
        return self.values / (2.0 * np.pi)


def _kinematics(element: str, kinematics: Optional[KinematicModel]) -> KinematicModel:
    if kinematics is not None:
        return kinematics
    return CLPTModel() if element in KIRCHHOFF_ELEMENTS else FSDTModel()


def plate_rigidity() -> float:
    return E_AL * PLATE_T ** 3 / (12.0 * (1.0 - NU_AL ** 2))


def plate_frequency(parameter) -> np.ndarray:
    """Angular frequency of the aluminium plate from Leissa's parameter omega a^2 sqrt(rho t / D)."""
    return np.asarray(parameter, dtype=float) / SIDE ** 2 * np.sqrt(plate_rigidity() / (RHO_AL * PLATE_T))


def _plate(element: str, n: int, laminate: Laminate, kinematics, options) -> NamedMesh:
    named = RectangularPlateBuilder(SIDE, SIDE, n, n, element=element).build_named(
        laminate, _kinematics(element, kinematics), **options)
    return named


def _bending_only(named: NamedMesh) -> BoundaryConditions:
    return BoundaryConditions().fix(named.mesh.node_ids, [DOF.UX, DOF.UY, DOF.RZ])


def _simply_supported(named: NamedMesh, bcs: BoundaryConditions) -> BoundaryConditions:
    x_edges, y_edges = named.nodes("left") + named.nodes("right"), named.nodes("bottom") + named.nodes("top")
    bcs.fix(set(x_edges + y_edges), [DOF.UZ])
    bcs.fix(x_edges, [DOF.RX])
    return bcs.fix(y_edges, [DOF.RY])


def _result(problem: str, element: str, n: int, named: NamedMesh, modes: VibrationModes, mass: str,
            references) -> ModalBenchmarkResult:
    return ModalBenchmarkResult(problem, element, n, named.mesh.n_dof, mass, np.asarray(modes.angular_frequencies_rad_s),
                                np.asarray(references, dtype=float)[:N_MODES])


def simply_supported_parameters(count: int = N_MODES) -> np.ndarray:
    """omega a^2 sqrt(rho t / D) = pi^2 (m^2 + n^2) of the simply supported square plate, ascending."""
    waves = np.arange(1, 10)
    return np.sort((np.pi ** 2 * (waves[:, None] ** 2 + waves[None, :] ** 2)).ravel())[:count]


def plate_simply_supported(element: str, n: int, mass: str = "consistent",
                           kinematics: Optional[KinematicModel] = None, **element_options) -> ModalBenchmarkResult:
    """Square aluminium plate (a = 0.5 m, t = 5 mm), all four edges simply supported."""
    named = _plate(element, n, isotropic_laminate(E_AL, NU_AL, PLATE_T, density=RHO_AL), kinematics, element_options)
    bcs = _simply_supported(named, _bending_only(named))
    modes = vibration_modes(named.mesh, bcs, N_MODES, mass=mass)
    return _result("plate_simply_supported", element, n, named, modes, mass,
                   plate_frequency(simply_supported_parameters()))


def plate_clamped(element: str, n: int, mass: str = "consistent",
                  kinematics: Optional[KinematicModel] = None, **element_options) -> ModalBenchmarkResult:
    """Square aluminium plate (a = 0.5 m, t = 5 mm), all four edges clamped."""
    named = _plate(element, n, isotropic_laminate(E_AL, NU_AL, PLATE_T, density=RHO_AL), kinematics, element_options)
    edges = set(named.nodes("left") + named.nodes("right") + named.nodes("bottom") + named.nodes("top"))
    bcs = _bending_only(named).clamp(edges)
    modes = vibration_modes(named.mesh, bcs, N_MODES, mass=mass)
    return _result("plate_clamped", element, n, named, modes, mass, plate_frequency(LEISSA_CLAMPED))


def plate_cantilever(element: str, n: int, mass: str = "consistent",
                     kinematics: Optional[KinematicModel] = None, **element_options) -> ModalBenchmarkResult:
    """Square aluminium plate (a = 0.5 m, t = 5 mm), clamped on one edge and free on the other three."""
    named = _plate(element, n, isotropic_laminate(E_AL, NU_AL, PLATE_T, density=RHO_AL), kinematics, element_options)
    bcs = _bending_only(named).clamp(named.nodes("left"))
    modes = vibration_modes(named.mesh, bcs, N_MODES, mass=mass)
    return _result("plate_cantilever", element, n, named, modes, mass, plate_frequency(LEISSA_CANTILEVER))


def cross_ply_laminate() -> Laminate:
    """[0/90]s T300/5208, four plies of 0.625 mm (t = 2.5 mm)."""
    from laminate_constitutive_model import create_default_library

    return Laminate.from_angles(create_default_library().get("T300/5208"), [0, 90, 90, 0], 0.625e-3)


def orthotropic_plate_frequencies(D: np.ndarray, areal_density: float, a: float, b: float,
                                  count: int = N_MODES) -> np.ndarray:
    """Navier frequencies of a simply supported, specially orthotropic plate (D16 = D26 = 0, B = 0), ascending.

    omega_mn^2 = pi^4 / (rho t) [D11 (m/a)^4 + 2 (D12 + 2 D66) (m/a)^2 (n/b)^2 + D22 (n/b)^4].
    """
    m = np.arange(1, 12)[:, None] / a
    k = np.arange(1, 12)[None, :] / b
    omega2 = np.pi ** 4 / areal_density * (D[0, 0] * m ** 4 + 2.0 * (D[0, 1] + 2.0 * D[2, 2]) * m ** 2 * k ** 2
                                           + D[1, 1] * k ** 4)
    return np.sort(np.sqrt(omega2).ravel())[:count]


def cross_ply_plate(element: str, n: int, mass: str = "consistent",
                    kinematics: Optional[KinematicModel] = None, **element_options) -> ModalBenchmarkResult:
    """Simply supported square [0/90]s T300/5208 plate (a = 0.5 m, t = 2.5 mm) against the Navier series."""
    laminate = cross_ply_laminate()
    named = _plate(element, n, laminate, kinematics, element_options)
    bcs = _simply_supported(named, _bending_only(named))
    modes = vibration_modes(named.mesh, bcs, N_MODES, mass=mass)
    D = named.mesh.elements[0].section.C_ee[3:6, 3:6]
    references = orthotropic_plate_frequencies(D, laminate.areal_density(), SIDE, SIDE)
    return _result("cross_ply_plate", element, n, named, modes, mass, references)


def sanders_cylinder_frequency(m: int, n: int, radius: float, length: float, thickness: float,
                               E: float = E_AL, nu: float = NU_AL, rho: float = RHO_AL) -> float:
    """Lowest angular frequency of the (m, n) mode of a simply supported cylinder, Sanders' theory.

    Shear-diaphragm ends (v = w = 0, free u, no end moment) make u = A cos(lx) cos(n theta),
    v = B sin(lx) sin(n theta), w = C sin(lx) cos(n theta), l = m pi / L, an exact solution.
    Every membrane strain and curvature then has the same trigonometric form, so the
    strain energy is a quadratic form in (A, B, C), K, and the frequencies solve
    det(K - Omega^2 I) = 0 with Omega^2 = rho (1 - nu^2) R^2 omega^2 / E (Leissa 1973,
    ch. 2). The lowest of the three roots (the mainly radial mode) is returned.
    """
    lam = m * np.pi * radius / length
    k = thickness ** 2 / (12.0 * radius ** 2)
    # coefficients of (A, B, C) in the non-dimensional strains (x and displacements over R)
    eps_x, eps_t, gamma = np.array([-lam, 0.0, 0.0]), np.array([0.0, n, 1.0]), np.array([-n, lam, 0.0])
    kap_x, kap_t = np.array([0.0, 0.0, lam ** 2]), np.array([0.0, n, n ** 2])
    kap_xt = np.array([0.5 * n, 1.5 * lam, 2.0 * lam * n])  # Sanders: -2 w,xt + 3/2 v,x - 1/2 u,t

    def energy(a, b, c):
        return (np.outer(a, a) + np.outer(b, b) + nu * (np.outer(a, b) + np.outer(b, a))
                + 0.5 * (1.0 - nu) * np.outer(c, c))

    K = energy(eps_x, eps_t, gamma) + k * energy(kap_x, kap_t, kap_xt)
    omega2 = np.linalg.eigvalsh(K)[0]
    return float(np.sqrt(omega2 * E / (rho * (1.0 - nu ** 2))) / radius)


def cylinder_references(count: int = N_MODES, odd_axial_only: bool = True) -> np.ndarray:
    """Lowest Sanders frequencies of the benchmark cylinder, ascending (odd m only for the quarter model)."""
    R, L, t = CYLINDER["radius"], CYLINDER["length"], CYLINDER["thickness"]
    axial = range(1, 12, 2) if odd_axial_only else range(1, 12)
    values = [sanders_cylinder_frequency(m, n, R, L, t) for m in axial for n in range(0, 25)]
    return np.sort(values)[:count]


def cylinder(element: str, n: int, mass: str = "consistent",
             kinematics: Optional[KinematicModel] = None, **element_options) -> ModalBenchmarkResult:
    """Simply supported aluminium cylinder (R = 0.5 m, L = 1 m, t = 5 mm), one quarter with symmetry."""
    R, L, t = CYLINDER["radius"], CYLINDER["length"], CYLINDER["thickness"]
    named = CylindricalPanelBuilder(R, L / 2, n, 3 * n, 0.0, 180.0, element=element).build_named(
        isotropic_laminate(E_AL, NU_AL, t, density=RHO_AL), _kinematics(element, kinematics), **element_options)
    bcs = BoundaryConditions()
    bcs.fix(named.nodes("x0"), [DOF.UY, DOF.UZ, DOF.RX])                       # shear diaphragm at the end
    bcs.fix(named.nodes("x1"), [DOF.UX, DOF.RY, DOF.RZ])                       # symmetry plane x = L/2
    bcs.fix(named.nodes("phi0") + named.nodes("phi1"), [DOF.UZ, DOF.RX, DOF.RY])  # symmetry plane z = 0
    modes = vibration_modes(named.mesh, bcs, N_MODES, mass=mass)
    return _result("cylinder", element, n, named, modes, mass, cylinder_references())


PROBLEMS: Dict[str, Callable[..., ModalBenchmarkResult]] = {
    "plate_simply_supported": plate_simply_supported,
    "plate_clamped": plate_clamped,
    "plate_cantilever": plate_cantilever,
    "cross_ply_plate": cross_ply_plate,
    "cylinder": cylinder,
}

__all__ = ["CYLINDER", "KIRCHHOFF_ELEMENTS", "LEISSA_CANTILEVER", "LEISSA_CLAMPED", "ModalBenchmarkResult", "PROBLEMS",
           "cross_ply_laminate", "cross_ply_plate", "cylinder", "cylinder_references", "orthotropic_plate_frequencies",
           "plate_cantilever", "plate_clamped", "plate_frequency", "plate_rigidity", "plate_simply_supported",
           "sanders_cylinder_frequency", "simply_supported_parameters"]
