"""Spinning and prestressed structures with closed-form or beam-theory frequencies (R12, V9).

Each problem runs ``rotating_modes``, ``campbell_diagram`` or ``vibration_modes`` with a
prestress, and sets the frequencies beside a reference:

- ``spinning_ring``: a thin ring, free in its plane, spinning about its axis. The reference
  (``ring_frequencies``) is the exact solution of the thin ring with hoop tension,
  spin softening and Coriolis; for an inextensible ring it is Bryan's split of each pair
  of waves into a forward and a backward one (``bryan_frequencies``; Bryan 1890).
- ``rotating_strip``: a slender cantilever plate turning about an axis through its root,
  flapping out of the plane of rotation or in it, optionally pulled at its tip. The
  reference (``rotating_beam_parameters``) is a converged Ritz solution of the
  Euler-Bernoulli beam (the rotating values are those of Wright et al. 1982).
- ``coned_strip``: the strip set at an angle to the plane of rotation, so flexible that the
  rotation straightens it towards that plane. The reference (``coned_beam_parameters``) is an
  inextensible beam with unlimited rotations, solved on its own by Ritz and Newton.
- ``spinning_box``: the R1 box, longer, spinning about its own long axis; the first two
  modes against two coupled oscillators at the box's frequencies at rest
  (``whirl_frequencies``), including the speeds between them, where it diverges.
- ``rotating_plate``: the square cantilever plate of ``vibration_benchmarks``,
  turning about an axis through its root: thick enough to stay flat, or thin (``thickness=``),
  when it untwists towards the plane of rotation. Its reference is CalculiX (Example 46).

``box_blade_modes`` and ``box_under_tension`` are the rest of roadmap case R8: the box
turning like a blade and the box under a dead axial load, for the section model to compare with.

References: G. H. Bryan, "On the beats in the vibrations of a revolving cylinder or
bell", Proc. Cambridge Philos. Soc. 7 (1890) 101-111; A. D. Wright, C. E. Smith, R. W.
Thresher and J. L. C. Wang, "Vibration modes of centrifugally stiffened beams",
J. Appl. Mech. 49 (1982) 197-202.
"""

from __future__ import annotations

from typing import Optional, Sequence, Tuple

import numpy as np

from laminate_constitutive_model.laminate_kinematics import FSDTModel
from shell_fem.pre_processing.containers.boundary_conditions import BoundaryConditions
from shell_fem.pre_processing.containers.mesh import DOF
from shell_fem.pre_processing.load_library.load_case import LoadCase
from shell_fem.pre_processing.mesh_library.blade import BladeMesh
from shell_fem.pre_processing.mesh_library.builders import CylindricalPanelBuilder, NamedMesh, RectangularPlateBuilder
from shell_fem.simulation_runner.static.linear_static_simulation import StructuralGlobalSolver
from shell_fem.simulation_runner.vibration.rotating_simulation import (CampbellDiagram, campbell_diagram,
                                                                       rotating_modes)
from shell_fem.simulation_runner.vibration.vibration_simulation import VibrationModes, vibration_modes
from shell_fem.verification.section_reference_cases import BOX, box_blade
from shell_fem.verification.shell_benchmarks import isotropic_laminate

E_AL, NU_AL, RHO_AL = 70.0e9, 0.3, 2700.0
RING = dict(radius=0.5, thickness=0.005, width=0.03)
STRIP = dict(length=1.0, width=0.05, thickness=0.01)
PLATE = dict(side=0.5, thickness=0.025)
#: Length of the R8 box in metres, twenty times its height so that it bends as a beam.
BOX_LENGTH = 4.0


# ---------------------------------------------------------------- the spinning ring
def ring_frequencies(n: int, omega: float) -> Tuple[float, float]:
    """Forward and backward bending-wave frequencies (rad/s, spinning frame) of the ring with n waves.

    A wave w = W cos(n theta + s t), v = V sin(n theta + s t) turns the ring's energies
    into 2 x 2 forms in (W, V): hoop stretch (v' + w)/R and curvature (v' - w'')/R^2 under
    plane strain, the hoop tension rho h Omega^2 R^2 acting on the squares of the
    displacement gradient, and the kinetic energy of u' + Omega x (r + u). The two roots
    s of small size are the bending waves: s < 0 travels forward.
    """
    R, h = RING["radius"], RING["thickness"]
    m, C = RHO_AL * h, E_AL * h / (1.0 - NU_AL ** 2)
    D, tension = C * h ** 2 / 12.0, m * omega ** 2 * R ** 2
    stretch, slope, curvature = np.array([1.0, n]) / R, np.array([n, 1.0]) / R, np.array([n ** 2, n]) / R ** 2
    K = (C * np.outer(stretch, stretch) + D * np.outer(curvature, curvature)
         + tension * (np.outer(stretch, stretch) + np.outer(slope, slope)) - m * omega ** 2 * np.eye(2))
    G = -2.0 * omega * np.array([[0.0, 1.0], [1.0, 0.0]])
    roots = np.linalg.eigvals(np.block([[np.zeros((2, 2)), np.eye(2)], [K / m, G]])).real
    slow = roots[np.argsort(np.abs(roots))[:2]]
    return float(-np.min(slow)), float(np.max(slow))


def bryan_frequencies(n: int, omega: float) -> Tuple[float, float]:
    """The same two frequencies for an inextensible ring, in closed form.

    sqrt(w0^2 + (Omega n (n^2 - 1) / (n^2 + 1))^2) -+ 2 n Omega / (n^2 + 1), with w0 the
    frequency at rest: Bryan's split about a mean raised by the hoop tension.
    """
    R, h = RING["radius"], RING["thickness"]
    D = E_AL * h ** 3 / (12.0 * (1.0 - NU_AL ** 2))
    at_rest = D * n ** 2 * (n ** 2 - 1) ** 2 / (RHO_AL * h * R ** 4 * (n ** 2 + 1))
    mean = np.sqrt(at_rest + (omega * n * (n ** 2 - 1) / (n ** 2 + 1)) ** 2)
    split = 2.0 * n * omega / (n ** 2 + 1)
    return float(mean - split), float(mean + split)


def ring_model(element: str = "quad8_curved", n: int = 24) -> Tuple[NamedMesh, BoundaryConditions, BoundaryConditions]:
    """The ring (n elements round), its supports in vibration and those of its steady state.

    Motion along the axis and rotations out of the plane are held, which is plane strain; in
    its plane the ring is free, so the steady state holds three rigid motions more.
    """
    named = CylindricalPanelBuilder(RING["radius"], RING["width"], 1, n, 0.0, 360.0, element=element).build_named(
        isotropic_laminate(E_AL, NU_AL, RING["thickness"], density=RHO_AL), FSDTModel())
    held = [DOF.UX, DOF.RY, DOF.RZ]
    free, steady = (BoundaryConditions().fix(named.mesh.node_ids, held) for _ in range(2))
    nodes, xyz = list(named.mesh.node_ids), named.mesh.coordinates_array()
    steady.fix([nodes[int(np.argmax(xyz[:, 1]))], nodes[int(np.argmin(xyz[:, 1]))]], [DOF.UZ])
    steady.fix([nodes[int(np.argmax(xyz[:, 2]))]], [DOF.UY])
    return named, free, steady


def spinning_ring(omega: float, element: str = "quad8_curved", n: int = 24, waves: Sequence[int] = (2, 3, 4)
                  ) -> Tuple[np.ndarray, np.ndarray]:
    """(computed, reference) frequencies of shape (waves, 2), each row a forward and a backward wave.

    A mode's wave number and direction are read from its shape, not from its place in
    the list: the split makes the families cross as the speed rises.
    """
    named, free, steady = ring_model(element, n)
    reference = np.array([ring_frequencies(k, omega) for k in waves])
    modes = rotating_modes(named.mesh, free, omega, axis=(1.0, 0.0, 0.0), n_modes=4 * len(waves) + 6,
                           static_bcs=steady, shift=float(np.mean(reference)))
    xyz, dofs = named.mesh.coordinates_array(), named.mesh.standard_dof_indices()
    theta = np.arctan2(xyz[:, 2], xyz[:, 1])
    radial = np.cos(theta)[:, None] * modes.modes[dofs[:, 1]] + np.sin(theta)[:, None] * modes.modes[dofs[:, 2]]
    computed = np.empty((len(waves), 2))
    for i, k in enumerate(waves):
        for j, sign in enumerate((-1.0, 1.0)):  # e^{i(w t - k theta)} travels forward
            content = np.abs(np.exp(-1j * sign * k * theta) @ radial) / np.sqrt(np.sum(np.abs(radial) ** 2, axis=0))
            if omega == 0.0:  # standing waves: either of the pair
                content = content + np.abs(np.exp(1j * sign * k * theta) @ radial)
            computed[i, j] = modes.angular_frequencies_rad_s[int(np.argmax(content))]
    return computed, reference


# ---------------------------------------------------------------- the rotating beam
def rotating_beam_parameters(speed: float = 0.0, plane: str = "flap", tension: float = 0.0, count: int = 3,
                             terms: int = 14) -> np.ndarray:
    """Frequencies w L^2 sqrt(rho A / EI) of a cantilever beam turning about an axis through its root.

    ``speed`` is Omega L^2 sqrt(rho A / EI) and ``tension`` a dead axial tip force P L^2 / EI.
    ``plane`` is "flap" (motion along the axis, tension stiffening only) or "lag" (in the
    plane of rotation, spin softening as well). Ritz with x^2 times Legendre polynomials,
    converged to all printed digits: 3.6816, 4.1373 and 13.170 for the first flap mode at
    speeds 1, 2 and 12.
    """
    if plane not in ("flap", "lag"):
        raise ValueError("plane must be 'flap' or 'lag'")
    points, weights = np.polynomial.legendre.leggauss(terms + 6)
    x, w = 0.5 * (points + 1.0), 0.5 * weights
    shapes = [np.polynomial.Polynomial([0.0, 0.0, 1.0]) * np.polynomial.Legendre.basis(k, domain=[0.0, 1.0]).convert(
        kind=np.polynomial.Polynomial) for k in range(terms)]
    f, df, d2f = (np.array([p.deriv(order)(x) if order else p(x) for p in shapes]) for order in range(3))
    axial = tension + 0.5 * speed ** 2 * (1.0 - x ** 2)
    M = (f * w) @ f.T
    K = (d2f * w) @ d2f.T + (df * (w * axial)) @ df.T - (speed ** 2 * M if plane == "lag" else 0.0)
    L = np.linalg.cholesky(M)
    A = np.linalg.solve(L, np.linalg.solve(L, K).T)
    return np.sqrt(np.linalg.eigvalsh(0.5 * (A + A.T))[:count])


def _strip(element: str, n: int) -> Tuple[NamedMesh, BoundaryConditions, float]:
    L, b, h = STRIP["length"], STRIP["width"], STRIP["thickness"]
    named = RectangularPlateBuilder(L, b, n, 1, origin=(0.0, -b / 2.0, 0.0), element=element).build_named(
        isotropic_laminate(E_AL, 0.0, h, density=RHO_AL), FSDTModel())
    return named, BoundaryConditions().clamp(named.nodes("left")), float(np.sqrt(12.0 * RHO_AL / E_AL) * L ** 2 / h)


def rotating_strip(speed: float, plane: str = "flap", element: str = "quad8", n: int = 12, coriolis: bool = True,
                   tension: float = 0.0) -> Tuple[np.ndarray, np.ndarray]:
    """(computed, reference) first two bending parameters of the strip across its thin side (nu = 0).

    The axis is normal to the strip in "flap" and along its width in "lag".
    """
    named, bcs, scale = _strip(element, n)
    load: Optional[LoadCase] = None
    if tension:
        force = tension * E_AL * STRIP["thickness"] ** 3 / 12.0 / STRIP["length"] ** 2  # per unit width
        load = LoadCase("tension").add_line_load(named.nodes("right"), (force, 0.0, 0.0))
    axis = (0.0, 0.0, 1.0) if plane == "flap" else (0.0, 1.0, 0.0)
    modes = rotating_modes(named.mesh, bcs, speed / scale, axis=axis, n_modes=4, load_case=load, coriolis=coriolis)
    w = np.abs(modes.modes[named.mesh.standard_dof_indices()[:, 2]])
    v = np.abs(modes.modes[named.mesh.standard_dof_indices()[:, 1]])
    out_of_plane = np.flatnonzero(w.max(axis=0) > v.max(axis=0))[:2]
    return (modes.angular_frequencies_rad_s[out_of_plane] * scale,
            rotating_beam_parameters(speed, plane, tension, 2))


def coned_beam_parameters(speed: float, cone_angle: float, count: int = 2, terms: int = 12) -> Tuple[np.ndarray, float]:
    """(frequencies w L^2 sqrt(rho A / EI), tip deflection / L) of a coned beam turning about its root.

    The beam starts at ``cone_angle`` (degrees) to the plane of rotation and moves only in the
    plane that holds the axis. It is inextensible, with bending strain theta', theta(s) being
    its slope from the undeformed line. With r the distance from the axis, the steady state
    makes 1/2 int theta'^2 - speed^2/2 int r^2 stationary, and small motion about it has the
    kinetic energy of x' and z'. theta is s times Legendre polynomials; Newton raises the speed
    in ten steps. The deflection is across the undeformed line.
    """
    points, weights = np.polynomial.legendre.leggauss(terms + 12)
    s, w = 0.5 * (points + 1.0), 0.5 * weights
    legendre = np.polynomial.Legendre
    integral = np.array([legendre.basis(k, domain=[0.0, 1.0]).integ(lbnd=0.0)(s) for k in range(s.size)]).T
    norm = np.array([legendre.basis(k, domain=[0.0, 1.0])(s) * w * (2 * k + 1) for k in range(s.size)])
    from_root = integral @ norm  # values at the points -> their integral from 0 to each point
    shapes = [np.polynomial.Polynomial([0.0, 1.0]) * legendre.basis(k, domain=[0.0, 1.0]).convert(
        kind=np.polynomial.Polynomial) for k in range(terms)]
    phi, dphi = np.array([p(s) for p in shapes]), np.array([p.deriv()(s) for p in shapes])
    bending, cone = (dphi * w) @ dphi.T, np.radians(cone_angle)

    def state(q, omega):
        theta = q @ phi
        x, z = from_root @ np.cos(theta), from_root @ np.sin(theta)
        x_q, z_q = -(phi * np.sin(theta)) @ from_root.T, (phi * np.cos(theta)) @ from_root.T
        r, r_q = np.cos(cone) * x - np.sin(cone) * z, np.cos(cone) * x_q - np.sin(cone) * z_q
        outboard = (r * w) @ from_root  # the integral of r from each point to the tip, times the weight
        r_qq = (phi * (outboard * (np.sin(cone) * np.sin(theta) - np.cos(cone) * np.cos(theta)))) @ phi.T
        gradient = bending @ q - omega ** 2 * r_q @ (w * r)
        hessian = bending - omega ** 2 * ((r_q * w) @ r_q.T + r_qq)
        return gradient, hessian, (x_q * w) @ x_q.T + (z_q * w) @ z_q.T, float(w @ np.sin(theta))

    q = np.zeros(terms)
    for omega in np.linspace(0.0, speed, 11):
        for _ in range(50):
            gradient, hessian, _, _ = state(q, omega)
            dq = np.linalg.solve(hessian, gradient)
            q = q - dq
            if np.max(np.abs(dq)) < 1e-12:
                break
    _, hessian, M, tip = state(q, speed)
    L = np.linalg.cholesky(M)
    A = np.linalg.solve(L, np.linalg.solve(L, hessian).T)
    return np.sqrt(np.linalg.eigvalsh(0.5 * (A + A.T))[:count]), tip


def coned_strip(speed: float, cone_angle: float = 30.0, steady_state: str = "nonlinear",
                element: str = "quad8_curved", n: int = 12) -> Tuple[np.ndarray, float]:
    """(first two flap parameters, tip deflection / L) of the strip coned out of the plane of rotation.

    Held in the plane of its length and the axis, where Coriolis does nothing, as in
    ``coned_beam_parameters``. The flat Quad8 and the Tri6 need more elements than the curved
    Quad8 here: once bent, their membrane locks a little (1.2% at 12 elements, 0.1% at 24).
    """
    named, bcs, scale = _strip(element, n)
    bcs.fix(named.mesh.node_ids, [DOF.UY, DOF.RX, DOF.RZ])
    cone = np.radians(cone_angle)
    modes = rotating_modes(named.mesh, bcs, speed / scale, axis=(float(np.sin(cone)), 0.0, float(np.cos(cone))),
                           n_modes=2, steady_state=steady_state)
    assert modes.steady_displacements is not None
    tip = [modes.steady_displacements[named.mesh.dof_index(k, DOF.UZ)] for k in named.nodes("right")]
    return modes.angular_frequencies_rad_s * scale, float(np.mean(tip)) / STRIP["length"]


# ---------------------------------------------------------------- the rotating plate
def plate_time_scale(thickness: Optional[float] = None) -> float:
    """sqrt(rho h a^4 / D) of the plate (s): frequencies and speeds times it are dimensionless."""
    a, h = PLATE["side"], PLATE["thickness"] if thickness is None else thickness
    return float(np.sqrt(12.0 * RHO_AL * (1.0 - NU_AL ** 2) / E_AL) * a ** 2 / h)


def plate_model(element: str = "quad8", n: int = 8, thickness: Optional[float] = None
                ) -> Tuple[NamedMesh, BoundaryConditions]:
    """The square plate in the plane z = 0, clamped along x = 0."""
    a, h = PLATE["side"], PLATE["thickness"] if thickness is None else thickness
    named = RectangularPlateBuilder(a, a, n, n, origin=(0.0, -a / 2.0, 0.0), element=element).build_named(
        isotropic_laminate(E_AL, NU_AL, h, density=RHO_AL), FSDTModel())
    return named, BoundaryConditions().clamp(named.nodes("left"))


def plate_axis(setting_angle: float) -> Tuple[float, float, float]:
    """Spin axis through the root for a plate set at an angle (degrees) to the plane of rotation."""
    angle = np.radians(setting_angle)
    return 0.0, float(np.sin(angle)), float(np.cos(angle))


def rotating_plate(speeds: Sequence[float], setting_angle: float = 0.0, element: str = "quad8", n: int = 8,
                   n_modes: int = 5, thickness: Optional[float] = None, steady_state: str = "linear"
                   ) -> CampbellDiagram:
    """Campbell diagram of the plate at dimensionless ``speeds`` Omega sqrt(rho h a^4 / D)."""
    named, bcs = plate_model(element, n, thickness)
    return campbell_diagram(named.mesh, bcs, [float(s) / plate_time_scale(thickness) for s in speeds],
                            axis=plate_axis(setting_angle), n_modes=n_modes, steady_state=steady_state)


# ---------------------------------------------------------------- R8: the box
def whirl_frequencies(first: float, second: float, omega: float) -> np.ndarray:
    """Roots w (complex, rad/s) of two equal masses on springs at right angles, turning at ``omega``.

    (w1^2 - Omega^2 - w^2)(w2^2 - Omega^2 - w^2) = 4 Omega^2 w^2, the first pair of a shaft
    with two bending stiffnesses in its own frame. For Omega between w1 and w2 one root
    is imaginary: the shaft diverges. With w1 = w2 they are w1 -+ Omega.
    """
    a, b = first ** 2 - omega ** 2, second ** 2 - omega ** 2
    roots = np.roots([1.0, -(a + b + 4.0 * omega ** 2), a * b]).astype(complex)
    return np.sqrt(roots[np.argsort(roots.real)])


def r8_box(element: str = "quad8", n: int = 2) -> Tuple[BladeMesh, BoundaryConditions]:
    """The R1 box section on a length of 4 m, clamped at z = 0."""
    blade = box_blade(element, n, length=BOX_LENGTH)
    return blade, BoundaryConditions().clamp(blade.node_sets["root"])


def spinning_box(omegas: Sequence[float], element: str = "quad8", n: int = 2, n_modes: int = 4) -> CampbellDiagram:
    """R8: the box spinning about its own long axis (z) at ``omegas`` (rad/s)."""
    blade, bcs = r8_box(element, n)
    return campbell_diagram(blade.mesh, bcs, omegas, axis=(0.0, 0.0, 1.0), n_modes=n_modes)


def box_blade_modes(omegas: Sequence[float], element: str = "quad8", n: int = 2, n_modes: int = 4) -> CampbellDiagram:
    """R8: the box turning like a blade, about the y axis through its root."""
    blade, bcs = r8_box(element, n)
    return campbell_diagram(blade.mesh, bcs, omegas, axis=(0.0, 1.0, 0.0), n_modes=n_modes)


def box_under_tension(force: float, element: str = "quad8", n: int = 2, n_modes: int = 4) -> VibrationModes:
    """R8: the box at rest under a dead axial tip force (N, tension positive)."""
    blade, bcs = r8_box(element, n)
    perimeter = 2.0 * (BOX["width"] + BOX["height"])
    load = LoadCase("tension").add_line_load(blade.node_sets["tip"], (0.0, 0.0, force / perimeter))
    prestress = StructuralGlobalSolver().solve(blade.mesh, bcs, load)
    return vibration_modes(blade.mesh, bcs, n_modes, prestress=prestress)


__all__ = ["BOX_LENGTH", "PLATE", "RING", "STRIP", "box_blade_modes", "box_under_tension",
           "bryan_frequencies", "coned_beam_parameters", "coned_strip", "plate_axis", "plate_model", "plate_time_scale", "r8_box", "ring_frequencies",
           "ring_model", "rotating_beam_parameters", "rotating_plate", "rotating_strip", "spinning_box",
           "spinning_ring", "whirl_frequencies"]
