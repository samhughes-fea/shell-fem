"""Natural frequencies and whirl of a shell structure that spins about a fixed axis.

The steady state is solved first (the centrifugal load, and any loads that do not
depend on the speed), then the modes about it in the frame that spins with the
structure. Nothing here models a hub, a shaft or bearings: the supports turn with the
structure.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterator, Optional, Sequence, Tuple

import numpy as np

from shell_fem.pre_processing.containers.boundary_conditions import BoundaryConditions
from shell_fem.pre_processing.load_library.load_case import LoadCase
from shell_fem.processing.eigenpairs import expand_modes, negative_eigenvalues, reduce_matrices, vibration_eigenpairs
from shell_fem.processing.stage_log import stage
from shell_fem.processing.static.operations.assembly import AssembleGlobalSystem
from shell_fem.processing.vibration.operations import AssembleMassMatrix
from shell_fem.processing.vibration.rotating import (AssembleRotatingSystem, RotatingSystem, gyroscopic_eigenpairs,
                                                     whirl_ratio)
from shell_fem.simulation_runner.shell_mesh import as_shell_mesh
from shell_fem.simulation_runner.static.linear_static_simulation import StructuralGlobalSolver


@dataclass(frozen=True)
class RotatingModes:
    """Modes of a spinning structure at one speed, seen from the spinning frame.

    ``spin_rate`` is in rad/s. ``angular_frequencies_rad_s`` and ``frequencies_hz``
    ascend together. ``modes`` (n_dof, n_modes) is complex: the motion is the real part of
    phi e^{(growth + i omega) t}, scaled to phi^H M phi = 1. ``growth_rates`` (1/s) are zero for a stable
    mode; a positive one is an instability, at zero frequency a divergence.
    ``whirl`` is the sense of the motion about the spin axis: 1 forward (the way the
    structure spins), -1 backward, 0 in a plane that holds the axis.
    ``negative_stiffness`` counts the negative eigenvalues of the stiffness in the
    spinning frame. At 0 every mode of the structure is stable, not only those listed;
    above it Coriolis may still hold the structure stable, as on a shaft past its last
    critical speed, or a mode grows, perhaps faster than those listed.
    """

    spin_rate: float
    angular_frequencies_rad_s: np.ndarray
    frequencies_hz: np.ndarray
    growth_rates: np.ndarray
    whirl: np.ndarray
    modes: np.ndarray
    negative_stiffness: int = 0

    def __len__(self) -> int:
        return int(self.angular_frequencies_rad_s.size)

    @property
    def stable(self) -> bool:
        """Whether none of these modes grows."""
        return bool(np.all(self.growth_rates <= 0.0))


@dataclass(frozen=True)
class CampbellDiagram:
    """Modes of a structure at a range of spin rates.

    The arrays have shape (n_speeds, n_modes) and hold each speed's modes in ascending
    frequency; curves that cross change column.
    """

    results: Tuple[RotatingModes, ...]

    @property
    def spin_rates(self) -> np.ndarray:
        return np.array([r.spin_rate for r in self.results])

    @property
    def angular_frequencies_rad_s(self) -> np.ndarray:
        return np.array([r.angular_frequencies_rad_s for r in self.results])

    @property
    def frequencies_hz(self) -> np.ndarray:
        return np.array([r.frequencies_hz for r in self.results])

    @property
    def growth_rates(self) -> np.ndarray:
        return np.array([r.growth_rates for r in self.results])

    @property
    def whirl(self) -> np.ndarray:
        return np.array([r.whirl for r in self.results])

    def __iter__(self) -> Iterator[RotatingModes]:
        return iter(self.results)

    def __len__(self) -> int:
        return len(self.results)

    def __getitem__(self, k: int) -> RotatingModes:
        return self.results[k]


def rotating_modes(mesh, bcs: BoundaryConditions, omega: float, axis: Sequence[float] = (0.0, 1.0, 0.0),
                   origin: Sequence[float] = (0.0, 0.0, 0.0), n_modes: int = 6, load_case: Optional[LoadCase] = None,
                   static_bcs: Optional[BoundaryConditions] = None, mass: str = "consistent", coriolis: bool = True,
                   shift: float = 0.0) -> RotatingModes:
    """Natural frequencies of a shell structure spinning at ``omega`` (rad/s) about an axis.

    ``axis`` and ``origin`` are those of ``LoadCase.add_centrifugal``. The steady state is
    the linear static solution of the centrifugal load plus ``load_case`` (loads that do not
    depend on the speed, a tension or a temperature say); its stresses stiffen the
    structure, and the vibration problem in the spinning frame adds spin softening and
    Coriolis:

        (K + K_sigma - omega^2 S) phi + i w omega G phi - w^2 M phi = 0.

    ``bcs`` are homogeneous supports that turn with the structure. ``static_bcs`` replaces
    them for the steady state only, for a free or partly free body that needs a
    support against rigid motion there. ``coriolis=False`` leaves G out, a common
    approximation for a stiff blade, whose modes are then real. ``shift`` (rad/s) asks for the modes
    nearest it instead of the lowest; a body with a mode at zero frequency needs one.

    Frequencies are those an observer on the structure sees. For a wave cos(n theta - w t) round a
    body of revolution a fixed observer sees w + n omega.
    """
    return campbell_diagram(mesh, bcs, [omega], axis, origin, n_modes, load_case, static_bcs, mass, coriolis, shift)[0]


def campbell_diagram(mesh, bcs: BoundaryConditions, omegas: Sequence[float], axis: Sequence[float] = (0.0, 1.0, 0.0),
                     origin: Sequence[float] = (0.0, 0.0, 0.0), n_modes: int = 6,
                     load_case: Optional[LoadCase] = None, static_bcs: Optional[BoundaryConditions] = None,
                     mass: str = "consistent", coriolis: bool = True, shift: float = 0.0) -> CampbellDiagram:
    """``rotating_modes`` at each spin rate of ``omegas`` (rad/s), on one assembly and one static solve."""
    speeds = [float(w) for w in omegas]
    if not speeds:
        raise ValueError("give at least one spin rate")
    if shift != 0.0 and not coriolis:
        raise ValueError("shift needs coriolis=True")
    with stage("shell_fem", "shell_rotating_vibration"):
        shell = as_shell_mesh(mesh)
        system = _rotating_system(shell, bcs, axis, origin, load_case, static_bcs, mass)
        T, (K, K_c, S, G, M), _ = reduce_matrices(shell, bcs, system.stiffness, system.centrifugal_stiffness,
                                                  system.spin_softening, system.gyroscopic, system.mass)
        reduced = RotatingSystem(K, K_c, S, G, M)
        results = []
        for omega in speeds:
            with stage("shell_fem", "eigen_solve") as rec:
                results.append(_solve(reduced, T, omega, n_modes, coriolis, shift))
                rec.set("modes", len(results[-1]))
    return CampbellDiagram(tuple(results))


def _rotating_system(shell, bcs, axis, origin, load_case, static_bcs, mass) -> RotatingSystem:
    if any(element.laminate.areal_density() <= 0.0 for element in shell.elements):
        raise ValueError("vibration needs a positive laminate density on every element")
    if load_case is not None and load_case.centrifugal_loads:
        raise ValueError("load_case holds a centrifugal load; the spin rate already gives it")
    assemble = AssembleRotatingSystem(shell, axis)
    cases = [LoadCase("unit spin").add_centrifugal(1.0, origin=origin, axis=axis)]
    if load_case is not None:
        cases.append(load_case)
    solutions = StructuralGlobalSolver().solve_many(shell, static_bcs if static_bcs is not None else bcs, cases)
    K = AssembleGlobalSystem(shell, bcs).run().K
    M = AssembleMassMatrix(shell, matrix=mass).run()
    return assemble.run(K, M, solutions[0], solutions[1] if load_case is not None else None)


def _solve(system: RotatingSystem, T, omega: float, n_modes: int, coriolis: bool, shift: float) -> RotatingModes:
    K = system.stiffness_at(omega)
    negative = negative_eigenvalues(K) if coriolis else 0  # without Coriolis the solve checks it and raises
    if coriolis and (omega != 0.0 or shift != 0.0):
        w, growth, phi = gyroscopic_eigenpairs(K, system.mass, system.gyroscopic_at(omega), n_modes, shift)
    else:
        w, real = vibration_eigenpairs(K, system.mass, n_modes, prestressed=True)
        growth, phi = np.zeros_like(w), real.astype(complex)
    whirl = whirl_ratio(phi, system.mass, system.gyroscopic)
    modes = expand_modes(T, phi.real) + 1j * expand_modes(T, phi.imag)
    return RotatingModes(omega, w, w / (2.0 * np.pi), growth, whirl, modes, negative)
