"""Arc-length runner: path following through limit points, snap-back and bifurcations.

Sequence:

    AssembleLoadVector (reference load F), ConstraintEliminator (U = T q + lambda g)
    factorise the tangent at the undeformed state; the first arc follows from
    ``initial_load_factor``
    repeat until a stop condition:
        ArcLengthEquilibrium: predictor along K_T^-1 p, Crisfield corrector
        on failure halve the arc and retry; on success record the step, factorise the
        tangent there (determinant sign, negative pivots) and adapt the arc to the
        number of iterations
    find the critical points: limit points where the load factor turns, bifurcations
    where the tangent's negative-pivot count (or determinant sign) changes without a
    turn; refine each by interpolation

The load factor multiplies the load case and any prescribed values, as in
``GeometricNonlinearRunner``. ``ModalImperfection`` seeds an imperfection.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field
from typing import Callable, List, Optional

import numpy as np

from shell_fem.pre_processing.containers.boundary_conditions import BoundaryConditions
from shell_fem.pre_processing.containers.mesh import FEAMesh
from shell_fem.pre_processing.load_library.load_case import LoadCase
from shell_fem.processing.nonlinear.arc_length import ArcLengthEquilibrium, TangentFactor, factor_tangent
from shell_fem.processing.nonlinear.imperfections import ModalImperfection
from shell_fem.processing.nonlinear.operations import (
    AssembleFollowerPressure,
    AssembleTangentSystem,
    NonlinearState,
    _with_follower,
    without_pressure,
)
from shell_fem.processing.static.operations.assembly import AssembleLoadVector
from shell_fem.processing.static.operations.constraints import ConstraintEliminator
from shell_fem.processing.static.operations.linear_solvers import HAVE_SCIPY, _spla
from shell_fem.processing.stage_log import stage
from shell_fem.simulation_runner.nonlinear.geometric_nonlinear_simulation import (
    GeometricNonlinearRunner,
    NonlinearStaticResults,
    NonlinearStep,
)


@dataclass(frozen=True)
class CriticalPoint:
    """A limit point or bifurcation found along an arc-length path.

    ``kind`` is ``"limit"`` (the load factor turns: ``maximum`` tells which way) or
    ``"bifurcation"`` (the tangent turns indefinite with no turn in load; ``maximum``
    is False).
    ``load_factor`` is the refined estimate, ``bracket`` the load factors of the two
    converged steps either side, and ``step`` the index of the later one in
    ``results.steps``.
    """

    kind: str
    load_factor: float
    bracket: tuple
    step: int
    maximum: bool = True


@dataclass
class ArcLengthResults(NonlinearStaticResults):
    """Converged arc-length steps in path order (the load factor may fall as well as rise).

    ``path_length`` is the cumulative arc at each step; ``negative_pivots`` and
    ``determinant_signs`` describe the tangent there (``negative_pivots`` is None
    where the factorisation pivoted). ``stop_reason`` says why the path ended.
    """

    critical_points: List[CriticalPoint] = field(default_factory=list)
    stop_reason: str = ""
    path_length: np.ndarray = field(default_factory=lambda: np.zeros(0))
    negative_pivots: List[Optional[int]] = field(default_factory=list)
    determinant_signs: List[int] = field(default_factory=list)

    @property
    def limit_points(self) -> List[CriticalPoint]:
        return [c for c in self.critical_points if c.kind == "limit"]

    @property
    def bifurcations(self) -> List[CriticalPoint]:
        return [c for c in self.critical_points if c.kind == "bifurcation"]

    @property
    def first_limit_load_factor(self) -> float:
        """The load factor at the first maximum along the path (collapse under load control)."""
        for c in self.critical_points:
            if c.kind == "limit" and c.maximum:
                return c.load_factor
        raise ValueError(f"the path has no limit point (it stopped: {self.stop_reason})")

    @property
    def peak_load_factor(self) -> float:
        """The largest converged load factor on the path."""
        return float(self.load_factors.max())


class ArcLengthRunner:
    """Geometrically nonlinear static analysis by the arc-length method.

    >>> results = ArcLengthRunner(mesh, bcs, load, initial_load_factor=0.1, max_load_factor=2.0).execute().get_results()
    >>> results.first_limit_load_factor, results.critical_points

    The first step is sized to give ``initial_load_factor`` along the starting tangent;
    later arcs scale by ``sqrt(target_iterations / iterations)`` (between 0.5 and 2),
    within ``min_arc`` and ``max_arc`` times the first one. A step that fails halves
    the arc. The path stops after ``max_steps`` steps, once the load factor passes
    ``max_load_factor`` or falls below ``min_load_factor``, once a translation passes
    ``max_displacement``, after ``stop_after_limits`` limit points (maxima and
    minima), or when the arc falls below its minimum; ``stop_reason`` says which.
    ``refine_bifurcations`` interpolates the tangent's eigenvalue nearest zero between
    the two steps that bracket a bifurcation (one shift-invert solve on each side).
    ``pressure="follower"`` makes the load case's pressure follow the deformed surface
    (``AssembleFollowerPressure``), as in ``GeometricNonlinearRunner``. ``on_step(k, step)``
    is called after each converged step (k from 1), for progress reports on long runs.
    """

    def __init__(
        self,
        mesh: FEAMesh,
        bcs: BoundaryConditions,
        load_case: LoadCase,
        initial_load_factor: float = 0.1,
        max_steps: int = 100,
        max_load_factor: Optional[float] = None,
        min_load_factor: Optional[float] = None,
        max_displacement: Optional[float] = None,
        stop_after_limits: Optional[int] = None,
        target_iterations: int = 5,
        min_arc: float = 1.0e-4,
        max_arc: float = 4.0,
        tolerance: float = 1.0e-6,
        max_iterations: int = 25,
        second_order: Optional[bool] = None,
        imperfection: Optional[ModalImperfection] = None,
        refine_bifurcations: bool = True,
        pressure: str = "dead",
        on_step: Optional[Callable[[int, NonlinearStep], None]] = None,
    ):
        if pressure not in ("dead", "follower"):
            raise ValueError("pressure must be 'dead' or 'follower'")
        if initial_load_factor == 0.0:
            raise ValueError("initial_load_factor must not be zero")
        if max_steps < 1:
            raise ValueError("max_steps must be at least 1")
        if not 0.0 < min_arc <= 1.0 <= max_arc:
            raise ValueError("need 0 < min_arc <= 1 <= max_arc (fractions of the first arc)")
        self.mesh = mesh
        self.bcs = bcs
        self.load_case = load_case
        self.initial_load_factor = float(initial_load_factor)
        self.max_steps = int(max_steps)
        self.max_load_factor = max_load_factor
        self.min_load_factor = min_load_factor
        self.max_displacement = max_displacement
        self.stop_after_limits = stop_after_limits
        self.target_iterations = int(target_iterations)
        self.min_arc = float(min_arc)
        self.max_arc = float(max_arc)
        self.equilibrium = ArcLengthEquilibrium(tolerance, max_iterations)
        self.second_order = second_order
        self.imperfection = imperfection
        self.refine_bifurcations = refine_bifurcations
        self.pressure = pressure
        self.on_step = on_step
        self._results: Optional[ArcLengthResults] = None

    def execute(self) -> "ArcLengthRunner":
        GeometricNonlinearRunner(self.mesh, self.bcs, self.load_case)._check_loads()
        t0 = time.perf_counter()
        mesh, record = self.mesh, None
        if self.imperfection is not None:
            mesh, record = self.imperfection.apply(self.mesh)
        steps: List[NonlinearStep] = []
        signs: List[int] = []
        pivots: List[Optional[int]] = []
        arcs: List[float] = []
        reason = f"max_steps ({self.max_steps}) reached"
        cutbacks = 0
        with stage("shell_fem", "arc_length") as rec:
            system = AssembleTangentSystem(mesh, self.bcs, second_order=self.second_order)
            follower = None
            if self.pressure == "follower":
                follower = AssembleFollowerPressure(mesh, self.load_case)
                F = AssembleLoadVector(mesh).run(without_pressure(self.load_case))
            else:
                F = AssembleLoadVector(mesh).run(self.load_case)
            T, g = ConstraintEliminator().build(mesh, self.bcs)
            state = NonlinearState.undeformed(mesh)
            rec.set("elements", int(mesh.n_elements))
            rec.set("free_dof", int(T.shape[1]))
            _, K = system.run(state)
            factor = factor_tangent(T.T @ K @ T)
            start_sign, start_pivots = factor.determinant_sign, factor.negative_pivots
            p = self.equilibrium._load_vector(T, F, g, K, follower, state)
            first = abs(self.initial_load_factor) * float(np.linalg.norm(factor.solve(p)))
            arc, lam = first, 0.0
            direction: Optional[np.ndarray] = None
            if self.initial_load_factor < 0.0:
                direction = -factor.solve(p)
            turns = 0
            while len(steps) < self.max_steps:
                trial = state.copy()
                outcome = self.equilibrium.run(system, trial, T, F, g, lam, arc, direction, factor, K, follower)
                if not outcome.converged:
                    cutbacks += 1
                    arc *= 0.5
                    if arc < self.min_arc * first:
                        reason = f"arc cut below min_arc after: {outcome.reason}"
                        break
                    continue
                state, lam = trial, lam + outcome.d_lambda
                f, K = system.run(state)
                applied, K = _with_follower(F, K, follower, state, lam)
                try:
                    factor = factor_tangent(T.T @ K @ T)
                except np.linalg.LinAlgError:
                    reason = "the tangent at a converged step is exactly singular"
                    break
                steps.append(NonlinearStep(lam, state.displacements(mesh.n_dof), f - applied, outcome.iterations,
                                           outcome.residual_norms, state.x, state.R.copy()))
                signs.append(factor.determinant_sign)
                pivots.append(factor.negative_pivots)
                arcs.append(arc)
                if self.on_step is not None:
                    self.on_step(len(steps), steps[-1])
                if direction is not None and len(steps) >= 2:
                    previous = steps[-2].load_factor - (steps[-3].load_factor if len(steps) >= 3 else 0.0)
                    if previous * outcome.d_lambda < 0.0:
                        turns += 1
                direction = outcome.dq
                if self.max_load_factor is not None and lam >= self.max_load_factor:
                    reason = f"load factor passed max_load_factor ({self.max_load_factor})"
                    break
                if self.min_load_factor is not None and lam <= self.min_load_factor:
                    reason = f"load factor fell below min_load_factor ({self.min_load_factor})"
                    break
                if self.max_displacement is not None and np.abs(state.u).max() >= self.max_displacement:
                    reason = f"a translation passed max_displacement ({self.max_displacement})"
                    break
                if self.stop_after_limits is not None and turns >= self.stop_after_limits:
                    reason = f"{turns} limit point(s) passed"
                    break
                ratio = np.sqrt(self.target_iterations / max(outcome.iterations, 1))
                arc = float(np.clip(arc * np.clip(ratio, 0.5, 2.0), self.min_arc * first, self.max_arc * first))
            else:
                reason = f"max_steps ({self.max_steps}) reached"
            rec.set("increments", len(steps))
        path = np.cumsum(arcs) if arcs else np.zeros(0)
        results = ArcLengthResults(mesh, self.load_case, steps, {}, record, [], reason, path, pivots, signs)
        results.critical_points = self._critical_points(results, start_sign, start_pivots, system, T, follower)
        results.diagnostics = {"wall_time": time.perf_counter() - t0, "increments": float(len(steps)),
                               "iterations": float(sum(s.iterations for s in steps)), "cutbacks": float(cutbacks),
                               "first_arc": first}
        if record is not None:
            results.diagnostics["imperfection_peak"] = record.peak
        self._results = results
        return self

    def _critical_points(self, results: ArcLengthResults, start_sign: int, start_pivots: Optional[int],
                         system: AssembleTangentSystem, T,
                         follower: Optional[AssembleFollowerPressure] = None) -> List[CriticalPoint]:
        lam = np.concatenate([[0.0], results.load_factors])
        s = np.concatenate([[0.0], results.path_length])
        signs = [start_sign] + results.determinant_signs
        pivots = [start_pivots] + results.negative_pivots
        points: List[CriticalPoint] = []
        turning: set = set()
        for k in range(1, len(lam) - 1):
            a, b = lam[k] - lam[k - 1], lam[k + 1] - lam[k]
            if a * b < 0.0:
                turning.update((k, k + 1))
                points.append(CriticalPoint("limit", _vertex(s[k - 1 : k + 2], lam[k - 1 : k + 2]),
                                            (float(lam[k - 1]), float(lam[k + 1])), k, bool(a > 0.0)))
        for k in range(1, len(lam)):
            pa, pb = pivots[k - 1], pivots[k]
            changed = (pa != pb) if (pa is not None and pb is not None) else (signs[k - 1] != signs[k])
            if not changed or k in turning:
                continue
            estimate = 0.5 * (lam[k - 1] + lam[k])
            if self.refine_bifurcations:
                mu = [_nearest_eigenvalue(system, results, j, T, follower, lam[j]) for j in (k - 1, k)]
                if mu[0] is not None and mu[1] is not None and mu[0] * mu[1] < 0.0:
                    estimate = lam[k - 1] + (lam[k] - lam[k - 1]) * mu[0] / (mu[0] - mu[1])
            points.append(CriticalPoint("bifurcation", float(estimate), (float(lam[k - 1]), float(lam[k])), k, False))
        points.sort(key=lambda c: c.step)
        return points

    def get_results(self) -> ArcLengthResults:
        if self._results is None:
            raise RuntimeError("Call execute() before get_results()")
        return self._results


def _vertex(s: np.ndarray, lam: np.ndarray) -> float:
    """The extreme value of the parabola through three (s, lambda) points (the middle one if degenerate)."""
    try:
        a, b, c = np.polyfit(s, lam, 2)
    except (np.linalg.LinAlgError, ValueError):
        return float(lam[1])
    if a == 0.0:
        return float(lam[1])
    x = -b / (2.0 * a)
    if not s[0] <= x <= s[2]:
        return float(lam[1])
    return float(c - b * b / (4.0 * a))


def _nearest_eigenvalue(system: AssembleTangentSystem, results: ArcLengthResults, k: int, T,
                        follower: Optional[AssembleFollowerPressure] = None,
                        lam: float = 0.0) -> Optional[float]:
    """Eigenvalue nearest zero of the symmetric part of the reduced tangent at path point k (0: undeformed)."""
    state = NonlinearState.undeformed(results.mesh)
    if k > 0:
        step = results.steps[k - 1]
        state.u, state.R = step.positions - state.X, step.rotations.copy()
    _, K = system.run(state)
    _, K = _with_follower(np.zeros(K.shape[0]), K, follower, state, lam)
    K_r = T.T @ K @ T
    K_s = 0.5 * (K_r + K_r.T)
    try:
        if HAVE_SCIPY and hasattr(K_s, "tocsc") and K_s.shape[0] > 50:
            mu = _spla.eigsh(K_s.tocsc(), k=1, sigma=0.0, which="LM", return_eigenvectors=False)
            return float(mu[0])
        dense = np.asarray(K_s.toarray() if hasattr(K_s, "toarray") else K_s)
        w = np.linalg.eigvalsh(dense)
        return float(w[np.argmin(np.abs(w))])
    except (RuntimeError, np.linalg.LinAlgError, ValueError):
        return None


__all__ = ["ArcLengthResults", "ArcLengthRunner", "CriticalPoint", "TangentFactor"]
