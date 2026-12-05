"""Geometrically nonlinear static runner: Newton with load stepping.

Sequence:

    AssembleLoadVector (reference load F), ConstraintEliminator (U = T q + g)
    for each load increment lambda -> lambda + d_lambda:
        NewtonEquilibrium: AssembleTangentSystem on the current configuration,
        solve T^T K_T T dq = T^T (lambda F - f_int), update positions and rotations
        cut the increment in half if it does not converge; grow it after easy ones

Every shell element is corotational (large displacements and rotations, small
strains), the quadratic ones with second-order membrane strains inside them. Prescribed values in the boundary conditions scale with the load factor,
so a load case with no loads and a prescribed displacement is displacement control.
Loads are dead (fixed direction); pressure is dead too unless ``pressure="follower"``. The solver stops at a limit
point under load control; tracing past it needs displacement control on a point
that moves monotonically, or ``ArcLengthRunner``.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from shell_fem.pre_processing.containers.boundary_conditions import BoundaryConditions
from shell_fem.pre_processing.containers.mesh import FEAMesh
from shell_fem.pre_processing.load_library.load_case import LoadCase
from shell_fem.processing.nonlinear.imperfections import Imperfection, ModalImperfection
from shell_fem.processing.nonlinear.operations import (
    AssembleFollowerPressure,
    AssembleTangentSystem,
    NewtonEquilibrium,
    NonlinearConvergenceError,
    NonlinearState,
    _with_follower,
    without_pressure,
)
from shell_fem.processing.nonlinear.scope import GeometricNonlinearityNotImplemented
from shell_fem.processing.static.operations.assembly import AssembleLoadVector
from shell_fem.processing.static.operations.constraints import ConstraintEliminator
from shell_fem.processing.stage_log import stage


@dataclass
class NonlinearStep:
    """One converged load increment."""

    load_factor: float
    displacements: np.ndarray  # translations and rotation vectors (global)
    reactions: np.ndarray  # f_int - lambda F (follower pressure included) over every DOF
    iterations: int
    residual_norms: List[float]
    positions: np.ndarray  # (n_nodes, 3) current node coordinates, mesh node order
    rotations: np.ndarray  # (n_nodes, 3, 3) nodal rotation matrices


@dataclass
class NonlinearStaticResults:
    """Converged increments of a nonlinear static solve, in order of load factor.

    ``mesh`` is the mesh that was solved: with an imperfection, the perturbed one,
    and displacements are measured from it. ``imperfection`` records what was added.
    """

    mesh: FEAMesh
    load_case: LoadCase
    steps: List[NonlinearStep]
    diagnostics: Dict[str, float] = field(default_factory=dict)
    imperfection: Optional[Imperfection] = None

    def __len__(self) -> int:
        return len(self.steps)

    def __getitem__(self, i: int) -> NonlinearStep:
        return self.steps[i]

    @property
    def final(self) -> NonlinearStep:
        return self.steps[-1]

    @property
    def load_factors(self) -> np.ndarray:
        return np.array([s.load_factor for s in self.steps])

    @property
    def total_iterations(self) -> int:
        return sum(s.iterations for s in self.steps)

    def at(self, load_factor: float, tol: float = 1e-9) -> NonlinearStep:
        """The converged step at exactly ``load_factor`` (one of the runner's ``load_factors``)."""
        for s in self.steps:
            if abs(s.load_factor - load_factor) <= tol:
                return s
        raise KeyError(f"no converged step at load factor {load_factor}")

    def node_path(self, node_id: int, dof: int) -> Tuple[np.ndarray, np.ndarray]:
        """(load factors, displacement of one DOF), starting from the undeformed state."""
        i = self.mesh.dof_index(node_id, dof)
        lam = np.concatenate([[0.0], self.load_factors])
        return lam, np.concatenate([[0.0], [s.displacements[i] for s in self.steps]])

    def reaction_path(self, node_id: int, dof: int) -> Tuple[np.ndarray, np.ndarray]:
        """(load factors, reaction of one DOF): the force that holds a prescribed DOF."""
        i = self.mesh.dof_index(node_id, dof)
        lam = np.concatenate([[0.0], self.load_factors])
        return lam, np.concatenate([[0.0], [s.reactions[i] for s in self.steps]])


class GeometricNonlinearRunner:
    """Geometrically nonlinear static analysis by Newton's method with load stepping.

    >>> results = GeometricNonlinearRunner(mesh, bcs, load, load_factors=np.linspace(0.1, 1, 10)).execute().get_results()
    >>> lam, w = results.node_path(tip, DOF.UZ)

    ``load_factors`` are the factors on the load case (and on the prescribed values)
    where a converged step must land, in increasing order; ``n_steps`` equal steps to
    1.0 by default. Between them the runner may take smaller increments (each is
    recorded) when Newton does not converge in ``max_iterations``, down to
    ``min_increment`` of the first step. Increments grow again by 1.5 after steps that
    take ``easy_iterations`` or fewer, up to the next target. ``second_order`` adds
    second-order membrane strains within each element; by default the quadratic
    elements take them and Tri3 and Quad4 do not (see ``AssembleTangentSystem``).
    ``imperfection`` (a ``ModalImperfection``) moves the nodes of ``mesh`` by scaled
    buckling modes before the solve; the results carry the perturbed mesh and the
    record of what was added.
    """

    def __init__(
        self,
        mesh: FEAMesh,
        bcs: BoundaryConditions,
        load_case: LoadCase,
        n_steps: int = 10,
        load_factors: Optional[Sequence[float]] = None,
        tolerance: float = 1.0e-6,
        max_iterations: int = 25,
        min_increment: float = 1.0e-3,
        easy_iterations: int = 4,
        newton: Optional[NewtonEquilibrium] = None,
        second_order: Optional[bool] = None,
        imperfection: Optional[ModalImperfection] = None,
        pressure: str = "dead",
    ):
        if pressure not in ("dead", "follower"):
            raise ValueError("pressure must be 'dead' or 'follower'")
        if load_factors is None:
            if n_steps < 1:
                raise ValueError("n_steps must be at least 1")
            targets = np.linspace(1.0 / n_steps, 1.0, n_steps)
        else:
            targets = np.asarray(load_factors, dtype=float).ravel()
        if targets.size == 0 or np.any(targets <= 0.0) or np.any(np.diff(targets) <= 0.0):
            raise ValueError("load_factors must be positive and increasing")
        self.mesh = mesh
        self.bcs = bcs
        self.load_case = load_case
        self.load_factors = targets
        self.newton = newton or NewtonEquilibrium(tolerance, max_iterations)
        self.min_increment = float(min_increment)
        self.easy_iterations = int(easy_iterations)
        self.second_order = second_order
        self.imperfection = imperfection
        self.pressure = pressure
        self._results: Optional[NonlinearStaticResults] = None

    def _check_loads(self) -> None:
        lc = self.load_case
        states = [lc.hygrothermal] + list(lc.element_hygrothermal.values())
        if any(not s.is_null for s in states):
            raise GeometricNonlinearityNotImplemented(
                "hygrothermal states are not supported by the nonlinear solver yet")
        if lc.centrifugal_loads:
            raise GeometricNonlinearityNotImplemented(
                "centrifugal loads are not supported by the nonlinear solver yet (they follow the deformed mesh)")

    def execute(self) -> "GeometricNonlinearRunner":
        self._check_loads()
        t0 = time.perf_counter()
        mesh, record = self.mesh, None
        if self.imperfection is not None:
            mesh, record = self.imperfection.apply(self.mesh)
        with stage("shell_fem", "nonlinear_static") as rec:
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
            steps: List[NonlinearStep] = []
            lam = 0.0
            first = float(self.load_factors[0])
            d_lam = first
            min_step = self.min_increment * first
            cutbacks = 0
            for target in self.load_factors:
                while lam < target - 1e-12:
                    d_lam = min(d_lam, target - lam)
                    trial = state.copy()
                    outcome = self.newton.run(system, trial, T, F, g, lam, d_lam, follower)
                    if not outcome.converged:
                        cutbacks += 1
                        d_lam *= 0.5
                        if d_lam < min_step:
                            raise NonlinearConvergenceError(
                                f"Newton did not converge beyond load factor {lam:.6g} (increment cut to "
                                f"{d_lam:.3g}; last residuals {outcome.residual_norms[-3:]}). This is usually a "
                                "limit point: use displacement control or arc-length.")
                        continue
                    state = trial
                    lam = target if abs(lam + d_lam - target) <= 1e-12 else lam + d_lam
                    f, _ = system.run(state, tangent=False)
                    applied, _ = _with_follower(F, None, follower, state, lam)
                    steps.append(NonlinearStep(lam, state.displacements(mesh.n_dof), f - applied,
                                               outcome.iterations, outcome.residual_norms, state.x,
                                               state.R.copy()))
                    if outcome.iterations <= self.easy_iterations:
                        d_lam *= 1.5
            rec.set("increments", len(steps))
        diagnostics = {"wall_time": time.perf_counter() - t0, "increments": float(len(steps)),
                       "iterations": float(sum(s.iterations for s in steps)), "cutbacks": float(cutbacks)}
        if record is not None:
            diagnostics["imperfection_peak"] = record.peak
        self._results = NonlinearStaticResults(mesh, self.load_case, steps, diagnostics, record)
        return self

    def get_results(self) -> NonlinearStaticResults:
        if self._results is None:
            raise RuntimeError("Call execute() before get_results()")
        return self._results
