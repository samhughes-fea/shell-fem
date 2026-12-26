"""Vibration of a prestressed structure seen from a frame that spins with it.

Stages of ``rotating_modes`` and ``campbell_diagram``. In the spinning frame small
motion about the steady state obeys

    M u'' + Omega G u' + (K + K_sigma0 + Omega^2 (K_sigma1 - S)) u = 0

with K_sigma0 the geometric stiffness of the steady loads, K_sigma1 that of the
centrifugal load at 1 rad/s, S the spin softening and G the Coriolis matrix. All five
matrices are assembled once and serve every spin speed.

``DeformedRotatingSystem`` does the same about a steady state of large displacements: the
centrifugal load acts where the structure has moved to, the stiffness is the tangent
there, and the mass and Coriolis matrices turn with each element.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Optional, Sequence, Tuple

import numpy as np

from shell_fem.pre_processing.containers.boundary_conditions import BoundaryConditions
from shell_fem.pre_processing.containers.mesh import FEAMesh
from shell_fem.pre_processing.element_library.shell import ShellElement
from shell_fem.pre_processing.load_library.load_case import LoadCase
from shell_fem.processing.buckling.geometric import AssembleGeometricStiffness
from shell_fem.processing.eigenpairs import DENSE_LIMIT, _require_modes, negative_eigenvalues
from shell_fem.processing.nonlinear.corotational import best_fit_rotation
from shell_fem.processing.nonlinear.operations import (AssembleTangentSystem, NewtonEquilibrium,
                                                       NonlinearConvergenceError, NonlinearState)
from shell_fem.processing.nonlinear.scope import GeometricNonlinearityNotImplemented
from shell_fem.processing.static.operations.assembly import AssembleLoadVector, GlobalAssembler
from shell_fem.processing.static.operations.constraints import ConstraintEliminator
from shell_fem.processing.static.operations.linear_solvers import (HAVE_SCIPY, SingularStiffnessError, SparseLinearSolver, _sp,
                                                                 _spla, splu_stiffness)
from shell_fem.processing.static.results.containers import SolutionResult
from shell_fem.processing.vibration.operations import MASS_MATRICES, lumped_mass_matrix

#: A growth rate below this fraction of the frequency counts as none: round-off on the
#: repeated roots of a free body, and far less than any structure's damping.
GROWTH_TOLERANCE = 1e-4
#: With a shift, |omega| below this fraction of it is a mode of zero frequency: a free body's
#: turn about the axis is a repeated root, which round-off spreads by about 1e-3 of the shift.
ZERO_OF_SHIFT = 5e-3


@dataclass(frozen=True)
class RotatingSystem:
    """Matrices of a structure spinning about one axis (dense or SciPy sparse).

    ``stiffness_at`` and ``gyroscopic_at`` give the matrices at a spin rate in rad/s.
    """

    stiffness: Any  # K, with the geometric stiffness of the steady loads
    centrifugal_stiffness: Any  # geometric stiffness of the centrifugal load, per (rad/s)^2
    spin_softening: Any  # per (rad/s)^2
    gyroscopic: Any  # per rad/s, skew-symmetric
    mass: Any

    def stiffness_at(self, omega: float):
        return self.stiffness + float(omega) ** 2 * (self.centrifugal_stiffness - self.spin_softening)

    def gyroscopic_at(self, omega: float):
        return float(omega) * self.gyroscopic


class AssembleRotatingSystem:
    """Stage: the matrices of a mesh spinning about ``axis``, from its solved prestress."""

    def __init__(self, mesh: FEAMesh, axis: Sequence[float], assembler: Optional[GlobalAssembler] = None):
        solids = [e.element_id for e in mesh.elements if not isinstance(e, ShellElement)]
        if solids:
            raise NotImplementedError(f"a spinning model takes shell elements only; element {solids[0]} is a solid")
        self.mesh, self.axis = mesh, tuple(float(v) for v in axis)
        self.assembler = assembler or GlobalAssembler()

    def run(self, K, M, centrifugal: SolutionResult, steady: Optional[SolutionResult] = None) -> RotatingSystem:
        """``centrifugal`` is the static solution at 1 rad/s and ``steady`` that of the loads that do not spin up."""
        geometric = AssembleGeometricStiffness(self.mesh, self.assembler.sparse)
        if steady is not None:
            K = K + geometric.run(steady).K_g
        scatter = self.assembler.scatter_element_matrices
        return RotatingSystem(
            stiffness=K, centrifugal_stiffness=geometric.run(centrifugal).K_g,
            spin_softening=scatter(self.mesh, lambda e: e.spin_softening_matrix(self.axis)),
            gyroscopic=scatter(self.mesh, lambda e: e.gyroscopic_matrix(self.axis)), mass=M)


class _CentrifugalGrowth:
    """The part of the centrifugal load that grows with the displacement, Omega^2 S u, as a follower load."""

    active = True

    def __init__(self, softening):
        self.softening, self.factor = softening, 0.0

    def run(self, state: NonlinearState, tangent: bool = True) -> Tuple[np.ndarray, Any]:
        u = np.zeros(self.softening.shape[0])
        u[state.dofs[:, :3]] = state.u
        return self.factor * (self.softening @ u), (self.factor * self.softening if tangent else None)


class DeformedRotatingSystem:
    """Stage: the matrices of a spinning mesh about its steady state of large displacements.

    ``advance(omega)`` brings the structure to equilibrium at a spin rate by Newton's
    method, starting from where the last call left it, under the dead loads of
    ``load_case`` and the centrifugal load at the current position,

        f_c = Omega^2 (f_1 + S u),

    f_1 being the load of the undeformed mesh at 1 rad/s. The increment is cut in half
    when Newton does not converge, down to ``min_increment`` of the way. ``system`` then
    gives K = K_T(u), the symmetric part of the corotational tangent, and the element
    mass and Coriolis matrices turned by each element's rotation R:

        M = L M_0 L^T,   G(a) = L G_0(R^T a) L^T,   L = diag(R, R, ...).

    Shells of FSDT, CLPT or condensed kinematics; no hygrothermal state.
    """

    def __init__(self, mesh: FEAMesh, bcs: BoundaryConditions, axis: Sequence[float], origin: Sequence[float],
                 load_case: Optional[LoadCase] = None, static_bcs: Optional[BoundaryConditions] = None,
                 mass: str = "consistent", newton: Optional[NewtonEquilibrium] = None,
                 min_increment: float = 1.0e-3):
        if mass not in MASS_MATRICES:
            raise ValueError(f"mass matrix must be one of {MASS_MATRICES}, got {mass!r}")
        if load_case is not None and any(not s.is_null for s in (load_case.hygrothermal,
                                                                 *load_case.element_hygrothermal.values())):
            raise GeometricNonlinearityNotImplemented(
                "a steady state with large displacements takes no hygrothermal state yet; use steady_state='linear'")
        self.mesh, self.newton, self.min_increment = mesh, newton or NewtonEquilibrium(), float(min_increment)
        self.axis = np.asarray(axis, dtype=float) / np.linalg.norm(axis)
        self._tangent = AssembleTangentSystem(mesh, static_bcs if static_bcs is not None else bcs)
        self._vibration_tangent = self._tangent if static_bcs is None else AssembleTangentSystem(mesh, bcs)
        self._assembler = GlobalAssembler()
        load = AssembleLoadVector(mesh)
        self._unit_spin = load.run(LoadCase("unit spin").add_centrifugal(1.0, origin=origin, axis=axis))
        self._steady = load.run(load_case) if load_case is not None else np.zeros(mesh.n_dof)
        self.spin_softening = self._assembler.scatter_element_matrices(
            mesh, lambda e: e.spin_softening_matrix(tuple(self.axis)))
        self._growth = _CentrifugalGrowth(self.spin_softening)
        self._T, g = ConstraintEliminator().build(mesh, static_bcs if static_bcs is not None else bcs)
        if np.any(np.abs(g) > 1e-12):
            raise ValueError("a spinning model needs homogeneous constraints (prescribed values of zero)")
        self._g = np.zeros(mesh.n_dof)
        self._mass = {e.element_id: lumped_mass_matrix(e) if mass == "lumped" else e.mass_matrix()
                      for e in mesh.elements}
        self._coriolis = {e.element_id: np.array([e.gyroscopic_matrix(a) for a in np.eye(3).tolist()]) for e in mesh.elements}
        self.state = NonlinearState.undeformed(mesh)
        self._at = np.zeros(2)  # fraction of the steady load, speed squared

    def advance(self, omega: float) -> int:
        """Equilibrium at ``omega`` (rad/s); returns the Newton iterations taken."""
        start, end = self._at, np.array([1.0, float(omega) ** 2])
        done, step, iterations = 0.0, 1.0, 0
        while done < 1.0:
            step = min(step, 1.0 - done)
            target = end if done + step == 1.0 else start + (done + step) * (end - start)
            F = target[0] * self._steady + target[1] * self._unit_spin
            trial = self.state.copy()
            self._growth.factor = float(target[1])
            if np.any(F):
                outcome = self.newton.run(self._tangent, trial, self._T, F, self._g, 0.0, 1.0, self._growth)
                iterations += outcome.iterations
                if not outcome.converged:
                    step *= 0.5
                    if step < self.min_increment:
                        raise NonlinearConvergenceError(
                            f"no steady state found at {omega:g} rad/s beyond {np.sqrt(target[1]):g} rad/s: the "
                            "structure may lose its stability there")
                    continue
            else:  # nothing loads the structure: back to the mesh
                trial = NonlinearState.undeformed(self.mesh)
            self.state, self._at = trial, target
            done += step
            step *= 1.5
        return iterations

    def system(self) -> RotatingSystem:
        """The matrices about the state ``advance`` found; its ``stiffness_at`` is for that speed only."""
        _, K = self._vibration_tangent.run(self.state)
        row = {n: i for i, n in enumerate(self.mesh.node_ids)}
        turned = {}
        for e in self.mesh.elements:
            nodes = [row[n] for n in e.node_ids]
            X, x = self.state.X[nodes], self.state.x[nodes]
            turned[e.element_id] = best_fit_rotation(X - X.mean(axis=0), x - x.mean(axis=0))

        def turn(e, matrix):
            L = np.kron(np.eye(matrix.shape[0] // 3), turned[e.element_id])
            return L @ matrix @ L.T

        scatter = self._assembler.scatter_element_matrices
        return RotatingSystem(
            stiffness=0.5 * (K + K.T), centrifugal_stiffness=0.0 * self.spin_softening,
            spin_softening=self.spin_softening,
            gyroscopic=scatter(self.mesh, lambda e: turn(e, np.tensordot(
                turned[e.element_id].T @ self.axis, self._coriolis[e.element_id], axes=1))),
            mass=scatter(self.mesh, lambda e: turn(e, self._mass[e.element_id])))


def gyroscopic_eigenpairs(K, M, G, n_modes: int, shift: float = 0.0) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Lowest modes of (K + i omega G - omega^2 M) phi = 0, with K and M symmetric and G skew.

    Returns (frequencies, growth rates, complex modes) for motion phi e^{(growth + i omega) t}.
    With v = u' the problem is linear,

        [K 0; 0 M] x = omega H x,    H = -i [G M; -M 0],

    and Hermitian, so on a positive definite K every omega is real and they come in
    pairs +-omega, of which the positive one is returned. On an indefinite K (above a
    critical speed or a buckling load) omega can be complex: the mode then grows, or
    stands still and grows (frequency zero). Of a growing and a decaying mode at zero
    frequency only the growing one is returned. A mode that
    grows faster than the frequencies asked for lies beyond them and is not in the list:
    ``negative_eigenvalues`` of K is the test for that.

    ``shift`` (rad/s): the modes returned are those nearest it. The default 0 needs a
    nonsingular K; a free body, or a mode of zero frequency, needs a shift, and then
    anything slower than ``ZERO_OF_SHIFT`` times it is reported as standing still. Each mode
    has phi^H M phi = 1 and its largest component real.
    """
    n = int(K.shape[0])
    n_modes = _require_modes(n_modes, n)
    if n > DENSE_LIMIT and not HAVE_SCIPY:
        raise ImportError("a shell model of this size needs SciPy for the vibration solve")
    shift = float(shift)
    solve, definite = _factor(K, M, G, shift)

    def operator(x):
        """(A - shift H)^-1 H x, whose eigenvalues are 1 / (omega - shift); one solve of size n."""
        x = np.asarray(x, dtype=complex)
        u, v = x[:n], x[n:]
        a = solve(-1j * (G @ u + M @ v) + shift * (M @ u))
        return np.concatenate([a, 1j * (shift * a + u)])

    if 2 * n <= DENSE_LIMIT or not HAVE_SCIPY:
        mu, vectors = np.linalg.eig(operator(np.eye(2 * n)))
    else:
        op = _spla.LinearOperator((2 * n, 2 * n), matvec=lambda x: operator(np.asarray(x).ravel()), dtype=complex)
        start = np.random.default_rng(0).standard_normal(2 * n).astype(complex)
        if definite and shift == 0.0:
            mu, vectors = _spla.eigs(op, k=n_modes, which="LR", v0=start)
        else:
            mu, vectors = _spla.eigs(op, k=min(2 * n_modes + 4, 2 * n - 2), which="LM", v0=start)
    keep = np.abs(mu) > 1e-14 * np.max(np.abs(mu))
    omega, phi = shift + 1.0 / mu[keep], vectors[:n, keep]
    frequency, growth = omega.real.copy(), -omega.imag
    size = np.abs(omega)
    if definite:
        growth[:] = 0.0
    zero = size <= ZERO_OF_SHIFT * abs(shift)
    frequency[zero], growth[zero] = 0.0, 0.0
    growth[np.abs(growth) <= GROWTH_TOLERANCE * size] = 0.0
    frequency[np.abs(frequency) <= GROWTH_TOLERANCE * size] = 0.0
    wanted = np.flatnonzero((frequency > 0.0) | ((frequency == 0.0) & (growth >= 0.0)))
    wanted = wanted[np.argsort(np.abs(omega[wanted] - shift), kind="stable")][:n_modes]
    if wanted.size < n_modes:
        raise ValueError(f"only {wanted.size} modes found near {shift:g} rad/s; requested {n_modes}")
    wanted = wanted[np.lexsort((-growth[wanted], frequency[wanted]))]
    phi = phi[:, wanted]
    for j in range(phi.shape[1]):
        peak = phi[np.argmax(np.abs(phi[:, j])), j]
        scale = np.sqrt(np.real(np.vdot(phi[:, j], M @ phi[:, j])))
        phi[:, j] *= np.conj(peak) / (abs(peak) * scale)
    return frequency[wanted], growth[wanted], phi


def _factor(K, M, G, shift: float):
    """Solver of (K + i shift G - shift^2 M) a = b for complex b, and whether K is known positive definite."""
    if shift == 0.0:
        if not HAVE_SCIPY or not _sp.issparse(K):
            K = np.asarray(K, dtype=float)
            if np.linalg.cond(K) > 1e16:
                raise SingularStiffnessError(_SINGULAR)
            return lambda b: np.linalg.solve(K, b), bool(np.linalg.eigvalsh(K)[0] > 0.0)
        K = _sp.csc_matrix(0.5 * (K + K.T))
        try:
            lu = splu_stiffness(K)
        except RuntimeError as exc:
            raise SingularStiffnessError(_SINGULAR) from exc
        try:
            SparseLinearSolver()._check_relative_pivots(K, lu)
        except SingularStiffnessError as exc:
            raise SingularStiffnessError(_SINGULAR) from exc

        def solve(b):
            parts = lu.solve(np.column_stack([b.real.reshape(b.shape[0], -1), b.imag.reshape(b.shape[0], -1)]))
            half = parts.shape[1] // 2
            return (parts[:, :half] + 1j * parts[:, half:]).reshape(b.shape)

        return solve, negative_eigenvalues(K, lu) == 0
    Q = K + 1j * shift * G - shift ** 2 * M
    if not HAVE_SCIPY or not _sp.issparse(Q):
        return lambda b: np.linalg.solve(Q, b), False
    return _spla.splu(_sp.csc_matrix(Q)).solve, False


_SINGULAR = ("The stiffness of the spinning structure is singular: a rigid-body mode is unrestrained, or the speed or "
             "load is critical. Check the supports, or pass a shift (rad/s) near the frequencies wanted")


def whirl_ratio(modes: np.ndarray, mass, gyroscopic) -> np.ndarray:
    """Sense of each mode's motion about the spin axis, between about -1 and 1.

    -i phi^H G phi / (2 phi^H M phi) with G per unit spin rate: 1 when every point
    circles the axis direction the way the structure spins (forward whirl), -1 the other
    way, 0 for motion in a plane that holds the axis. It is minus the slope of the
    rotating-frame frequency with the spin rate where only Coriolis acts.
    """
    phi = np.asarray(modes, dtype=complex)
    turning = np.einsum("ij,ij->j", np.conj(phi), gyroscopic @ phi)
    return np.real(-0.5j * turning / np.einsum("ij,ij->j", np.conj(phi), mass @ phi))
