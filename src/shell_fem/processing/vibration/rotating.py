"""Vibration of a prestressed structure seen from a frame that spins with it.

Stages of ``rotating_modes`` and ``campbell_diagram``. In the spinning frame small
motion about the steady state obeys

    M u'' + Omega G u' + (K + K_sigma0 + Omega^2 (K_sigma1 - S)) u = 0

with K_sigma0 the geometric stiffness of the steady loads, K_sigma1 that of the
centrifugal load at 1 rad/s, S the spin softening and G the Coriolis matrix. All five
matrices are assembled once and serve every spin speed.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Optional, Sequence, Tuple

import numpy as np

from shell_fem.pre_processing.containers.mesh import FEAMesh
from shell_fem.pre_processing.element_library.shell import ShellElement
from shell_fem.processing.buckling.geometric import AssembleGeometricStiffness
from shell_fem.processing.eigenpairs import DENSE_LIMIT, _require_modes, negative_eigenvalues
from shell_fem.processing.static.operations.assembly import GlobalAssembler
from shell_fem.processing.static.operations.linear_solvers import (HAVE_SCIPY, SingularStiffnessError, SparseLinearSolver, _sp,
                                                                 _spla, splu_stiffness)
from shell_fem.processing.static.results.containers import SolutionResult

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
