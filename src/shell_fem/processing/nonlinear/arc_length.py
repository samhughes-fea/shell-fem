"""Arc-length path following: Crisfield's cylindrical constraint, with critical points.

Load control stops at a limit point and displacement control at a snap-back. The
arc-length method makes the load factor an unknown and adds one constraint on the
size of each increment, so the path can turn back in load or in displacement. On the
reduced coordinates ``q`` of the constraint elimination (``U = T q + lambda g``):

    r(q, lambda) = T^T (lambda F - f_int(U)) = 0,     |Delta q|^2 = Delta s^2,

Crisfield's cylindrical form (no load term in the constraint). Each iteration solves
the tangent twice with one factorisation,

    K_r dq_r = r,    K_r dq_F = p = T^T (F + f_p - K_T g),

(``f_p`` a follower pressure at unit load factor, when there is one),

and takes ``d lambda`` from the quadratic ``|Delta q + dq_r + d lambda dq_F|^2 = Delta s^2``,
choosing the root whose new increment turns least from the current one. The predictor
moves along ``dq_F`` with the sign of its projection on the previous increment
(Feng's criterion), which follows snap-back as well as snap-through.

After each converged step the tangent's factorisation gives its determinant sign and,
when the factorisation needed no off-diagonal pivots, the number of negative pivots
(the number of negative eigenvalues of a symmetric tangent). A change between two
steps is a critical point: a limit point when the load factor turns back there, a
bifurcation when it does not.

References: M. A. Crisfield, "A fast incremental/iterative solution procedure that
handles snap-through", Computers and Structures 13 (1981) 55-62; Y. T. Feng, D. Peric
and D. R. J. Owen, "Determination of travel directions in path-following methods",
Mathematical and Computer Modelling 21 (1995) 43-59.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, List, Optional, Tuple

import numpy as np

from shell_fem.processing.nonlinear.operations import (
    AssembleFollowerPressure,
    AssembleTangentSystem,
    NonlinearState,
    _with_follower,
)
from shell_fem.processing.static.operations.linear_solvers import HAVE_SCIPY, splu_stiffness


@dataclass(frozen=True)
class TangentFactor:
    """A factorised reduced tangent: ``solve``, the sign of its determinant and its negative pivots.

    ``negative_pivots`` is None when the factorisation pivoted off the diagonal, which
    breaks the link between pivots and eigenvalues.
    """

    solve: Callable[[np.ndarray], np.ndarray]
    determinant_sign: int
    negative_pivots: Optional[int]


def _permutation_sign(perm: np.ndarray) -> int:
    seen = np.zeros(perm.size, dtype=bool)
    sign = 1
    for start in range(perm.size):
        if seen[start]:
            continue
        length, j = 0, start
        while not seen[j]:
            seen[j] = True
            j = perm[j]
            length += 1
        if length % 2 == 0:
            sign = -sign
    return sign


def factor_tangent(K_r) -> TangentFactor:
    """Factorise a reduced tangent (sparse: symmetric-mode SuperLU; dense: LU and the symmetric part's spectrum)."""
    if HAVE_SCIPY and hasattr(K_r, "tocsc"):
        try:
            lu = splu_stiffness(K_r.tocsc())
        except RuntimeError as exc:
            raise np.linalg.LinAlgError("the tangent is exactly singular") from exc
        d = lu.U.diagonal()
        if not np.all(np.isfinite(d)) or np.any(d == 0.0):
            raise np.linalg.LinAlgError("the tangent is exactly singular")
        neg = int(np.count_nonzero(d < 0.0))
        sign = (-1 if neg % 2 else 1) * _permutation_sign(lu.perm_r) * _permutation_sign(lu.perm_c)
        symmetric = bool(np.array_equal(lu.perm_r, lu.perm_c))
        return TangentFactor(lu.solve, sign, neg if symmetric else None)
    K = np.asarray(K_r.toarray() if hasattr(K_r, "toarray") else K_r, dtype=float)
    s, _ = np.linalg.slogdet(K)
    if s == 0.0:
        raise np.linalg.LinAlgError("the tangent is exactly singular")
    neg = int(np.count_nonzero(np.linalg.eigvalsh(0.5 * (K + K.T)) < 0.0))
    return TangentFactor(lambda r: np.linalg.solve(K, r), int(s), neg)


@dataclass
class ArcLengthIncrement:
    """Outcome of one arc-length step: the load-factor increment, the iterations and why it stopped."""

    converged: bool
    d_lambda: float
    iterations: int
    residual_norms: List[float] = field(default_factory=list)
    dq: Optional[np.ndarray] = None
    reason: str = ""


class ArcLengthEquilibrium:
    """Stage: one Crisfield cylindrical arc-length step, from a converged state.

    ``run`` advances ``state`` (in place) by an increment of reduced-coordinate length
    ``arc`` and returns the load-factor increment. ``direction`` is the previous step's
    ``Delta q`` (None at the start, when the predictor loads forwards). Convergence is
    the Newton test of ``NewtonEquilibrium``: the residual relative to the larger of
    the applied load and the internal force.
    """

    def __init__(self, tolerance: float = 1.0e-6, max_iterations: int = 25):
        self.tolerance = float(tolerance)
        self.max_iterations = int(max_iterations)

    def run(self, system: AssembleTangentSystem, state: NonlinearState, T, F: np.ndarray, g: np.ndarray,
            lam: float, arc: float, direction: Optional[np.ndarray] = None,
            factor: Optional[TangentFactor] = None, K=None,
            follower: Optional[AssembleFollowerPressure] = None) -> ArcLengthIncrement:
        """One step. ``factor`` and ``K`` (the tangent at ``state``, global, follower
        stiffness included) can be passed in when already known. ``follower`` adds a
        pressure along the current normal to the reference load."""
        if factor is None or K is None:
            _, K = system.run(state)
            _, K = _with_follower(F, K, follower, state, lam)
            factor = factor_tangent(T.T @ K @ T)
        p = self._load_vector(T, F, g, K, follower, state)
        dq_F = factor.solve(p)
        size = float(np.linalg.norm(dq_F))
        if not np.isfinite(size) or size == 0.0:
            return ArcLengthIncrement(False, 0.0, 0, reason="the load does not move the free DOFs")
        sign = 1.0 if direction is None else (1.0 if float(dq_F @ direction) >= 0.0 else -1.0)
        d_lam = sign * arc / size
        Dq = d_lam * dq_F
        state.apply(np.asarray(T @ Dq).ravel() + d_lam * g)
        norms: List[float] = []
        for iteration in range(1, self.max_iterations + 1):
            f, K = system.run(state)
            F_now, K = _with_follower(F, K, follower, state, lam + d_lam)
            r = np.asarray(T.T @ (F_now - f)).ravel()
            ref = max(float(np.linalg.norm(T.T @ F_now)), float(np.linalg.norm(f)), 1e-300)
            norms.append(float(np.linalg.norm(r) / ref))
            if norms[-1] <= max(self.tolerance, system.force_noise / ref):
                return ArcLengthIncrement(True, d_lam, iteration - 1, norms, Dq)
            if not np.isfinite(norms[-1]) or (len(norms) > 3 and norms[-1] > 1e3 * norms[0]):
                return ArcLengthIncrement(False, d_lam, iteration, norms, reason="the iteration diverged")
            try:
                fac = factor_tangent(T.T @ K @ T)
            except np.linalg.LinAlgError:
                return ArcLengthIncrement(False, d_lam, iteration, norms, reason="the tangent is singular")
            p = self._load_vector(T, F, g, K, follower, state)
            dq_r, dq_F = fac.solve(r), fac.solve(p)
            dd_lam = self._load_step(Dq, dq_r, dq_F, arc)
            if dd_lam is None:
                return ArcLengthIncrement(False, d_lam, iteration, norms, reason="the constraint has no real root")
            dq = dq_r + dd_lam * dq_F
            if not np.all(np.isfinite(dq)):
                return ArcLengthIncrement(False, d_lam, iteration, norms, reason="the correction is not finite")
            Dq = Dq + dq
            d_lam += dd_lam
            state.apply(np.asarray(T @ dq).ravel() + dd_lam * g)
        f, _ = system.run(state, tangent=False)
        F_now, _ = _with_follower(F, None, follower, state, lam + d_lam)
        r = np.asarray(T.T @ (F_now - f)).ravel()
        ref = max(float(np.linalg.norm(T.T @ F_now)), float(np.linalg.norm(f)), 1e-300)
        norms.append(float(np.linalg.norm(r) / ref))
        ok = norms[-1] <= max(self.tolerance, system.force_noise / ref)
        return ArcLengthIncrement(ok, d_lam, self.max_iterations, norms, Dq,
                                  "" if ok else "no convergence in max_iterations")

    @staticmethod
    def _load_vector(T, F: np.ndarray, g: np.ndarray, K, follower: Optional[AssembleFollowerPressure],
                     state: NonlinearState) -> np.ndarray:
        """dr/dlambda = T^T (F + f_p(u) - K_T g): the reference load, any follower pressure, and prescribed values."""
        load = F
        if follower is not None and follower.active:
            load = F + follower.run(state, tangent=False)[0]
        if np.any(g):
            load = load - K @ g
        return np.asarray(T.T @ load).ravel()

    @staticmethod
    def _load_step(Dq: np.ndarray, dq_r: np.ndarray, dq_F: np.ndarray, arc: float) -> Optional[float]:
        """The root of |Dq + dq_r + x dq_F| = arc that turns the increment least (None: no real root)."""
        base = Dq + dq_r
        a = float(dq_F @ dq_F)
        b = 2.0 * float(dq_F @ base)
        c = float(base @ base) - arc * arc
        disc = b * b - 4.0 * a * c
        if a == 0.0 or disc < 0.0:
            return None
        root = np.sqrt(disc)
        candidates: Tuple[float, float] = ((-b + root) / (2.0 * a), (-b - root) / (2.0 * a))
        return max(candidates, key=lambda x: float((base + x * dq_F) @ Dq))
