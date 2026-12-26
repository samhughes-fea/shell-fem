"""Linear algebra strategies for the reduced (constrained) stiffness system."""

from __future__ import annotations

from abc import ABC, abstractmethod
from typing import Callable

import numpy as np

try:  # SciPy is optional: sparse assembly and factorisation when available.
    import scipy.sparse as scipy_sparse
    import scipy.sparse.linalg as scipy_sparse_linalg

    HAVE_SCIPY = True
except ImportError:  # pragma: no cover - exercised only without SciPy
    scipy_sparse = None
    scipy_sparse_linalg = None
    HAVE_SCIPY = False


class SingularStiffnessError(RuntimeError):
    """Raised when the constrained stiffness matrix cannot be factorised."""


class LinearSystemSolver(ABC):
    """Strategy for solving the constrained symmetric positive definite system.

    ``pivot_tolerance`` is the smallest admissible ratio between the smallest and the
    largest factorisation pivot; a mechanism (unrestrained rigid-body mode) drives
    this ratio to round-off level (~1e-17) while well-posed shell models stay many
    orders of magnitude above it.
    """

    name = "linear-solver"

    def __init__(self, pivot_tolerance: float = 1e-14):
        self.pivot_tolerance = float(pivot_tolerance)

    @abstractmethod
    def factorize(self, K) -> Callable[[np.ndarray], np.ndarray]:
        """Factorise K once and return a function solving K x = F for one or more right-hand sides."""

    def solve(self, K, F: np.ndarray) -> np.ndarray:
        """Solve K x = F for a symmetric positive definite K (dense or sparse)."""
        return self.factorize(K)(F)

    def _check_pivots(self, pivots: np.ndarray) -> None:
        pivots = np.abs(np.asarray(pivots, dtype=float))
        if pivots.size and (not np.all(np.isfinite(pivots)) or pivots.min() <= self.pivot_tolerance * pivots.max()):
            raise SingularStiffnessError(
                "Stiffness matrix is singular (a rigid-body mode is unrestrained); check the constraints"
            )


class DenseLinearSolver(LinearSystemSolver):
    """Dense Cholesky factorisation (NumPy only)."""

    name = "numpy-dense"

    def factorize(self, K):
        K = K.toarray() if hasattr(K, "toarray") else np.asarray(K, dtype=float)
        try:
            L = np.linalg.cholesky(K)
        except np.linalg.LinAlgError as exc:
            raise SingularStiffnessError("Stiffness matrix is not positive definite; check the constraints") from exc
        self._check_pivots(np.diag(L) ** 2)

        def solve(F):
            y = np.linalg.solve(L, np.asarray(F, dtype=float))
            return np.linalg.solve(L.T, y)

        return solve


class SparseLinearSolver(LinearSystemSolver):
    """Sparse LU factorisation (SuperLU via SciPy).

    A stiffness matrix is symmetric, so the default orders it as one:
    minimum degree on K^T + K with SuperLU's symmetric mode, and a diagonal pivot
    accepted unless it is below ``diag_pivot_thresh`` times the largest in its
    column. That keeps the elimination on the symmetric ordering. On a 25,007
    element blade shell (144,258 free DOF) it stores 80 million factor entries
    in 11 s where minimum degree on K^T K (the default before) stored 241 million
    in 56 s, at the same residual (7e-11). ``ordering`` is SuperLU's column
    ordering; "MMD_ATA" or "COLAMD" with ``symmetric=False`` give the
    unsymmetric factorisation for a matrix that is not symmetric.
    """

    name = "scipy-sparse"

    def __init__(self, pivot_tolerance: float = 1e-14, ordering: str = "MMD_AT_PLUS_A",
                 symmetric: bool = True, diag_pivot_thresh: float = 1e-3):
        super().__init__(pivot_tolerance)
        self.ordering = ordering
        self.symmetric = symmetric
        self.diag_pivot_thresh = diag_pivot_thresh
        if not HAVE_SCIPY:
            raise ImportError("SparseLinearSolver requires SciPy")

    def factorize(self, K):
        K = scipy_sparse.csc_matrix(K)
        try:
            lu = splu_stiffness(K, self.ordering, self.symmetric, self.diag_pivot_thresh)
        except RuntimeError as exc:  # exactly singular
            raise SingularStiffnessError("Stiffness matrix is singular; check the constraints") from exc
        if self.symmetric:
            self._check_relative_pivots(K, lu)
        else:
            self._check_pivots(lu.U.diagonal())
        return lambda F: lu.solve(np.asarray(F, dtype=float))

    def _check_relative_pivots(self, K, lu) -> None:
        """Each pivot of the symmetric elimination against the diagonal entry it started from.

        In symmetric elimination a pivot is that entry less what the earlier
        unknowns took from it, so the ratio lies in (0, 1] on a positive definite
        K and falls to round-off on a mechanism. The ratio of the smallest to the
        largest pivot is not a test here: on a well-posed shell it is the spread
        between a drilling and a membrane stiffness (9e-16 on a refined open-hole
        plate).
        """
        n = K.shape[0]
        rows = np.empty(n, dtype=np.int64)
        cols = np.empty(n, dtype=np.int64)
        rows[lu.perm_r] = np.arange(n)  # Pr A Pc = L U (SciPy's convention)
        cols[lu.perm_c] = np.arange(n)
        start = np.abs(K[rows, :][:, cols].diagonal())
        pivots = np.abs(lu.U.diagonal())
        scale = np.where(start > 0.0, start, np.abs(K).max())
        ratio = pivots / scale
        if n and (not np.all(np.isfinite(pivots)) or ratio.min() <= self.pivot_tolerance):
            raise SingularStiffnessError(
                "Stiffness matrix is singular (a rigid-body mode is unrestrained); check the constraints"
            )


def splu_stiffness(K, ordering: str = "MMD_AT_PLUS_A", symmetric: bool = True,
                   diag_pivot_thresh: float = 1e-3):
    """SuperLU factors of a CSC matrix; symmetric ordering and mode for a stiffness matrix."""
    if symmetric:
        return scipy_sparse_linalg.splu(K, permc_spec=ordering, diag_pivot_thresh=diag_pivot_thresh,
                          options={"SymmetricMode": True})
    return scipy_sparse_linalg.splu(K, permc_spec=ordering)


def default_linear_solver() -> LinearSystemSolver:
    return SparseLinearSolver() if HAVE_SCIPY else DenseLinearSolver()
