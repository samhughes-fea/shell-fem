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

    ``pivot_tolerance`` is the smallest admissible eigenvalue of the stiffness scaled to a
    unit diagonal (``smallest_scaled_eigenvalue``). An unrestrained rigid-body mode or a
    mechanism brings it to round-off (under 5e-15); the scaling takes out units and element
    sizes, so a well-posed model comes near it only when its solution has about three
    digits left.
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

    def _check_regular(self, K, solve: Callable[[np.ndarray], np.ndarray]) -> None:
        """Raise if K, factorised by ``solve``, is singular to working precision."""
        if not smallest_scaled_eigenvalue(K, solve) > self.pivot_tolerance:
            raise SingularStiffnessError(
                "Stiffness matrix is singular (a rigid-body mode is unrestrained); check the constraints"
            )


def smallest_scaled_eigenvalue(K, solve: Callable[[np.ndarray], np.ndarray], iterations: int = 3) -> float:
    """Magnitude of the smallest eigenvalue of S = D K D, with D scaling K to a unit diagonal.

    Inverse iteration with the factors of K (``solve``), so it costs ``iterations`` solves.
    The estimate is never below the eigenvalue, up to round-off, and reaches it at once on
    a mechanism, whose eigenvalue is far below all others. S does not change when a degree
    of freedom changes its unit or its stiffness scale. The factorisation pivots are no such
    test: beside very short elements SuperLU leaves the diagonal, and such a pivot has no
    entry of K to be compared with. Returns 0 if the solves overflow.
    """
    diagonal = np.abs(np.asarray(K.diagonal(), dtype=float))
    if diagonal.size == 0:
        return 1.0
    if not np.all(diagonal > 0.0):  # an indefinite tangent may have a zero there; a stiffness with one is singular
        largest = np.asarray(abs(K).max(axis=1).todense() if hasattr(K, "tocsr") else np.abs(K).max(axis=1)).ravel()
        diagonal = np.where(diagonal > 0.0, diagonal, largest)
        if not np.all(diagonal > 0.0):
            return 0.0
    root = np.sqrt(diagonal)
    x = np.random.default_rng(0).standard_normal(root.size)
    growth = 0.0
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        for _ in range(iterations):
            x = root * solve(root * (x / np.linalg.norm(x)))
            growth = float(np.linalg.norm(x))
            if not np.isfinite(growth) or growth == 0.0:
                return 0.0
    return 1.0 / growth


class DenseLinearSolver(LinearSystemSolver):
    """Dense Cholesky factorisation (NumPy only)."""

    name = "numpy-dense"

    def factorize(self, K):
        K = K.toarray() if hasattr(K, "toarray") else np.asarray(K, dtype=float)
        try:
            L = np.linalg.cholesky(K)
        except np.linalg.LinAlgError as exc:
            raise SingularStiffnessError("Stiffness matrix is not positive definite; check the constraints") from exc

        def solve(F):
            y = np.linalg.solve(L, np.asarray(F, dtype=float))
            return np.linalg.solve(L.T, y)

        self._check_regular(K, solve)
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

        def solve(F):
            return lu.solve(np.asarray(F, dtype=float))

        self._check_regular(K, solve)
        return solve


def splu_stiffness(K, ordering: str = "MMD_AT_PLUS_A", symmetric: bool = True,
                   diag_pivot_thresh: float = 1e-3):
    """SuperLU factors of a CSC matrix; symmetric ordering and mode for a stiffness matrix."""
    if symmetric:
        return scipy_sparse_linalg.splu(K, permc_spec=ordering, diag_pivot_thresh=diag_pivot_thresh,
                          options={"SymmetricMode": True})
    return scipy_sparse_linalg.splu(K, permc_spec=ordering)


def default_linear_solver() -> LinearSystemSolver:
    return SparseLinearSolver() if HAVE_SCIPY else DenseLinearSolver()
