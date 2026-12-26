"""Open B-spline bases on [0, 1]: values and the first two derivatives.

A degree-p basis on ``n`` uniform knot spans has ``n + p`` functions, is C^(p-1)
inside the patch and interpolates at both ends (open knot vector), so the first
and last functions alone carry the edge values and the first two carry the edge
slopes. The algorithm is Piegl and Tiller's A2.3.
"""

from __future__ import annotations

from typing import Dict, Tuple

import numpy as np


class BSplineBasis:
    """Open uniform B-spline basis of degree ``degree`` on ``spans`` knot spans of [0, 1]."""

    def __init__(self, degree: int, spans: int) -> None:
        if degree < 1:
            raise ValueError("degree must be at least 1")
        if spans < 1:
            raise ValueError("spans must be at least 1")
        self.degree = int(degree)
        self.spans = int(spans)
        inner = np.linspace(0.0, 1.0, self.spans + 1)
        self.knots = np.concatenate([np.zeros(self.degree), inner, np.ones(self.degree)])
        self.breaks = inner
        self._values: Dict[Tuple[float, int], Tuple[int, np.ndarray]] = {}

    @property
    def size(self) -> int:
        """Number of basis functions (control points along this direction)."""
        return self.spans + self.degree

    def span(self, u: float) -> int:
        """Knot-span index ``k`` with knots[k] <= u < knots[k + 1] (the last span takes u = 1)."""
        p = self.degree
        if u >= 1.0:
            return self.size - 1
        if u <= 0.0:
            return p
        return int(np.searchsorted(self.knots, u, side="right")) - 1

    def evaluate(self, u: float, derivatives: int = 2) -> Tuple[int, np.ndarray]:
        """``(first, values)``: the p + 1 non-zero functions start at index ``first``;
        ``values[k]`` holds their k-th derivatives, k = 0 .. ``derivatives``. The array is
        read-only: a tensor-product quadrature asks for each parameter once per line, so
        the values are kept."""
        key = (float(u), int(derivatives))
        kept = self._values.get(key)
        if kept is None:
            kept = self._values[key] = self._evaluate_new(u, derivatives)
            kept[1].setflags(write=False)
        return kept

    def _evaluate_new(self, u: float, derivatives: int) -> Tuple[int, np.ndarray]:
        p, U = self.degree, self.knots
        k = self.span(u)
        ndu = np.zeros((p + 1, p + 1))
        left, right = np.zeros(p + 1), np.zeros(p + 1)
        ndu[0, 0] = 1.0
        for j in range(1, p + 1):
            left[j] = u - U[k + 1 - j]
            right[j] = U[k + j] - u
            saved = 0.0
            for r in range(j):
                ndu[j, r] = right[r + 1] + left[j - r]
                temp = ndu[r, j - 1] / ndu[j, r]
                ndu[r, j] = saved + right[r + 1] * temp
                saved = left[j - r] * temp
            ndu[j, j] = saved
        n = min(derivatives, p)
        ders = np.zeros((derivatives + 1, p + 1))
        ders[0] = ndu[:, p]
        a = np.zeros((2, p + 1))
        for r in range(p + 1):
            s1, s2 = 0, 1
            a[0, 0] = 1.0
            for kk in range(1, n + 1):
                d = 0.0
                rk, pk = r - kk, p - kk
                if r >= kk:
                    a[s2, 0] = a[s1, 0] / ndu[pk + 1, rk]
                    d = a[s2, 0] * ndu[rk, pk]
                j1 = 1 if rk >= -1 else -rk
                j2 = kk - 1 if r - 1 <= pk else p - r
                for j in range(j1, j2 + 1):
                    a[s2, j] = (a[s1, j] - a[s1, j - 1]) / ndu[pk + 1, rk + j]
                    d += a[s2, j] * ndu[rk + j, pk]
                if r <= pk:
                    a[s2, kk] = -a[s1, kk - 1] / ndu[pk + 1, r]
                    d += a[s2, kk] * ndu[r, pk]
                ders[kk, r] = d
                s1, s2 = s2, s1
        factor = float(p)
        for kk in range(1, n + 1):
            ders[kk] *= factor
            factor *= p - kk
        return k - p, ders

    def gauss(self, points: int | None = None) -> Tuple[np.ndarray, np.ndarray]:
        """Gauss points and weights over [0, 1], ``points`` per knot span (default degree + 1)."""
        x, w = np.polynomial.legendre.leggauss(points or self.degree + 1)
        a, b = self.breaks[:-1, None], self.breaks[1:, None]
        return (0.5 * (b - a) * x + 0.5 * (a + b)).ravel(), (0.5 * (b - a) * w).ravel()
