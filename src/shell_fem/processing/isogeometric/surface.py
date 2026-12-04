"""Surface maps for isogeometric shells: x(s, t) and its first and second derivatives.

The isogeometric Kirchhoff-Love patch takes its geometry from a map of the
parameter square [0, 1]^2, evaluated exactly at every quadrature point, and puts
its displacement on a B-spline basis over the same square. Any object with
``derivatives(s, t)`` returning ``x, x_s, x_t, x_ss, x_st, x_tt`` (3-vectors)
serves. :class:`ParametricSurface` builds one from a point function, with
analytic derivatives when they are given and central differences otherwise;
:class:`KernelPatchSurface` wraps the geometry kernel's ``PartitionPatch``, whose
derivatives are analytic.
"""

from __future__ import annotations

from typing import Callable, Dict, Optional

import numpy as np

Derivatives = Dict[str, np.ndarray]
KEYS = ("x", "x_s", "x_t", "x_ss", "x_st", "x_tt")


class ParametricSurface:
    """x(s, t) on [0, 1]^2 from ``point(s, t)``.

    ``derivatives`` (optional) returns the dict of :data:`KEYS`. Without it the
    derivatives come from central differences of step ``h`` (one-sided steps are
    never needed: the map is evaluated a step outside the square, so ``point``
    must accept that).
    """

    def __init__(self, point: Callable[[float, float], np.ndarray],
                 derivatives: Optional[Callable[[float, float], Derivatives]] = None, h: float = 1e-4) -> None:
        self.point = point
        self._derivatives = derivatives
        self.h = float(h)

    def derivatives(self, s: float, t: float) -> Derivatives:
        if self._derivatives is not None:
            return self._derivatives(s, t)
        h, f = self.h, lambda a, b: np.asarray(self.point(a, b), dtype=float)
        x = f(s, t)
        xs_p, xs_m, xt_p, xt_m = f(s + h, t), f(s - h, t), f(s, t + h), f(s, t - h)
        return {
            "x": x,
            "x_s": (xs_p - xs_m) / (2 * h),
            "x_t": (xt_p - xt_m) / (2 * h),
            "x_ss": (xs_p - 2 * x + xs_m) / h**2,
            "x_tt": (xt_p - 2 * x + xt_m) / h**2,
            "x_st": (f(s + h, t + h) - f(s + h, t - h) - f(s - h, t + h) + f(s - h, t - h)) / (4 * h * h),
        }


class KernelPatchSurface:
    """A geometry kernel ``PartitionPatch`` (across-partition t, span z) on [0, 1]^2.

    s runs across the partition (the patch's own t) and t along the span from
    ``z0`` to ``z1`` (the patch's first and last stations by default). The patch
    is C2 across and C1 (PCHIP) along the span, so its second span derivative
    jumps at stations; place spline knots there, or use enough spans, for the
    quadrature to see them.

    ``reverse=True`` runs s the other way across the partition (s = 1 - the
    patch's t), which turns the normal a_3 = x_s x x_t over.
    """

    def __init__(self, patch, z0: Optional[float] = None, z1: Optional[float] = None,
                 reverse: bool = False) -> None:
        self.patch = patch
        self.z0 = float(patch.z[0] if z0 is None else z0)
        self.z1 = float(patch.z[-1] if z1 is None else z1)
        if not self.z1 > self.z0:
            raise ValueError("z1 must be greater than z0")
        self.reverse = bool(reverse)

    def derivatives(self, s: float, t: float) -> Derivatives:
        L = self.z1 - self.z0
        sign = -1.0 if self.reverse else 1.0
        d = self.patch.derivatives(1.0 - float(s) if self.reverse else float(s), self.z0 + float(t) * L)
        return {"x": d["x"], "x_s": sign * d["x_t"], "x_t": d["x_z"] * L,
                "x_ss": d["x_tt"], "x_st": sign * d["x_tz"] * L, "x_tt": d["x_zz"] * L * L}
