"""Finite rotations: the exponential and logarithm of SO(3) and the tangent maps of a rotation vector.

A rotation vector ``theta`` stands for ``R = exp(S(theta))``, where ``S(v) w = v x w``.
Increments are spatial spins: ``R <- exp(S(dtheta)) R``, so ``dtheta`` is in global
axes, like the rotation DOFs of the linear solver.

``spin_to_rotvec(theta)`` is the matrix ``H`` with ``delta theta = H delta phi`` for a
spatial spin ``delta phi`` (``delta R R^T = S(delta phi)``). It is the inverse of the
left Jacobian of SO(3):

    H(theta) = I - 1/2 S(theta) + eta S(theta)^2,   eta = (1 - (t/2) cot(t/2)) / t^2,  t = |theta|.

``spin_to_rotvec_derivative(theta, m)`` is ``d(H(theta)^T m) / d theta``, the matrix the
corotational tangent needs:

    L = -1/2 S(m) + eta [(theta . m) I + theta m^T - 2 m theta^T] + mu (theta (theta . m) - t^2 m) theta^T,

with ``mu = eta'(t) / t``. The ``batch_*`` functions do the same on stacks of
vectors and matrices (the last axes are 3 or 3 x 3).

References: C. A. Felippa and B. Haugen, "A unified formulation of small-strain
corotational finite elements: I. Theory", Comput. Methods Appl. Mech. Engrg. 194
(2005) 2285-2335; J. Argyris, "An excursion into large rotations", CMAME 32 (1982) 85-155.
"""

from __future__ import annotations

import numpy as np

_SMALL = 1.0e-4


def skew(v) -> np.ndarray:
    """S(v), with S(v) w = v x w (real or complex)."""
    return np.array([[0.0 * v[0], -v[2], v[1]], [v[2], 0.0 * v[0], -v[0]], [-v[1], v[0], 0.0 * v[0]]])


def rotation_matrix(theta) -> np.ndarray:
    """exp(S(theta)) by Rodrigues' formula."""
    theta = np.asarray(theta)
    t2 = theta @ theta
    S = skew(theta)
    if abs(t2) < _SMALL**2:
        a = 1.0 - t2 / 6.0 + t2 * t2 / 120.0
        b = 0.5 - t2 / 24.0 + t2 * t2 / 720.0
    else:
        t = np.sqrt(t2)
        a = np.sin(t) / t
        b = (1.0 - np.cos(t)) / t2
    return np.eye(3) + a * S + b * (S @ S)


def rotation_vector(R: np.ndarray) -> np.ndarray:
    """log(R) as a rotation vector of length in [0, pi], through the quaternion (Shepperd's method)."""
    R = np.asarray(R, dtype=float)
    tr = R[0, 0] + R[1, 1] + R[2, 2]
    k = int(np.argmax([tr, R[0, 0], R[1, 1], R[2, 2]]))
    if k == 0:
        w = 0.5 * np.sqrt(max(1.0 + tr, 0.0))
        q = np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]]) / (4.0 * w)
    else:
        i = k - 1
        j, m = (i + 1) % 3, (i + 2) % 3
        q = np.zeros(3)
        q[i] = 0.5 * np.sqrt(max(1.0 + 2.0 * R[i, i] - tr, 0.0))
        w = (R[m, j] - R[j, m]) / (4.0 * q[i])
        q[j] = (R[j, i] + R[i, j]) / (4.0 * q[i])
        q[m] = (R[m, i] + R[i, m]) / (4.0 * q[i])
    if w < 0.0:
        w, q = -w, -q
    s = np.linalg.norm(q)
    if s < 1.0e-12:
        return 2.0 * q / max(w, 1e-300)
    return 2.0 * np.arctan2(s, w) * q / s


def spin_to_rotvec(theta) -> np.ndarray:
    """H(theta): delta theta = H delta phi for a spatial spin delta phi (accepts complex theta)."""
    theta = np.asarray(theta)
    t2 = theta @ theta
    if abs(t2) < _SMALL**2:
        eta = 1.0 / 12.0 + t2 / 720.0 + t2 * t2 / 30240.0
    else:
        t = np.sqrt(t2)
        eta = (1.0 - 0.5 * t / np.tan(0.5 * t)) / t2
    S = skew(theta)
    return np.eye(3) - 0.5 * S + eta * (S @ S)


def spin_to_rotvec_derivative(theta: np.ndarray, m: np.ndarray) -> np.ndarray:
    """L = d(H(theta)^T m) / d theta (3 x 3)."""
    return batch_spin_to_rotvec_derivative(np.asarray(theta, dtype=float)[None], np.asarray(m, dtype=float)[None])[0]


# ---------------------------------------------------------------------------- batched
def batch_skew(v: np.ndarray) -> np.ndarray:
    """S(v) for a stack of vectors (..., 3) -> (..., 3, 3)."""
    v = np.asarray(v)
    S = np.zeros(v.shape + (3,), dtype=v.dtype)
    S[..., 0, 1], S[..., 0, 2] = -v[..., 2], v[..., 1]
    S[..., 1, 0], S[..., 1, 2] = v[..., 2], -v[..., 0]
    S[..., 2, 0], S[..., 2, 1] = -v[..., 1], v[..., 0]
    return S


def _eta_mu(t2: np.ndarray) -> tuple:
    """eta(t) and mu = eta'(t) / t of the spin-to-rotation-vector map, for t^2 = |theta|^2."""
    small = t2 < _SMALL**2
    t = np.sqrt(np.where(small, 1.0, t2))
    half = 0.5 * t
    c = half / np.tan(half)
    dc = 0.5 / np.tan(half) - 0.25 * t / np.sin(half) ** 2
    eta = np.where(small, 1.0 / 12.0 + t2 / 720.0 + t2 * t2 / 30240.0, (1.0 - c) / t**2)
    mu = np.where(small, 1.0 / 360.0 + t2 / 7560.0, -dc / t**3 - 2.0 * (1.0 - c) / t**4)
    return eta, mu


def batch_spin_to_rotvec(theta: np.ndarray) -> np.ndarray:
    """H(theta) for a stack of rotation vectors (..., 3) -> (..., 3, 3)."""
    eta, _ = _eta_mu(np.einsum("...i,...i->...", theta, theta))
    S = batch_skew(theta)
    return np.eye(3) - 0.5 * S + eta[..., None, None] * (S @ S)


def batch_spin_to_rotvec_derivative(theta: np.ndarray, m: np.ndarray) -> np.ndarray:
    """d(H(theta)^T m) / d theta for stacks of theta and m (..., 3) -> (..., 3, 3)."""
    t2 = np.einsum("...i,...i->...", theta, theta)
    tm = np.einsum("...i,...i->...", theta, m)
    eta, mu = _eta_mu(t2)
    outer = np.einsum("...i,...j->...ij", theta, m)
    L = -0.5 * batch_skew(m)
    L += eta[..., None, None] * (tm[..., None, None] * np.eye(3) + outer - 2.0 * np.swapaxes(outer, -1, -2))
    w = theta * tm[..., None] - t2[..., None] * m
    L += mu[..., None, None] * np.einsum("...i,...j->...ij", w, theta)
    return L


def batch_rotation_vector(R: np.ndarray) -> np.ndarray:
    """log(R) for a stack of rotation matrices (..., 3, 3) -> (..., 3)."""
    R = np.asarray(R, dtype=float)
    a = 0.5 * np.stack([R[..., 2, 1] - R[..., 1, 2], R[..., 0, 2] - R[..., 2, 0], R[..., 1, 0] - R[..., 0, 1]], -1)
    s = np.linalg.norm(a, axis=-1)
    c = 0.5 * (np.trace(R, axis1=-2, axis2=-1) - 1.0)
    theta = np.arctan2(s, c)
    scale = np.where(s > 1e-12, theta / np.where(s > 1e-12, s, 1.0), 1.0)
    out = a * scale[..., None]
    far = c < 0.0  # beyond 90 degrees the axial vector loses accuracy: use the quaternion
    if np.any(far):
        flat_R, flat_out = R.reshape(-1, 3, 3), out.reshape(-1, 3)
        for i in np.flatnonzero(far.ravel()):
            flat_out[i] = rotation_vector(flat_R[i])
        out = flat_out.reshape(out.shape)
    return out
