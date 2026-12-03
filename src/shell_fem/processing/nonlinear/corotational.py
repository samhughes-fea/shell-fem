"""Element-independent corotational (EICR) internal force and consistent tangent of a shell element.

Each shell element keeps its linear stiffness ``K`` (global DOFs, undeformed mesh)
and is moved through large rigid rotations by a frame that follows it. With
``X_a`` the undeformed and ``x_a`` the current node positions (``~`` measured from
the node centroid) and ``R_a`` the nodal rotations:

    R_r   = argmin sum_a |R^T x~_a - X~_a|^2          (best-fit rotation, polar decomposition)
    u_a'  = R_r^T x~_a - X~_a                         (deformational translation)
    t_a'  = log(R_r^T R_a)                            (deformational rotation)
    f'    = K d'                                      (d' stacks [u_a', t_a'])

The global internal force is ``f = P^T Lambda H^T f'``: ``Lambda`` rotates each
3-vector by ``R_r``, ``H`` maps spins to rotation-vector increments (identity on
translations) and ``P`` is the projector that removes the rigid motion from a
displacement increment. The consistent tangent is

    K_T = P^T Lambda H^T K H Lambda^T P            material
          - P^T F_nm G                              rotation of the element frame
          + P^T Lambda L Lambda^T P                 variation of H (nodal moments)
          + d(P^T)/dd g                             variation of the projector

with ``G`` the spin of the best-fit frame per unit node motion. It is not symmetric
away from equilibrium. Strains are small within each element; rotations and
displacements are unlimited. Because only ``K`` is used, the formulation works for
every shell element in the library (flat Tri3, Quad4, Quad8 and the curved Quad8 and
Tri6) without changing it, and will work for later elements the same way.

The best-fit frame (rather than one built from particular element sides) keeps the
formulation independent of node numbering and lets curved and quadratic elements
use it. Its spin follows from linearising the polar condition
``sum_a (R_r^T x~_a) x X~_a = 0``:

    delta omega = -A^{-1} sum_a S(X^_a) delta x_a,   A = B - tr(B) I,   B = sum_a x~_a X^_a^T,   X^_a = R_r X~_a.

Second-order local strains
--------------------------
The frame removes the rigid rotation of the element as a whole but not the
rotations within it, and a quadratic element bent into an arc reads that as
membrane strain. ``element_second_order_operators`` adds the in-plane Green-Lagrange
terms of the deformational translations to the membrane strain,

    eps_xx += 1/2 u,x . u,x,   eps_yy += 1/2 u,y . u,y,   gam_xy += u,x . u,y,

with the gradients of all three translations along the element's local (or point)
tangent axes, integrated on the element's membrane rule. On a prestressed but
undeformed element their tangent is the element's geometric stiffness ``K_g``, the
one linear buckling uses, so the Newton tangent and linear buckling agree at the
start of a path. With them, quadratic elements need no finer mesh than linear ones
(Tri3 and Quad4 go without: they have no rotation within them to correct, and the
terms lock a bilinear membrane).

``CorotationalShellGroup`` evaluates all elements with the same node count at once
(stacked NumPy arrays), which is what the assembly uses; ``CorotationalShell`` is
the same for one element.

References: C. C. Rankin and F. A. Brogan, "An element independent corotational
procedure for the treatment of large rotations", J. Pressure Vessel Technology 108
(1986) 165-174; C. A. Felippa and B. Haugen, "A unified formulation of small-strain
corotational finite elements: I. Theory", CMAME 194 (2005) 2285-2335.
"""

from __future__ import annotations

from typing import Optional, Tuple

import numpy as np

from shell_fem.processing.nonlinear.rotations import (
    batch_rotation_vector,
    batch_skew,
    batch_spin_to_rotvec,
    batch_spin_to_rotvec_derivative,
)


def best_fit_rotation(X_rel: np.ndarray, x_rel: np.ndarray) -> np.ndarray:
    """Proper rotations R minimising sum |R^T x_a - X_a|^2 (positions relative to their centroids).

    Works on one element ((n, 3) arrays) or a stack ((E, n, 3)).
    """
    B0 = np.swapaxes(x_rel, -1, -2) @ X_rel
    U, _, Vt = np.linalg.svd(B0)
    sign = np.sign(np.linalg.det(U @ Vt))
    D = np.broadcast_to(np.eye(3), B0.shape).copy()
    D[..., 2, 2] = np.where(sign == 0.0, 1.0, sign)
    return U @ D @ Vt


def element_second_order_operators(element) -> dict:
    """Operators of the second-order membrane strain of one shell element, at its membrane points.

    Returns ``BN`` (p, 3, 6n), the linear map from element DOFs to the membrane
    resultants N (as ``membrane_prestress``); ``Gx`` and ``Gy`` (p, 3, 6n), the
    gradients of the three translations along the local axes; ``A`` (3, 3), the
    membrane stiffness; and ``wJ`` (p,), the integration weights. All act on the
    element's global DOFs (the flat elements' warping correction included).
    """
    rule = element.membrane_rule() if hasattr(element, "membrane_rule") else element.stiffness_rule()
    size = element.n_dof
    T = element.transformation
    C = element.section.C_ee
    n = element.N_NODES
    d = element.dofs_per_node
    BN, Gx, Gy, wJ = [], [], [], []
    for xi, eta, w in rule:
        _, detJ, dNdx = element.jacobian(xi, eta)
        e, _ = element.strain_state(np.eye(size), xi, eta)
        BN.append(C[:3] @ e)
        gx, gy = np.zeros((3, size)), np.zeros((3, size))
        for k in range(3):
            gx[k, d * np.arange(n) + k] = dNdx[0]
            gy[k, d * np.arange(n) + k] = dNdx[1]
        Gx.append(gx @ T)
        Gy.append(gy @ T)
        wJ.append(w * detJ)
    return {"BN": np.array(BN), "Gx": np.array(Gx), "Gy": np.array(Gy), "A": C[:3, :3].copy(), "wJ": np.array(wJ)}


class CorotationalShellGroup:
    """EICR of a stack of shell elements with the same number of nodes and six DOFs per node.

    ``X`` (E, n, 3) are the undeformed node coordinates and ``stiffness`` (E, 6n, 6n)
    the linear element stiffness matrices in global DOFs. ``second_order`` stacks the
    arrays of ``element_second_order_operators`` (each with a leading E axis); without
    it the local strains are linear.
    """

    def __init__(self, X: np.ndarray, stiffness: np.ndarray, second_order: Optional[dict] = None):
        self.X = np.asarray(X, dtype=float)
        self.stiffness = np.asarray(stiffness, dtype=float)
        self.second_order = second_order
        self.E, self.n = self.X.shape[:2]
        if self.stiffness.shape != (self.E, 6 * self.n, 6 * self.n):
            raise ValueError("a corotational shell needs six DOFs per node")
        self.X_rel = self.X - self.X.mean(axis=1, keepdims=True)
        n, size = self.n, 6 * self.n
        M = np.eye(size).reshape(n, 6, n, 6)
        M[:, :3, :, :3] -= np.eye(3)[None, :, None, :] / n  # removes the mean translation
        self.M = M.reshape(size, size)

    def force_and_tangent(self, u: np.ndarray, R_nodes: np.ndarray,
                          tangent: bool = True) -> Tuple[np.ndarray, Optional[np.ndarray]]:
        """Internal forces (E, 6n) and, when ``tangent``, consistent tangents (E, 6n, 6n).

        ``u`` (E, n, 3) are the node translations from the undeformed mesh and
        ``R_nodes`` (E, n, 3, 3) the nodal rotation matrices. Translations rather than
        positions keep round-off small when the displacements are small.
        """
        E, n = self.E, self.n
        size = 6 * n
        u = np.asarray(u, dtype=float)
        u_rel = u - u.mean(axis=1, keepdims=True)
        x_rel = self.X_rel + u_rel
        R = best_fit_rotation(self.X_rel, x_rel)  # (E, 3, 3)
        u_def = np.einsum("eba,enb->ena", R - np.eye(3), self.X_rel) + np.einsum("eba,enb->ena", R, u_rel)
        t_def = batch_rotation_vector(np.einsum("eba,enbc->enac", R, R_nodes))
        d = np.concatenate([u_def, t_def], axis=2).reshape(E, size)
        f_lin = np.einsum("eij,ej->ei", self.stiffness, d)
        K_local = self.stiffness
        if self.second_order is not None:
            f_nl, K_nl = self._second_order(d, tangent)
            f_lin = f_lin + f_nl
            if tangent:
                K_local = self.stiffness + K_nl
        f_def = f_lin.reshape(E, n, 6)
        H = batch_spin_to_rotvec(t_def)  # (E, n, 3, 3)
        g = np.empty((E, n, 6))
        g[:, :, :3] = np.einsum("eab,enb->ena", R, f_def[:, :, :3])
        g[:, :, 3:] = np.einsum("eab,encb,enc->ena", R, H, f_def[:, :, 3:])
        g_flat = g.reshape(E, size)

        X_hat = np.einsum("eab,enb->ena", R, self.X_rel)
        B = np.einsum("ena,enb->eab", x_rel, X_hat)
        A = B - np.trace(B, axis1=1, axis2=2)[:, None, None] * np.eye(3)
        A_inv = np.linalg.inv(A)
        SX = batch_skew(X_hat)  # (E, n, 3, 3)
        G4 = np.zeros((E, 3, n, 6))  # delta omega = G delta d
        G4[:, :, :, :3] = -np.einsum("eij,enjk->eink", A_inv, SX)
        G = G4.reshape(E, 3, size)
        Psi4 = np.zeros((E, n, 6, 3))
        Psi4[:, :, :3, :] = batch_skew(x_rel)
        Psi4[:, :, 3:, :] = -np.eye(3)
        Psi = Psi4.reshape(E, size, 3)
        P = self.M + Psi @ G
        f = np.einsum("eij,ei->ej", P, g_flat)
        if not tangent:
            return f, None

        P4 = P.reshape(E, n, 2, 3, size)
        Yu = np.einsum("eba,enbj->enaj", R, P4[:, :, 0])  # R^T P (translation rows)
        Z = np.einsum("eba,enbj->enaj", R, P4[:, :, 1])  # R^T P (rotation rows)
        Y = np.stack([Yu, H @ Z], axis=2).reshape(E, size, size)
        K = np.swapaxes(Y, 1, 2) @ K_local @ Y  # material (and second-order local)
        F_nm = batch_skew(g.reshape(E, 2 * n, 3)).reshape(E, size, 3)
        PT = np.swapaxes(P, 1, 2)
        K -= PT @ F_nm @ G  # rotation of the element frame
        LH = batch_spin_to_rotvec_derivative(t_def, f_def[:, :, 3:]) @ H
        K += np.einsum("enai,enaj->eij", Z, LH @ Z)  # variation of H

        # variation of the projector with g held: d(G^T r) + G^T d(Psi^T) g, r = Psi^T g
        r = np.einsum("eia,ei->ea", Psi, g_flat)
        s = np.einsum("eab,eb->ea", A_inv, r)
        Q4 = np.zeros((E, 3, n, 6))
        Q4[:, :, :, :3] = np.swapaxes(batch_skew(g[:, :, :3]), 1, 2)
        Q = Q4.reshape(E, 3, size) @ self.M
        C4 = np.zeros((E, 3, n, 6))
        Xs = np.einsum("ena,ea->en", X_hat, s)
        C4[:, :, :, :3] = np.swapaxes(Xs[:, :, None, None] * np.eye(3) - np.einsum("ea,enb->enab", s, X_hat), 1, 2)
        C = C4.reshape(E, 3, size) @ self.M
        SXs = np.einsum("enab,eb->ena", SX, s)
        SXx = np.einsum("enab,enb->ena", SX, x_rel)
        D = np.einsum("ena,enb->eab", x_rel, SXs) - np.einsum("ea,enb->eab", s, SXx)
        ds = -A_inv @ (C + D @ G)
        rows = np.einsum("eij,enjk,ekl->enil", batch_skew(s), SX, G) + np.einsum("enij,ejl->enil", SX, ds)
        K += np.swapaxes(G, 1, 2) @ Q
        K.reshape(E, n, 6, size)[:, :, :3, :] += rows
        return f, K


    def _second_order(self, d: np.ndarray, tangent: bool):
        """Force and tangent of the second-order membrane strain, on the deformational DOFs d (E, 6n)."""
        so = self.second_order
        assert so is not None
        BN, Gx, Gy, A, wJ = so["BN"], so["Gx"], so["Gy"], so["A"], so["wJ"]
        ax = np.einsum("epkj,ej->epk", Gx, d)
        ay = np.einsum("epkj,ej->epk", Gy, d)
        eta = np.stack([0.5 * np.einsum("epk,epk->ep", ax, ax), 0.5 * np.einsum("epk,epk->ep", ay, ay),
                        np.einsum("epk,epk->ep", ax, ay)], axis=-1)
        N_lin = np.einsum("epij,ej->epi", BN, d)
        N_tot = N_lin + np.einsum("eij,epj->epi", A, eta)
        Dx = np.einsum("epk,epkj->epj", ax, Gx)
        Dy = np.einsum("epk,epkj->epj", ay, Gy)
        Dxy = np.einsum("epk,epkj->epj", ax, Gy) + np.einsum("epk,epkj->epj", ay, Gx)
        D = np.stack([Dx, Dy, Dxy], axis=2)  # (E, p, 3, 6n)
        f = np.einsum("ep,epij,epi->ej", wJ, BN, eta) + np.einsum("ep,epij,epi->ej", wJ, D, N_tot)
        if not tangent:
            return f, None
        W = wJ[:, :, None, None]
        BD = np.swapaxes(BN, 2, 3) @ (W * D)
        K = BD.sum(axis=1)
        K += np.swapaxes(K, 1, 2)
        K += (np.swapaxes(D, 2, 3) @ (A[:, None] @ (W * D))).sum(axis=1)
        Nx, Ny, Nxy = (W[..., 0, 0] * N_tot[..., i] for i in range(3))
        GxT, GyT = np.swapaxes(Gx, 2, 3), np.swapaxes(Gy, 2, 3)
        K += np.einsum("ep,epij->eij", Nx, GxT @ Gx) + np.einsum("ep,epij->eij", Ny, GyT @ Gy)
        cross = GxT @ Gy
        K += np.einsum("ep,epij->eij", Nxy, cross + np.swapaxes(cross, 2, 3))
        return f, K


class CorotationalShell:
    """EICR of one shell element: ``X`` (n, 3) undeformed coordinates, ``stiffness`` (6n, 6n) global."""

    def __init__(self, X: np.ndarray, stiffness: np.ndarray, second_order: Optional[dict] = None):
        so = None if second_order is None else {k: np.asarray(v)[None] for k, v in second_order.items()}
        self.group = CorotationalShellGroup(np.asarray(X, dtype=float)[None], np.asarray(stiffness, dtype=float)[None],
                                            so)

    @classmethod
    def from_element(cls, element, second_order: bool = True) -> "CorotationalShell":
        """Wrap a shell element (its coordinates, linear stiffness and, by default, second-order operators)."""
        so = element_second_order_operators(element) if second_order else None
        return cls(element.coordinates, element.stiffness_matrix(), so)

    def internal_force(self, u: np.ndarray, R_nodes: np.ndarray) -> np.ndarray:
        return self.force_and_tangent(u, R_nodes, tangent=False)[0]

    def force_and_tangent(self, u: np.ndarray, R_nodes: np.ndarray, tangent: bool = True):
        """Internal force f (6n) and, when ``tangent``, the consistent tangent (6n x 6n), from node translations u (n, 3)."""
        f, K = self.group.force_and_tangent(np.asarray(u)[None], np.asarray(R_nodes)[None], tangent)
        return f[0], (None if K is None else K[0])
