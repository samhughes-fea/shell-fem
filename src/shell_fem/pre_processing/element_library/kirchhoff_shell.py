"""Discrete-Kirchhoff shell elements: Kirchhoff-Love bending without a shear penalty.

``DKTShellElement`` (``"tri3_dkt"``) is the flat 3-node shell of Batoz, Bathe and Ho
(1980): the constant-strain membrane and drilling term of ``Tri3ShellElement`` and the
discrete Kirchhoff triangle (DKT) for bending. Transverse shear strain energy is
dropped; the Kirchhoff constraint is imposed exactly at discrete points instead.

The rotations beta (beta_x = theta_y, beta_y = -theta_x, the convention of
``ShellElement.bending_B``) are interpolated quadratically over the triangle, with the
corner values the nodal rotations and the mid-side values eliminated by the
Kirchhoff constraints along each edge k (from node i to node j, length L, unit
tangent s and in-plane normal n):

    tangential   beta_s(mid) = -w,s(mid) of the cubic Hermite w along the edge
                             = -3/(2L) (w_j - w_i) - 1/4 (beta_s,i + beta_s,j)
    normal       beta_n varies linearly: beta_n(mid) = 1/2 (beta_n,i + beta_n,j)

so the curvature kappa = [beta_x,x, beta_y,y, beta_x,y + beta_y,x] is linear in the
element and depends on the corner w, theta_x and theta_y only. The 3-point rule
integrates the bending stiffness exactly.

The section comes from ``CLPTModel`` (A, B and D; any coupling of unsymmetric
laminates is kept). Its penalty shear stiffness is not used, and the element has no
transverse shear resultant; recover transverse shear stresses with
``EquilibriumStressRecoverer``. Enriched kinematics (RZT, layerwise) are refused.

Reference: J.-L. Batoz, K.-J. Bathe and L.-W. Ho, "A study of three-node triangular
plate bending elements", Int. J. Numer. Meth. Engng 15 (1980) 1771-1812.
"""

from __future__ import annotations

import numpy as np

from laminate_constitutive_model.laminate_kinematics import CLPTModel
from shell_fem.pre_processing.element_library.shell import Tri3ShellElement


class DKTShellElement(Tri3ShellElement):
    """3-node Kirchhoff-Love shell: CST membrane, DKT bending, no transverse shear."""

    TOPOLOGY = "tri3_dkt"

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        if not isinstance(self.kinematics, CLPTModel):
            raise ValueError(
                f"{self.TOPOLOGY} is a Kirchhoff-Love element: give it CLPTModel(), "
                f"not {type(self.kinematics).__name__}"
            )
        self._mid = self._midside_rotations()

    def _rotation_rows(self, i: int) -> np.ndarray:
        """2 x 18 rows giving the nodal beta = (theta_y, -theta_x) of corner i."""
        P = np.zeros((2, 18))
        P[0, 6 * i + 4] = 1.0
        P[1, 6 * i + 3] = -1.0
        return P

    def _midside_rotations(self) -> list:
        """beta at the mid-side of edges (0,1), (1,2), (2,0) as 2 x 18 operators."""
        xy = self.local_xy
        mids = []
        for i, j in self.EDGES:
            d = xy[j] - xy[i]
            length = float(np.hypot(*d))
            s = d / length
            n = np.array([s[1], -s[0]])
            beta_sum = self._rotation_rows(i) + self._rotation_rows(j)
            dw = np.zeros(18)
            dw[6 * j + 2], dw[6 * i + 2] = 1.0, -1.0
            M = -1.5 / length * np.outer(s, dw) - 0.25 * np.outer(s, s) @ beta_sum + 0.5 * np.outer(n, n) @ beta_sum
            mids.append(M)
        return mids

    def _dkt_bending(self, xi: float, eta: float) -> np.ndarray:
        """Curvature rows [kx, ky, kxy] (3 x 18) on the standard local DOFs."""
        L1, L2, L3 = 1.0 - xi - eta, xi, eta
        # derivatives of the six quadratic shape functions with respect to (xi, eta)
        dL = np.array([[-1.0, 1.0, 0.0], [-1.0, 0.0, 1.0]])
        L = (L1, L2, L3)
        dN = [dL[:, a] * (4.0 * L[a] - 1.0) for a in range(3)]
        for a, b in self.EDGES:
            dN.append(4.0 * (dL[:, a] * L[b] + L[a] * dL[:, b]))
        J, _, _ = self.jacobian(xi, eta)
        dNdx = np.linalg.solve(J, np.array(dN).T)  # 2 x 6, rows d/dx, d/dy
        ops = [self._rotation_rows(a) for a in range(3)] + list(self._mid)
        dbeta_dx = sum(dNdx[0, k] * ops[k] for k in range(6))
        dbeta_dy = sum(dNdx[1, k] * ops[k] for k in range(6))
        return np.vstack([dbeta_dx[0], dbeta_dy[1], dbeta_dx[1] + dbeta_dy[0]])

    def in_plane_operator(self, xi: float, eta: float) -> np.ndarray:
        B = super().in_plane_operator(xi, eta)
        B[3:6] = self._expand_standard(self._dkt_bending(xi, eta))
        return B

    def _gamma0_operator(self, xi, eta):
        return np.zeros((2, 18))


__all__ = ["DKTShellElement"]


def _register() -> None:
    from shell_fem.pre_processing.element_library.shell import DEFAULT_ELEMENTS

    if DKTShellElement.TOPOLOGY not in DEFAULT_ELEMENTS.names():
        DEFAULT_ELEMENTS.register(DKTShellElement)


_register()
