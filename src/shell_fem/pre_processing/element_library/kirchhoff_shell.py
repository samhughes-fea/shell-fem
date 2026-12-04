"""Discrete-Kirchhoff shell elements: Kirchhoff-Love bending without a shear penalty.

``DKQShellElement`` (``"quad4_dkq"``) is the 4-node version on Quad4's membrane
(Batoz and Ben Tahar 1982); the construction below applies to both.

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
element (DKT) and depends on the corner w, theta_x and theta_y only. The 3-point rule
integrates the DKT bending stiffness exactly.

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
from shell_fem.pre_processing.element_library.shell import Quad4ShellElement, Quad8ShellElement, Tri3ShellElement


class _DiscreteKirchhoff:
    """Discrete Kirchhoff bending shared by DKT and DKQ (mixed in before the flat element).

    The subclass gives ``_rotation_shape_derivatives(xi, eta)``: the natural
    derivatives (2 x (corners + edges)) of the quadratic rotation interpolation,
    corners first, then one mid-side per entry of ``EDGES``.
    """

    TOPOLOGY: str
    EDGES: tuple
    N_NODES: int

    def _check_kirchhoff(self) -> None:
        if not isinstance(self.kinematics, CLPTModel):  # type: ignore[attr-defined]
            raise ValueError(
                f"{self.TOPOLOGY} is a Kirchhoff-Love element: give it CLPTModel(), "
                f"not {type(self.kinematics).__name__}"  # type: ignore[attr-defined]
            )
        self._mid = self._midside_rotations()

    def _rotation_rows(self, i: int) -> np.ndarray:
        """2 x 6n rows giving the nodal beta = (theta_y, -theta_x) of corner i."""
        P = np.zeros((2, 6 * self.N_NODES))
        P[0, 6 * i + 4] = 1.0
        P[1, 6 * i + 3] = -1.0
        return P

    def _midside_rotations(self) -> list:
        """beta at the mid-side of each edge as a 2 x 6n operator (the Kirchhoff constraints)."""
        xy = self.local_xy  # type: ignore[attr-defined]
        mids = []
        for i, j in self.EDGES:
            d = xy[j] - xy[i]
            length = float(np.hypot(*d))
            s = d / length
            n = np.array([s[1], -s[0]])
            beta_sum = self._rotation_rows(i) + self._rotation_rows(j)
            dw = np.zeros(6 * self.N_NODES)
            dw[6 * j + 2], dw[6 * i + 2] = 1.0, -1.0
            M = -1.5 / length * np.outer(s, dw) - 0.25 * np.outer(s, s) @ beta_sum + 0.5 * np.outer(n, n) @ beta_sum
            mids.append(M)
        return mids

    def _rotation_shape_derivatives(self, xi: float, eta: float) -> np.ndarray:
        raise NotImplementedError

    def _dk_bending(self, xi: float, eta: float) -> np.ndarray:
        """Curvature rows [kx, ky, kxy] (3 x 6n) on the standard local DOFs."""
        J, _, _ = self.jacobian(xi, eta)  # type: ignore[attr-defined]
        dNdx = np.linalg.solve(J, self._rotation_shape_derivatives(xi, eta))  # rows d/dx, d/dy
        ops = [self._rotation_rows(a) for a in range(self.N_NODES)] + list(self._mid)
        dbeta_dx = sum(dNdx[0, k] * ops[k] for k in range(len(ops)))
        dbeta_dy = sum(dNdx[1, k] * ops[k] for k in range(len(ops)))
        return np.vstack([dbeta_dx[0], dbeta_dy[1], dbeta_dx[1] + dbeta_dy[0]])

    def in_plane_operator(self, xi: float, eta: float) -> np.ndarray:
        B = super().in_plane_operator(xi, eta)  # type: ignore[misc]
        B[3:6] = self._expand_standard(self._dk_bending(xi, eta))  # type: ignore[attr-defined]
        return B

    def _gamma0_operator(self, xi, eta):
        return np.zeros((2, 6 * self.N_NODES))


class DKTShellElement(_DiscreteKirchhoff, Tri3ShellElement):
    """3-node Kirchhoff-Love shell: CST membrane, DKT bending, no transverse shear."""

    TOPOLOGY = "tri3_dkt"

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self._check_kirchhoff()

    def _rotation_shape_derivatives(self, xi, eta):
        L = (1.0 - xi - eta, xi, eta)
        dL = np.array([[-1.0, 1.0, 0.0], [-1.0, 0.0, 1.0]])
        dN = [dL[:, a] * (4.0 * L[a] - 1.0) for a in range(3)]
        for a, b in self.EDGES:
            dN.append(4.0 * (dL[:, a] * L[b] + L[a] * dL[:, b]))
        return np.array(dN).T


class DKQShellElement(_DiscreteKirchhoff, Quad4ShellElement):
    """4-node Kirchhoff-Love shell: Quad4 membrane (with its incompatible modes), DKQ bending.

    The rotations use the 8-node serendipity interpolation over the bilinear
    geometry; the mid-side values come from the same edge constraints as DKT (Batoz
    and Ben Tahar 1982). 2 x 2 Gauss integration.
    """

    TOPOLOGY = "quad4_dkq"

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self._check_kirchhoff()

    def _rotation_shape_derivatives(self, xi, eta):
        return Quad8ShellElement.shape_functions(self, xi, eta)[1]


__all__ = ["DKQShellElement", "DKTShellElement"]


def _register() -> None:
    from shell_fem.pre_processing.element_library.shell import DEFAULT_ELEMENTS

    for cls in (DKTShellElement, DKQShellElement):
        if cls.TOPOLOGY not in DEFAULT_ELEMENTS.names():
            DEFAULT_ELEMENTS.register(cls)


_register()
