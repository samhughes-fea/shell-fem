"""Isogeometric Reissner-Mindlin shell patch: spline displacement and rotation over an exact surface.

The shear-deformable counterpart of :class:`~shell_fem.processing.isogeometric.kirchhoff_love.KirchhoffLovePatch`
(Benson, Bazilevs, Hsu and Hughes 2010, with the exact director of Dornisch, Klinkel and
Simeon 2013). Each control point carries the three global displacement components u and
the three global components of a rotation vector theta, both on the same tensor-product
B-spline of degree p. The director is the exact unit normal a_3 of the surface map at
every quadrature point, never an interpolated nodal normal, and it turns by
d = theta x a_3, so a point at height z through the wall moves by u + z d.

With a_a = x,a the linear strains are

    membrane  eps_ab = 1/2 (a_a . u,b + a_b . u,a)
    bending   kap_ab = 1/2 (a_a . d,b + a_b . d,a + a_3,a . u,b + a_3,b . u,a)
    shear     gam_a  = a_a . d + a_3 . u,a

with d,a = theta,a x a_3 + theta x a_3,a. On a flat plate kap_xx = theta_y,x, which is
-w,xx when the shear vanishes: the sign of the Kirchhoff-Love patch and of CLPT. All
three vanish for a rigid-body motion (u = omega x x + c, theta = omega) on any surface.
They are taken to the local orthonormal frame of the Kirchhoff-Love patch (e1 the
material axis projected on the surface) and loaded through the laminate's generalised
section: A, B and D, and the transverse shear stiffness in the order [yz, xz].

Drilling. The rotation about the normal, theta . a_3, does not move the director and
so has no stiffness of its own. As in the finite elements it is tied to the in-plane
rotation of the surface, 1/2 (e2 . u,1 - e1 . u,2), by a penalty ``drilling_factor``
times the in-plane shear stiffness A66. Three global rotations (rather than two about
local axes) let patches that meet at a kink share their control points' rotations.

This is the pure displacement form, integrated with p + 1 Gauss points a span: it
converges, and it locks in transverse shear and in membrane on thin shells at coarse
spans, as the pure displacement Kirchhoff-Love patch locks in membrane.

Boundary conditions act on the first row of control points only, since the rotation is
an unknown: ``fix(edge, components)`` takes any of ``"x", "y", "z", "rx", "ry", "rz"``,
``clamp(edge)`` holds all six and ``symmetry(edge, axis)`` holds the displacement along
``axis`` and the rotations about the other two axes.

References: D. J. Benson, Y. Bazilevs, M.-C. Hsu and T. J. R. Hughes, "Isogeometric shell
analysis: the Reissner-Mindlin shell", Comput. Methods Appl. Mech. Engrg. 199 (2010)
276-289; W. Dornisch, S. Klinkel and B. Simeon, "Isogeometric Reissner-Mindlin shell
analysis with exactly calculated director vectors", Comput. Methods Appl. Mech. Engrg.
253 (2013) 491-504.
"""

from __future__ import annotations

from typing import List, Optional, Sequence, Tuple

import numpy as np

from laminate_constitutive_model.laminate_kinematics import FSDTModel
from laminate_constitutive_model.laminate_mechanics import Laminate
from shell_fem.processing.isogeometric.kirchhoff_love import AXES, EDGES, KirchhoffLovePatch, _Point

COMPONENTS = {**AXES, "rx": 3, "ry": 4, "rz": 5}


class ReissnerMindlinPatch(KirchhoffLovePatch):
    """One spline patch of a Reissner-Mindlin (first-order shear) shell over a surface map.

    Parameters
    ----------
    surface:
        Object with ``derivatives(s, t)`` (:mod:`shell_fem.processing.isogeometric.surface`).
    laminate:
        The section; its A, B, D and transverse shear stiffness are used.
    spans:
        Knot spans along s and t (one int for both).
    degree:
        Spline degree, 2 or higher (3 by default).
    material_axis:
        Global direction projected on the surface as the laminate's 0 degree axis.
    drilling_factor:
        Penalty on the rotation about the normal, as a fraction of A66.
    kinematics:
        The through-thickness model giving the section; ``FSDTModel()`` by default.
    """

    #: Unknowns at each control point (three displacements, then three rotations, global).
    dofs_per_control = 6

    def __init__(self, surface, laminate: Laminate, spans=8, degree: int = 3,
                 material_axis: Sequence[float] = (1.0, 0.0, 0.0), drilling_factor: float = 1.0e-3,
                 kinematics=None) -> None:
        super().__init__(surface, laminate, spans, degree, material_axis, membrane="standard")
        section = (kinematics if kinematics is not None else FSDTModel()).generalized_section(laminate)
        if section.n_functions:
            raise ValueError("the Reissner-Mindlin patch takes first-order shear kinematics, not an enriched model")
        self.section = section
        self.drilling_factor = float(drilling_factor)

    # ------------------------------------------------------------ evaluation
    def _gather(self, ids: np.ndarray) -> np.ndarray:
        return (6 * ids[:, None] + np.arange(6)[None, :]).ravel()

    @property
    def drilling_modulus(self) -> float:
        """Penalty modulus (force per length) tying theta . a_3 to the in-plane rotation."""
        A = self.section.C_ee[:3, :3]
        return self.drilling_factor * max(float(A[2, 2]), float(np.max(np.abs(A))) * 1e-6)

    def strain_operators(self, point: _Point):
        """``(B_m, B_b, B_s, drill, j, frame)`` at a point, over the local unknowns.

        B_m and B_b are 3 x 6nb in local Voigt form, B_s is 2 x 6nb ordered
        [gamma_yz, gamma_xz], ``drill`` is the row of the drilling constraint, ``j`` the
        area element and ``frame`` the local triad (rows e1, e2, a_3). The unknowns of
        local function k are columns 6k .. 6k + 5: u, then theta.
        """
        g, N = point.geometry, point.N
        a1, a2, a3, j, T, frame = self._frame(g)
        a = (a1, a2)
        normal_rate = (np.cross(g["x_ss"], a2) + np.cross(a1, g["x_st"]),
                       np.cross(g["x_st"], a2) + np.cross(a1, g["x_tt"]))
        a3_d = tuple((r - np.dot(r, a3) * a3) / j for r in normal_rate)  # a_3,s and a_3,t
        N0, dN = N[0][:, None], (N[1][:, None], N[2][:, None])
        nb = N.shape[1]

        def row(u_part: np.ndarray, theta_part: np.ndarray) -> np.ndarray:
            return np.hstack([u_part, theta_part]).ravel()

        zero = np.zeros((nb, 3))
        cov_m = np.vstack([row(dN[0] * a1, zero), row(dN[1] * a2, zero), row(0.5 * (dN[1] * a1 + dN[0] * a2), zero)])
        cov_b = []
        for al, be in ((0, 0), (1, 1), (0, 1)):
            u_part = 0.5 * (dN[be] * a3_d[al] + dN[al] * a3_d[be])
            theta_part = 0.5 * (dN[be] * np.cross(a3, a[al]) + N0 * np.cross(a3_d[be], a[al])
                                + dN[al] * np.cross(a3, a[be]) + N0 * np.cross(a3_d[al], a[be]))
            cov_b.append(row(u_part, theta_part))
        cov_s = np.vstack([row(dN[al] * a3, N0 * np.cross(a3, a[al])) for al in (0, 1)])
        metric = np.array([[a1 @ a1, a1 @ a2], [a1 @ a2, a2 @ a2]])
        contra = np.linalg.solve(metric, np.vstack([a1, a2]))
        e1, e2 = frame[0], frame[1]
        c = np.array([[e1 @ contra[0], e1 @ contra[1]], [e2 @ contra[0], e2 @ contra[1]]])  # c[i, a] = e_i . a^a
        local_s = c @ cov_s  # [gamma_xz, gamma_yz]
        spin = sum(dN[al] * (c[0, al] * e2 - c[1, al] * e1) for al in (0, 1))  # 2 x the in-plane rotation of u
        drill = row(-0.5 * spin, N0 * a3)
        return T @ cov_m, T @ np.vstack(cov_b), local_s[::-1], drill, j, frame

    # -------------------------------------------------------------- assembly
    def stiffness_matrix(self) -> np.ndarray:
        if self._K is not None:
            return self._K
        K = np.zeros((self.n_dof, self.n_dof))
        C_ee, C_ss, k_drill = self.section.C_ee[:6, :6], self.section.C_ss[:2, :2], self.drilling_modulus
        for s, t, w in self._quadrature():
            p = self._evaluate(s, t)
            Bm, Bb, Bs, drill, j, _ = self.strain_operators(p)
            B = np.vstack([Bm, Bb])
            dofs = self._gather(p.ids)
            K[np.ix_(dofs, dofs)] += (B.T @ C_ee @ B + Bs.T @ C_ss @ Bs + k_drill * np.outer(drill, drill)) * (w * j)
        self._K = 0.5 * (K + K.T)
        return self._K

    def membrane_strains(self, u: np.ndarray, s: float, t: float) -> np.ndarray:
        """Membrane strains [E_11, E_22, 2 E_12] (local frame) of the control unknowns u at (s, t)."""
        p = self._evaluate(s, t)
        return self.strain_operators(p)[0] @ u.reshape(-1, 6)[p.ids].ravel()

    # ------------------------------------------------------------------ loads
    def add_point_moment(self, s: float, t: float, moment: Sequence[float]) -> "ReissnerMindlinPatch":
        """A moment (global components) at the surface point (s, t)."""
        p = self._evaluate(s, t, geometry=False)
        m = np.asarray(moment, dtype=float)
        for k, cp in enumerate(p.ids):
            self._F[6 * cp + 3: 6 * cp + 6] += p.N[0, k] * m
        return self

    # ------------------------------------------------------ boundary conditions
    def _components(self, components) -> List[int]:
        return [COMPONENTS[c] if isinstance(c, str) else int(c) for c in components]

    def clamp(self, edge: str, alpha: Optional[float] = None) -> "ReissnerMindlinPatch":
        """Hold the displacement and the rotation of the edge (``alpha`` is not used: no penalty is needed)."""
        if edge not in EDGES:
            raise ValueError(f"edge must be one of {EDGES}")
        self.fix(edge, tuple(COMPONENTS))
        return self

    def symmetry(self, edge: str, axis: str) -> "ReissnerMindlinPatch":
        """A symmetry plane through the edge with global normal ``axis``: no displacement
        along it and no rotation about the other two axes."""
        k = AXES[axis]
        self.fix(edge, [k] + [3 + c for c in range(3) if c != k])
        return self

    # ------------------------------------------------------------------ solve
    def solve(self) -> "ReissnerMindlinSolution":  # type: ignore[override]
        T = self._constraint_basis()
        K = T.T @ self.stiffness_matrix() @ T
        return ReissnerMindlinSolution(self, T @ np.linalg.solve(K, T.T @ self._F))


class ReissnerMindlinSolution:
    """Control-point displacements and rotations of a solved patch, evaluated anywhere on it."""

    def __init__(self, patch: ReissnerMindlinPatch, control_unknowns: np.ndarray) -> None:
        self.patch = patch
        self.u = control_unknowns
        #: Work of the loads, half of u dot F, which is the strain energy of the solved patch.
        self.external_work = 0.5 * float(control_unknowns @ patch._F)

    def displacement(self, s: float, t: float) -> np.ndarray:
        """Global displacement of the surface point (s, t)."""
        p = self.patch._evaluate(s, t, geometry=False)
        return p.N[0] @ self.u.reshape(-1, 6)[p.ids, :3]

    def rotation(self, s: float, t: float) -> np.ndarray:
        """Global rotation vector at the surface point (s, t)."""
        p = self.patch._evaluate(s, t, geometry=False)
        return p.N[0] @ self.u.reshape(-1, 6)[p.ids, 3:]

    def resultants(self, s: float, t: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """``(N, M, Q, frame)``: membrane forces [Nx, Ny, Nxy], moments [Mx, My, Mxy] and
        transverse shear forces [Qyz, Qxz] in the local frame (rows e1, e2, a_3 of ``frame``) at (s, t)."""
        p = self.patch._evaluate(s, t)
        Bm, Bb, Bs, _, _, frame = self.patch.strain_operators(p)
        ue = self.u.reshape(-1, 6)[p.ids].ravel()
        r = self.patch.section.C_ee[:6, :6] @ np.concatenate([Bm @ ue, Bb @ ue])
        return r[:3], r[3:], self.patch.section.C_ss[:2, :2] @ (Bs @ ue), frame


__all__: List[str] = ["ReissnerMindlinPatch", "ReissnerMindlinSolution"]
