"""Isogeometric Kirchhoff-Love shell patch (Kiendl, Bletzinger, Linhard and Wüchner 2009).

The displacement u(s, t) is a tensor-product B-spline of degree p (C^(p-1), p >= 2)
over the parameter square, with three global components per control point and no
rotations: the Kirchhoff-Love kinematics need only the C1 continuity the spline
already has. The geometry is the exact surface map (:mod:`.surface`), evaluated at
every quadrature point, so the curvature enters exactly instead of through facets
or nodal directors.

With a_a = x,a, j = |a_1 x a_2| and a_3 = a_1 x a_2 / j, the linear strains are

    membrane  eps_ab = 1/2 (a_a . u,b + a_b . u,a)
    bending   kap_ab = -(u,ab . a_3 + 1/j [u,1 . (a_2 x w_ab) + u,2 . (w_ab x a_1)]),
              w_ab = x,ab - b_ab a_3,  b_ab = x,ab . a_3

(the linearised change of b_ab, signed so that a flat plate has kap = -w,xx as in
CLPT). Both tensors are taken to a local orthonormal frame (e1 the material axis
projected on the surface, e3 = a_3) in engineering Voigt form and loaded through the
laminate's A, B and D, so unsymmetric laminates keep their coupling. There is no
transverse shear: this is a thin-shell (CLPT) model.

Membrane locking. A pure-displacement spline shell locks in membrane on thin curved
shells at coarse spans, as every isoparametric shell does: its membrane strains cannot
vanish in inextensional bending. ``membrane="projected"`` (the default) L2-projects the
covariant membrane strains on reduced spline spaces, one degree lower in each direction
the strain differentiates (e_ss on degree (p-1, p), e_tt on (p, p-1), e_st on
(p-1, p-1)), a B-bar method in the spirit of Bouclier, Elguedj and Combescure (2012) and
Greco et al. (2017). It keeps exactly the rigid-body modes, changes nothing on plates
in bending, and lifts the R/t = 1000 hemisphere at degree 3 on 8 x 8 spans from 0.72 to
0.98. ``membrane="standard"`` is the plain displacement form. The projection is global
over the patch, so the stiffness is dense.

Boundary conditions act on control points. The first row of control points carries
an edge's displacement and the first two rows its slope across the edge, so

* ``fix(edge, components)`` holds displacement components along an edge (a hinge
  or a diaphragm);
* ``clamp(edge)`` also holds the rotation about the edge, by a penalty on the
  linearised rotation (:meth:`KirchhoffLovePatch.rotation_operator`), so the
  membrane strain at the edge stays free;
* ``symmetry(edge, axis)`` imposes a symmetry plane through the edge whose normal
  is the global ``axis``: u_axis = 0 on the edge and no rotation about it (the
  other two components of the second row follow the first). The parameter lines
  must cross the edge at right angles, as in a mirror-symmetric map.

Reference: J. Kiendl, K.-U. Bletzinger, J. Linhard and R. Wüchner, "Isogeometric
shell analysis with Kirchhoff-Love elements", Comput. Methods Appl. Mech. Engrg. 198
(2009) 3902-3914.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from laminate_constitutive_model.laminate_kinematics import integrate_abd
from laminate_constitutive_model.laminate_mechanics import Laminate
from shell_fem.pre_processing.element_library._vectors import cross3
from shell_fem.processing.isogeometric.basis import BSplineBasis

EDGES = ("s0", "s1", "t0", "t1")
AXES = {"x": 0, "y": 1, "z": 2}


@dataclass
class _Point:
    first: Tuple[int, int]
    N: np.ndarray  # (6, nb): N, N_s, N_t, N_ss, N_st, N_tt of the local functions
    ids: np.ndarray  # control-point ids of the local functions
    geometry: Dict[str, np.ndarray]


class KirchhoffLovePatch:
    """One spline patch of a Kirchhoff-Love shell over a surface map.

    Parameters
    ----------
    surface:
        Object with ``derivatives(s, t)`` (:mod:`shell_fem.processing.isogeometric.surface`).
    laminate:
        The section; its A, B and D are used (offsets included through B).
    spans:
        Knot spans along s and t (one int for both).
    degree:
        Spline degree, 2 or higher (3 by default: degree 2 shows membrane locking
        on thin curved shells at coarse spans).
    material_axis:
        Global direction projected on the surface as the laminate's 0 degree axis.
    """

    #: Unknowns at each control point (the three global displacement components).
    dofs_per_control = 3

    def __init__(self, surface, laminate: Laminate, spans=8, degree: int = 3,
                 material_axis: Sequence[float] = (1.0, 0.0, 0.0), membrane: str = "projected") -> None:
        if degree < 2:
            raise ValueError("a Kirchhoff-Love patch needs C1 continuity: degree >= 2")
        if membrane not in ("projected", "standard"):
            raise ValueError("membrane must be 'projected' or 'standard'")
        self.membrane = membrane
        ns, nt = (spans, spans) if isinstance(spans, (int, np.integer)) else tuple(spans)
        self.surface = surface
        self.laminate = laminate
        self.basis = (BSplineBasis(degree, int(ns)), BSplineBasis(degree, int(nt)))
        self.degree = int(degree)
        self.material_axis = np.asarray(material_axis, dtype=float)
        self.abd = integrate_abd(laminate)
        self._fixed: Dict[int, float] = {}
        self._ties: List[Tuple[int, int]] = []
        self._clamped: List[Tuple[str, float]] = []
        self._K: Optional[np.ndarray] = None
        self._projection: Optional[list] = None
        self._F = np.zeros(self.n_dof)
        self._points: Dict[Tuple[float, float, bool], _Point] = {}

    # ------------------------------------------------------------------ layout
    @property
    def shape(self) -> Tuple[int, int]:
        return self.basis[0].size, self.basis[1].size

    @property
    def n_control(self) -> int:
        return self.shape[0] * self.shape[1]

    @property
    def n_dof(self) -> int:
        return self.dofs_per_control * self.n_control

    def control_id(self, i: int, j: int) -> int:
        return i + j * self.shape[0]

    def edge_rows(self, edge: str, row: int = 0) -> List[int]:
        """Control-point ids of the ``row``-th row in from ``edge`` (row 0 is on it)."""
        m, n = self.shape
        if edge == "s0":
            return [self.control_id(row, j) for j in range(n)]
        if edge == "s1":
            return [self.control_id(m - 1 - row, j) for j in range(n)]
        if edge == "t0":
            return [self.control_id(i, row) for i in range(m)]
        if edge == "t1":
            return [self.control_id(i, n - 1 - row) for i in range(m)]
        raise ValueError(f"edge must be one of {EDGES}")

    # ------------------------------------------------------------ evaluation
    def _evaluate(self, s: float, t: float, geometry: bool = True) -> _Point:
        key = (float(s), float(t), geometry)
        cached = self._points.get(key)
        if cached is None:
            cached = self._points[key] = self._evaluate_new(s, t, geometry)
        return cached

    def _evaluate_new(self, s: float, t: float, geometry: bool) -> _Point:
        (fs, Bs), (ft, Bt) = self.basis[0].evaluate(s), self.basis[1].evaluate(t)
        p1 = self.degree + 1
        N = np.empty((6, p1 * p1))
        N[0] = np.outer(Bt[0], Bs[0]).ravel()
        N[1] = np.outer(Bt[0], Bs[1]).ravel()
        N[2] = np.outer(Bt[1], Bs[0]).ravel()
        N[3] = np.outer(Bt[0], Bs[2]).ravel()
        N[4] = np.outer(Bt[1], Bs[1]).ravel()
        N[5] = np.outer(Bt[2], Bs[0]).ravel()
        jj, ii = np.meshgrid(np.arange(ft, ft + p1), np.arange(fs, fs + p1), indexing="ij")
        ids = (ii + jj * self.shape[0]).ravel()
        return _Point((fs, ft), N, ids, self.surface.derivatives(s, t) if geometry else {})

    def _frame(self, g: Dict[str, np.ndarray]):
        a1, a2 = g["x_s"], g["x_t"]
        n = cross3(a1, a2)
        j = float(np.linalg.norm(n))
        a3 = n / j
        e1 = self.material_axis - np.dot(self.material_axis, a3) * a3
        if np.linalg.norm(e1) < 1e-8 * max(np.linalg.norm(self.material_axis), 1e-300):
            e1 = a1 - np.dot(a1, a3) * a3
        e1 = e1 / np.linalg.norm(e1)
        e2 = cross3(a3, e1)
        metric = np.array([[a1 @ a1, a1 @ a2], [a1 @ a2, a2 @ a2]])
        contra = np.linalg.solve(metric, np.vstack([a1, a2]))  # rows a^1, a^2
        c = np.array([[e1 @ contra[0], e1 @ contra[1]], [e2 @ contra[0], e2 @ contra[1]]])  # c[i, a] = e_i . a^a
        T = np.array([
            [c[0, 0] ** 2, c[0, 1] ** 2, 2 * c[0, 0] * c[0, 1]],
            [c[1, 0] ** 2, c[1, 1] ** 2, 2 * c[1, 0] * c[1, 1]],
            [2 * c[0, 0] * c[1, 0], 2 * c[0, 1] * c[1, 1], 2 * (c[0, 0] * c[1, 1] + c[0, 1] * c[1, 0])],
        ])  # [eps_11, eps_22, eps_12] (covariant) -> [E_11, E_22, 2 E_12] (local Cartesian)
        return a1, a2, a3, j, T, np.vstack([e1, e2, a3])

    def strain_operators(self, point: _Point) -> Tuple[np.ndarray, np.ndarray, float, np.ndarray]:
        """Membrane and bending operators (3 x 3nb each, local Voigt), the area element and the frame."""
        g, N = point.geometry, point.N
        a1, a2, a3, j, T, frame = self._frame(g)
        d1, d2 = N[1][:, None], N[2][:, None]
        cov_m = np.vstack([(d1 * a1).ravel(), (d2 * a2).ravel(), (0.5 * (d2 * a1 + d1 * a2)).ravel()])
        rows = []
        for key, idx in (("x_ss", 3), ("x_tt", 5), ("x_st", 4)):
            x_ab = g[key]
            w = x_ab - np.dot(x_ab, a3) * a3
            rows.append((-(N[idx][:, None] * a3 + (d1 * cross3(a2, w) + d2 * cross3(w, a1)) / j)).ravel())
        cov_b = np.vstack(rows)
        return T @ cov_m, T @ cov_b, j, frame

    def _gather(self, ids: np.ndarray) -> np.ndarray:
        return (3 * ids[:, None] + np.arange(3)[None, :]).ravel()

    # -------------------------------------------------------------- assembly
    def _quadrature(self):
        (s_pts, s_w), (t_pts, t_w) = self.basis[0].gauss(), self.basis[1].gauss()
        for t, wt in zip(t_pts, t_w):
            for s, ws in zip(s_pts, s_w):
                yield s, t, ws * wt

    def stiffness_matrix(self) -> np.ndarray:
        if self._K is not None:
            return self._K
        K = np.zeros((self.n_dof, self.n_dof))
        C = self.abd
        if self.membrane == "standard":
            for s, t, w in self._quadrature():
                p = self._evaluate(s, t)
                Bm, Bb, j, _ = self.strain_operators(p)
                B = np.vstack([Bm, Bb])
                dofs = self._gather(p.ids)
                K[np.ix_(dofs, dofs)] += B.T @ C @ B * (w * j)
        else:
            K = self._projected_stiffness()
        for edge, alpha in self._clamped:
            K += self._clamp_penalty(edge, alpha)
        self._K = 0.5 * (K + K.T)
        return self._K

    # ------------------------------------------------------------- rotations
    def rotation_operator(self, s: float, t: float, tau: np.ndarray) -> Tuple[np.ndarray, np.ndarray, float]:
        """Linearised rotation about the unit tangent ``tau`` at (s, t).

        Returns the row phi over the local DOFs (``phi @ u_local``), their global DOF
        indices in this patch, and the element size across ``tau``. With m = tau x a_3,
        phi = da_3 . m = -(a_3 . u,a)(a^a . m): for a rigid rotation omega it is
        omega . tau, whichever way a_3 points.
        """
        p = self._evaluate(s, t)
        a1, a2 = p.geometry["x_s"], p.geometry["x_t"]
        n = cross3(a1, a2)
        a3 = n / np.linalg.norm(n)
        metric = np.array([[a1 @ a1, a1 @ a2], [a1 @ a2, a2 @ a2]])
        contra = np.linalg.solve(metric, np.vstack([a1, a2]))
        m = cross3(tau, a3)
        c1, c2 = float(contra[0] @ m), float(contra[1] @ m)
        row = -((c1 * p.N[1] + c2 * p.N[2])[:, None] * a3[None, :]).ravel()
        across = 0 if abs(c1) * np.linalg.norm(a1) >= abs(c2) * np.linalg.norm(a2) else 1
        h = float(np.linalg.norm(a1 if across == 0 else a2)) / self.basis[across].spans
        return row, self._gather(p.ids), h

    def _bending_scale(self) -> float:
        """Largest diagonal term of D: the stiffness scale of the rotation penalties."""
        return float(np.max(np.diag(self.abd[3:, 3:])))

    def _clamp_penalty(self, edge: str, alpha: float) -> np.ndarray:
        """alpha D / h int_edge phi^2 dl: no rotation about the edge."""
        K = np.zeros((self.n_dof, self.n_dof))
        along = 0 if edge in ("t0", "t1") else 1
        fixed = {"s0": 0.0, "s1": 1.0, "t0": 0.0, "t1": 1.0}[edge]
        pts, wts = self.basis[along].gauss()
        D = self._bending_scale()
        for u, w in zip(pts, wts):
            s, t = (u, fixed) if along == 0 else (fixed, u)
            x_u = self._evaluate(s, t).geometry["x_s" if along == 0 else "x_t"]
            dl = float(np.linalg.norm(x_u))
            row, dofs, h = self.rotation_operator(s, t, x_u / dl)
            K[np.ix_(dofs, dofs)] += alpha * D / h * w * dl * np.outer(row, row)
        return K

    # ------------------------------------------------------ projected membrane
    def _membrane_spaces(self) -> List[Tuple[BSplineBasis, BSplineBasis]]:
        """Reduced spaces of the covariant membrane strains e_ss, e_tt and e_st.

        Each strain loses one degree (and one order of continuity) in the directions it
        differentiates: e_ss lives on degree (p-1, p), e_tt on (p, p-1) and e_st on
        (p-1, p-1). Projecting every component on (p-1, p-1) instead leaves three
        spurious in-plane modes in a flat patch; these spaces keep exactly the six
        rigid-body modes.
        """
        p, (bs, bt) = self.degree, self.basis
        degrees = ((p - 1, p), (p, p - 1), (p - 1, p - 1))
        return [(BSplineBasis(a, bs.spans), BSplineBasis(b, bt.spans)) for a, b in degrees]

    @staticmethod
    def _reduced(space: Tuple[BSplineBasis, BSplineBasis], s: float, t: float) -> Tuple[np.ndarray, np.ndarray]:
        b0, b1 = space
        (fs, Bs), (ft, Bt) = b0.evaluate(s, 0), b1.evaluate(t, 0)
        jj, ii = np.meshgrid(np.arange(ft, ft + b1.degree + 1), np.arange(fs, fs + b0.degree + 1), indexing="ij")
        return np.outer(Bt[0], Bs[0]).ravel(), (ii + jj * b0.size).ravel()

    def _projected_stiffness(self) -> np.ndarray:
        """Stiffness with the membrane strains L2-projected on :meth:`_membrane_spaces` (B-bar).

        With P_c the projection of covariant component c (its reduced coefficients as a
        function of the control displacements), the membrane energy is P^T A_cov P over
        the reduced spaces, the coupling P^T (B-term) and bending is unchanged; A_cov
        and B_cov are A and B pulled back to covariant components at each point.
        """
        C, nd = self.abd, self.n_dof
        spaces = self._membrane_spaces()
        sizes = [b0.size * b1.size for b0, b1 in spaces]
        offset = np.concatenate([[0], np.cumsum(sizes)])
        nr = int(offset[-1])
        mass = [np.zeros((n, n)) for n in sizes]
        G = np.zeros((nr, nd))
        A_red = np.zeros((nr, nr))
        H = np.zeros((nr, nd))
        K = np.zeros((nd, nd))
        for s, t, w in self._quadrature():
            p = self._evaluate(s, t)
            Bm, Bb, j, _ = self.strain_operators(p)
            T = self._frame(p.geometry)[4]
            covariant = np.linalg.solve(T, Bm)
            A_cov, B_cov = T.T @ C[:3, :3] @ T, T.T @ C[:3, 3:]
            dofs, dA = self._gather(p.ids), w * j
            local = [self._reduced(sp, s, t) for sp in spaces]
            rows = [offset[c] + local[c][1] for c in range(3)]
            for c in range(3):
                phi, ids = local[c]
                mass[c][np.ix_(ids, ids)] += np.outer(phi, phi) * dA
                G[np.ix_(rows[c], dofs)] += np.outer(phi, covariant[c]) * dA
                H[np.ix_(rows[c], dofs)] += np.outer(phi, B_cov[c] @ Bb) * dA
                for e in range(3):
                    A_red[np.ix_(rows[c], rows[e])] += A_cov[c, e] * np.outer(phi, local[e][0]) * dA
            K[np.ix_(dofs, dofs)] += Bb.T @ C[3:, 3:] @ Bb * dA
        P = np.vstack([np.linalg.solve(mass[c], G[offset[c]:offset[c + 1]]) for c in range(3)])
        self._projection = [spaces, offset, P]
        coupling = P.T @ H
        return K + P.T @ A_red @ P + coupling + coupling.T

    def membrane_strains(self, u: np.ndarray, s: float, t: float) -> np.ndarray:
        """Membrane strains [E_11, E_22, 2 E_12] (local frame) of control displacements u at (s, t)."""
        p = self._evaluate(s, t)
        if self.membrane == "standard":
            Bm = self.strain_operators(p)[0]
            return Bm @ u.reshape(-1, 3)[p.ids].ravel()
        if self._projection is None:
            self.stiffness_matrix()
        spaces, offset, P = self._projection  # type: ignore[misc]
        covariant = np.empty(3)
        for c in range(3):
            phi, ids = self._reduced(spaces[c], s, t)
            covariant[c] = phi @ (P[offset[c] + ids] @ u)
        return self._frame(p.geometry)[4] @ covariant

    # ------------------------------------------------------------------ loads
    def add_point_load(self, s: float, t: float, force: Sequence[float]) -> "KirchhoffLovePatch":
        """A force (global components) at the surface point (s, t)."""
        p = self._evaluate(s, t, geometry=False)
        f = np.asarray(force, dtype=float)
        for k, cp in enumerate(p.ids):
            self._F[self.dofs_per_control * cp: self.dofs_per_control * cp + 3] += p.N[0, k] * f
        return self

    def add_area_load(self, traction) -> "KirchhoffLovePatch":
        """A load per unit area: a global 3-vector, or a callable of the surface point x."""
        for s, t, w in self._quadrature():
            p = self._evaluate(s, t)
            j = float(np.linalg.norm(cross3(p.geometry["x_s"], p.geometry["x_t"])))
            q = np.asarray(traction(p.geometry["x"]) if callable(traction) else traction, dtype=float)
            for k, cp in enumerate(p.ids):
                self._F[self.dofs_per_control * cp: self.dofs_per_control * cp + 3] += p.N[0, k] * q * (w * j)
        return self

    def add_edge_load(self, edge: str, force: Sequence[float]) -> "KirchhoffLovePatch":
        """A total force (global components) spread uniformly per unit length along an edge."""
        along = 0 if edge in ("t0", "t1") else 1
        fixed = {"s0": 0.0, "s1": 1.0, "t0": 0.0, "t1": 1.0}[edge]
        pts, wts = self.basis[along].gauss()
        rows = []
        for u, w in zip(pts, wts):
            s, t = (u, fixed) if along == 0 else (fixed, u)
            p = self._evaluate(s, t)
            rows.append((p, w * float(np.linalg.norm(p.geometry["x_s" if along == 0 else "x_t"]))))
        length = sum(dl for _, dl in rows)
        f = np.asarray(force, dtype=float) / length
        for p, dl in rows:
            for k, cp in enumerate(p.ids):
                self._F[self.dofs_per_control * cp: self.dofs_per_control * cp + 3] += p.N[0, k] * f * dl
        return self

    def clear_loads(self) -> "KirchhoffLovePatch":
        """Remove every load (the stiffness is kept, so another load case solves quickly)."""
        self._F = np.zeros(self.n_dof)
        return self

    def add_pressure(self, pressure: float) -> "KirchhoffLovePatch":
        """A pressure along the surface normal a_3 = x_s x x_t (positive along it)."""
        for s, t, w in self._quadrature():
            p = self._evaluate(s, t)
            n = cross3(p.geometry["x_s"], p.geometry["x_t"])  # |n| = j: the area element is included
            for k, cp in enumerate(p.ids):
                self._F[self.dofs_per_control * cp: self.dofs_per_control * cp + 3] += p.N[0, k] * pressure * n * w
        return self

    # ------------------------------------------------------ boundary conditions
    def _components(self, components) -> List[int]:
        return [AXES[c] if isinstance(c, str) else int(c) for c in components]

    def fix(self, edge: str, components=("x", "y", "z")) -> "KirchhoffLovePatch":
        for cp in self.edge_rows(edge):
            for c in self._components(components):
                self._fixed[self.dofs_per_control * cp + c] = 0.0
        return self

    def fix_point(self, s: float, t: float, components=("x", "y", "z")) -> "KirchhoffLovePatch":
        """Hold components at a patch corner (the only points a single control point carries)."""
        if s not in (0.0, 1.0) or t not in (0.0, 1.0):
            raise ValueError("fix_point takes a patch corner: s and t each 0 or 1")
        i = 0 if s == 0.0 else self.shape[0] - 1
        j = 0 if t == 0.0 else self.shape[1] - 1
        for c in self._components(components):
            self._fixed[self.dofs_per_control * self.control_id(i, j) + c] = 0.0
        return self

    def clamp(self, edge: str, alpha: float = 1.0e3) -> "KirchhoffLovePatch":
        """Hold the edge and its rotation about itself.

        The edge's control points are fixed; the rotation about the edge tangent is held
        by a penalty ``alpha D / h``, as at a seam between joined patches. Holding the whole
        second row of control points instead would also stop the membrane strain over the
        first knot span, which stiffens a curved or stretched shell by O(h).
        """
        if edge not in EDGES:
            raise ValueError(f"edge must be one of {EDGES}")
        self.fix(edge)
        self._clamped.append((edge, float(alpha)))
        self._K = None
        return self

    def symmetry(self, edge: str, axis: str) -> "KirchhoffLovePatch":
        k = AXES[axis]
        for cp0, cp1 in zip(self.edge_rows(edge, 0), self.edge_rows(edge, 1)):
            self._fixed[3 * cp0 + k] = 0.0
            for c in range(3):
                if c != k:
                    self._ties.append((3 * cp1 + c, 3 * cp0 + c))
        return self

    def _constraint_basis(self) -> np.ndarray:
        """T (n_dof x n_free) with u = T u_free satisfying every fix and tie."""
        n = self.n_dof
        master = np.arange(n)

        def root(d: int) -> int:
            while master[d] != d:
                d = master[d]
            return d

        for slave, other in self._ties:
            a, b = root(slave), root(other)
            if a != b:
                master[a] = b
        roots = np.array([root(d) for d in range(n)])
        fixed = {root(d) for d in self._fixed}
        free = [d for d in range(n) if roots[d] == d and d not in fixed]
        column = {d: k for k, d in enumerate(free)}
        T = np.zeros((n, len(free)))
        for d in range(n):
            r = roots[d]
            if r in column:
                T[d, column[r]] = 1.0
        return T

    # ------------------------------------------------------------------ solve
    def solve(self) -> "KirchhoffLoveSolution":
        T = self._constraint_basis()
        K = T.T @ self.stiffness_matrix() @ T
        u = T @ np.linalg.solve(K, T.T @ self._F)
        return KirchhoffLoveSolution(self, u)


class KirchhoffLoveSolution:
    """Control-point displacements of a solved patch, evaluated anywhere on it."""

    def __init__(self, patch: KirchhoffLovePatch, control_displacements: np.ndarray) -> None:
        self.patch = patch
        self.u = control_displacements
        #: Work of the loads, half of u dot F, which is the strain energy of the solved patch.
        self.external_work = 0.5 * float(control_displacements @ patch._F)

    def displacement(self, s: float, t: float) -> np.ndarray:
        """Global displacement of the surface point (s, t)."""
        p = self.patch._evaluate(s, t, geometry=False)
        return p.N[0] @ self.u.reshape(-1, self.patch.dofs_per_control)[p.ids, :3]

    def resultants(self, s: float, t: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """``(N, M, frame)``: membrane forces [Nx, Ny, Nxy] and moments [Mx, My, Mxy] in the
        local frame (rows e1, e2, e3 of ``frame``) at (s, t)."""
        p = self.patch._evaluate(s, t)
        _, Bb, _, frame = self.patch.strain_operators(p)
        ue = self.u.reshape(-1, 3)[p.ids].ravel()
        e = np.concatenate([self.patch.membrane_strains(self.u, s, t), Bb @ ue])
        r = self.patch.abd @ e
        return r[:3], r[3:], frame
