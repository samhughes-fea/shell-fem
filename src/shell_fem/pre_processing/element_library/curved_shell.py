"""Curved quadratic shell elements: 8-node quad and 6-node triangle.

The flat elements project their nodes onto one mean plane, so a curved surface is
approximated by facets. These elements follow the curved geometry of their quadratic
interpolation instead. Every integration point has its own tangent frame (e1, e2,
e3) and the shell director d is interpolated from the surface normals at the nodes,
in the manner of degenerated-solid shells (Ahmad, Irons and Zienkiewicz) reduced to
stress resultants:

    membrane    eps_ab  = sym(e_a . u,b)
    bending     kap_ab  = sym(e_a . beta,b + d,a . w,b),   beta = sum N_i (theta_i x d_i)
    shear       gam_a3  = e_a . beta + d . w,a
    drilling    theta . e3 = (1/2)(e2 . u,x - e1 . u,y)   (penalty)

where derivatives are taken along the local tangent axes and w,b = u,b - eps_cb e_c is
the displacement gradient with its membrane stretch taken off. The term d,a . w,b is the
curvature coupling: without it a rigid rotation of a curved element would bend it. With
u,b in its place a uniform stretch would bend a curved element too, by b eps, and a heated
tube whose curvature varies round the section would change shape (SO-002); with w,b the
bending strain is the modified one of Koiter and Sanders,
kap_ab - (b_ac eps_cb + b_bc eps_ca) / 2, zero for rigid motions and uniform dilations.
Rotations theta are global vectors, so no nodal frames are needed for the six
standard DOFs. Enrichment amplitudes of full RZT and layerwise models are stored in
a tangent frame at each node (the material axis projected normal to the nodal
director).

Integration is selective. The quad integrates membrane and transverse shear with
2 x 2 Gauss points, which removes membrane and shear locking in thin curved shells,
and bending, drilling and enrichment terms with 3 x 3 (``integration="selective"``,
the default; ``"full"`` uses 3 x 3 for the membrane too, ``"reduced"`` 2 x 2 for
everything, as S8R). The membrane part moved to 2 x 2 includes the membrane-bending
coupling of offset or unsymmetric laminates, so the element stiffness stays positive
semi-definite. A single selective quad keeps the serendipity quad's one
non-communicable membrane mode, as S8R does; a mesh of two or more has exactly six
rigid-body modes. The triangle uses
a 6-point rule for bending and 3 points for membrane and shear.
Results are sampled at the 2 x 2 points (quad) or the 3 points (triangle).

Nodal directors come from each element's own geometry. On a smooth surface meshed
with quadratic elements they agree closely between neighbours.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Callable, Dict, Optional, Tuple

import numpy as np

from shell_fem.pre_processing.element_library._vectors import cross3
from shell_fem.pre_processing.element_library.shell import (
    Quad4ShellElement,
    ShellElement,
    _direction,
    _Q8_NODES,
    _tensor_rule,
    shape_functions as _bilinear,
)

_TRI6_NODES = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [0.5, 0.0], [0.5, 0.5], [0.0, 0.5]])
_TRI3_POINT = [(1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0), (2.0 / 3.0, 1.0 / 6.0, 1.0 / 6.0), (1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0)]


def _skew(v: np.ndarray) -> np.ndarray:
    """S(v) with S(v) w = v x w."""
    return np.array([[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]])


class CurvedShellElement(ShellElement):
    """Base of the curved shells: point-wise frames and global-rotation kinematics."""

    CURVED = True
    _keep_rows = False
    """True while the stiffness is formed: its loops ask for the same points several times."""

    def _check_order(self, order):
        return order

    # ---------------------------------------------------------------- geometry
    def _tangent_frame(self, xyz: np.ndarray, normal: np.ndarray, fallback: np.ndarray) -> np.ndarray:
        e3 = normal / np.linalg.norm(normal)
        reference = _direction(self.material_axis, xyz)
        e1 = reference - np.dot(reference, e3) * e3
        if np.linalg.norm(e1) < 1e-8 * max(np.linalg.norm(reference), 1e-300):
            e1 = fallback - np.dot(fallback, e3) * e3
        e1 = e1 / np.linalg.norm(e1)
        return np.vstack([e1, cross3(e3, e1), e3])

    def _surface(self, xi: float, eta: float):
        N, dN = self.shape_functions(xi, eta)
        a = dN @ self.coordinates  # covariant base vectors a_xi, a_eta
        return N, dN, a, cross3(a[0], a[1])

    def _build_local_frame(self) -> None:
        self._points: Dict[Tuple[float, float], dict] = {}
        X = self.coordinates
        directors, frames = [], []
        given = getattr(self, "_given_directors", None)
        for k, (xi, eta) in enumerate(self.NATURAL_NODES):
            _, _, a, n = self._surface(xi, eta)
            if np.linalg.norm(n) <= 0.0:
                raise ValueError(f"Element {self.element_id} is degenerate at a node")
            if given is not None:
                g = given[k] if np.dot(given[k], n) >= 0.0 else -given[k]  # on the element's side
                n = g
            frame = self._tangent_frame(self.global_coordinates(xi, eta), n, a[0])
            directors.append(frame[2])
            frames.append(frame[:2])
        self.directors = np.array(directors)
        self.nodal_frames = np.array(frames)  # (n, 2, 3): enrichment axes t1, t2 per node
        centre = self.global_coordinates(*self.NATURAL_CENTROID)
        _, _, a, n = self._surface(*self.NATURAL_CENTROID)
        self.frame = self._tangent_frame(centre, n, a[0])
        local = (X - centre) @ self.frame.T
        self.local_xy = local[:, :2]
        # deviation of the nodes from the centroid tangent plane, reported for information;
        # curved elements are meant to be curved, so no warping warning is raised.
        self.curvature_deviation = float(np.max(np.abs(local[:, 2])))
        self.warping = 0.0
        for xi, eta, _ in self.stiffness_rule() + self.shear_rule():
            if self._point(xi, eta)["detJ"] <= 0.0:
                raise ValueError(f"Element {self.element_id} has a non-positive Jacobian; check node ordering")

    def _point(self, xi: float, eta: float) -> dict:
        key = (round(float(xi), 13), round(float(eta), 13))
        cached = self._points.get(key)
        if cached is not None:
            return cached
        N, dN, a, n = self._surface(xi, eta)
        frame = self._tangent_frame(N @ self.coordinates, n, a[0])
        J = a @ frame[:2].T  # J[r, c] = a_r . e_c
        dNdx = np.linalg.solve(J, dN)
        d = N @ self.directors
        point = {
            "N": N,
            "dNdx": dNdx,
            "J": J,
            "detJ": float(np.linalg.det(J)),
            "frame": frame,
            "d": d,
            "dd": dNdx @ self.directors,  # d,x ; d,y
        }
        self._points[key] = point
        return point

    def jacobian(self, xi: float, eta: float):
        p = self._point(xi, eta)
        return p["J"], p["detJ"], p["dNdx"]

    def point_frame(self, xi: float, eta: float) -> np.ndarray:
        """Rows e1, e2, e3 of the tangent frame at (xi, eta)."""
        return self._point(xi, eta)["frame"]

    def curvature(self, xi: float | None = None, eta: float | None = None) -> np.ndarray:
        """Curvature tensor of the element's surface at (xi, eta), the centroid by default.

        ``b[a, b] = sym(d,a . e_b)`` in the tangent frame of :meth:`point_frame` (1/m),
        from the interpolated director: the curvature the bending strain's
        ``d,a . u,b`` term carries. Its eigenvalues are the principal curvatures,
        signed so that a surface bending away from its director is positive.
        """
        if xi is None or eta is None:
            xi, eta = self.NATURAL_CENTROID
        p = self._point(xi, eta)
        b = p["dd"] @ p["frame"][:2].T
        return 0.5 * (b + b.T)

    def _normal_estimate(self) -> np.ndarray:  # pragma: no cover - not used by curved elements
        return self._surface(*self.NATURAL_CENTROID)[3]

    @property
    def transformation(self) -> np.ndarray:
        """Identity: curved elements work directly in global DOFs."""
        return np.eye(self.n_dof)

    # --------------------------------------------------------------- operators
    def _standard_rows(self, xi: float, eta: float) -> np.ndarray:
        """9 x 6n rows on the standard DOFs: membrane (3), bending (3), shear [yz, xz] (2), drilling (1)."""
        p = self._point(xi, eta)
        kept = p.get("rows")
        if kept is not None:
            return kept
        N, dNdx, d, dd = p["N"], p["dNdx"], p["d"], p["dd"]
        e1, e2, e3 = p["frame"]
        n = self.N_NODES
        # theta_i x d_i . e = theta_i . (d_i x e): the rows of all nodes at once
        e1M, e2M = self.directors @ _skew(e1), self.directors @ _skew(e2)
        gx, gy, Ni = dNdx[0][:, None], dNdx[1][:, None], N[:, None]
        gx_e1, gy_e1, gx_e2, gy_e2 = gx * e1, gy * e1, gx * e2, gy * e2
        rows = np.zeros((9, n, 6))  # [row, node, (u, theta)]
        u, t = rows[:, :, :3], rows[:, :, 3:]
        u[0] = gx_e1
        u[1] = gy_e2
        u[2] = gy_e1 + gx_e2
        u[3] = gx * dd[0]
        t[3] = gx * e1M
        u[4] = gy * dd[1]
        t[4] = gy * e2M
        u[5] = gx * dd[1] + gy * dd[0]
        t[5] = gy * e1M + gx * e2M
        u[6] = gy * d
        t[6] = Ni * e2M
        u[7] = gx * d
        t[7] = Ni * e1M
        u[8] = -0.5 * (gx_e2 - gy_e1)
        t[8] = Ni * e3
        B = rows.reshape(9, 6 * n)
        # The director terms see w,b = u,b - E_cb e_c, the displacement gradient without
        # its membrane stretch E (module docstring, SO-002).
        bb = dd @ np.vstack([e1, e2]).T  # bb[a, c] = d,a . e_c
        tc = np.array([d @ e1, d @ e2])  # tangent part of the director
        E11, E22, E12 = B[0].copy(), B[1].copy(), 0.5 * B[2]
        B[3] -= bb[0, 0] * E11 + bb[0, 1] * E12
        B[4] -= bb[1, 0] * E12 + bb[1, 1] * E22
        B[5] -= (bb[0, 0] + bb[1, 1]) * E12 + bb[0, 1] * E22 + bb[1, 0] * E11
        B[6] -= tc[0] * E12 + tc[1] * E22
        B[7] -= tc[0] * E11 + tc[1] * E12
        if self._keep_rows:
            B.setflags(write=False)
            p["rows"] = B
        return B

    def _enrichment_projection(self, xi: float, eta: float) -> np.ndarray:
        """(n, 2, 2) components of the nodal enrichment axes in the point frame: P[i, r, c] = e_r . t_c,i."""
        frame = self._point(xi, eta)["frame"]
        return np.einsum("rk,ick->irc", frame[:2], self.nodal_frames)

    def _field_rows(self, xi: float, eta: float) -> Tuple[np.ndarray, np.ndarray]:
        """The displacement field in the axes of the point frame, from the global DOFs.

        The fibre at each node turns with that node's director, u = Σ N_i (u_i + z θ_i x d_i),
        the kinematics of the strain operators; the drilling rotation is the one about e3.
        """
        p = self._point(xi, eta)
        N, frame = p["N"], p["frame"]
        m, d = self.n_enrichment, self.dofs_per_node
        Q, drill = np.zeros((6 + 2 * m, self.n_dof)), np.zeros(self.n_dof)
        P = self._enrichment_projection(xi, eta) if m else np.zeros((self.N_NODES, 2, 2))
        for i in range(self.N_NODES):
            Q[:3, d * i:d * i + 3] = N[i] * frame
            Q[3:6, d * i + 3:d * i + 6] = -N[i] * frame @ _skew(self.directors[i])
            drill[d * i + 3:d * i + 6] = N[i] * frame[2]
            for j in range(m):
                Q[6 + 2 * j:8 + 2 * j, d * i + 6 + 2 * j:d * i + 8 + 2 * j] = N[i] * P[i]
        return Q, drill

    def in_plane_operator(self, xi: float, eta: float) -> np.ndarray:
        m, d = self.n_enrichment, self.dofs_per_node
        B = np.zeros((6 + 4 * m, self.n_dof))
        B[:6] = self._expand_standard(self._standard_rows(xi, eta)[:6])
        if m:
            dNdx = self._point(xi, eta)["dNdx"]
            P = self._enrichment_projection(xi, eta)
            for j in range(m):
                for i in range(self.N_NODES):
                    cols = slice(d * i + 6 + 2 * j, d * i + 8 + 2 * j)
                    B[6 + 4 * j, cols] = dNdx[0, i] * P[i, 0]
                    B[7 + 4 * j, cols] = dNdx[1, i] * P[i, 0]
                    B[8 + 4 * j, cols] = dNdx[0, i] * P[i, 1]
                    B[9 + 4 * j, cols] = dNdx[1, i] * P[i, 1]
        return B

    def _gamma0_operator(self, xi: float, eta: float) -> np.ndarray:
        return self._standard_rows(xi, eta)[6:8]

    def shear_operator(self, xi: float, eta: float) -> np.ndarray:
        m, d = self.n_enrichment, self.dofs_per_node
        B = np.zeros((2 + 2 * m, self.n_dof))
        B[:2] = self._expand_standard(self._gamma0_operator(xi, eta))
        if m:
            N = self._point(xi, eta)["N"]
            P = self._enrichment_projection(xi, eta)
            for j in range(m):
                for i in range(self.N_NODES):
                    cols = slice(d * i + 6 + 2 * j, d * i + 8 + 2 * j)
                    B[2 + 2 * j, cols] = N[i] * P[i, 0]
                    B[3 + 2 * j, cols] = N[i] * P[i, 1]
        return B

    def drilling_B(self, xi: float, eta: float) -> np.ndarray:
        return self._expand_standard(self._standard_rows(xi, eta)[8:9])[0]

    def membrane_rule(self):
        """Points for the membrane-membrane stiffness (reduced to avoid membrane locking)."""
        return self.stiffness_rule()

    def local_stiffness_matrix(self) -> np.ndarray:
        if self._K_local is not None:
            return self._K_local
        self._keep_rows = True
        try:
            return self._form_stiffness()
        finally:
            self._keep_rows = False
            for point in self._points.values():
                point.pop("rows", None)  # not worth its memory once the stiffness is stored

    def _form_stiffness(self) -> np.ndarray:
        K = super().local_stiffness_matrix().copy()
        full, reduced = self.stiffness_rule(), self.membrane_rule()
        if reduced != full:
            # The section energy splits into two non-negative parts,
            #   e^T C e = m^T A m + r^T (C_rr - C_rm A^-1 C_mr) r,   m = e_m + A^-1 C_mr r,
            # with e_m the membrane strains and r the rest (curvatures, enrichment). Only
            # the first part moves to the reduced rule. Swapping the bare membrane term
            # instead leaves the membrane-bending coupling of offset or unsymmetric
            # laminates on the full rule, and the element stiffness can turn indefinite.
            C = self.section.C_ee
            A = C[:3, :3]
            G = np.linalg.solve(A, C[:3, 3:])
            for rule, sign in ((full, -1.0), (reduced, 1.0)):
                for xi, eta, w in rule:
                    B_e = self.in_plane_operator(xi, eta)
                    B_m = B_e[:3] + G @ B_e[3:]
                    K += sign * (B_m.T @ A @ B_m) * (w * self._point(xi, eta)["detJ"])
        self._K_local = 0.5 * (K + K.T)
        return self._K_local

    # ------------------------------------------------------------------- loads
    def hygrothermal_load_vector(self, state) -> np.ndarray:
        """Environmental load F_ht = int B_e^T N_ht,gen dA, split as the stiffness is.

        The membrane part moves to the membrane rule exactly as in
        ``local_stiffness_matrix`` (there A m = N_m, the membrane resultants of the
        free state), so a free hygrothermal state of a curved surface is strain-free on
        every element: K u_free = F_ht.
        """
        F = super().hygrothermal_load_vector(state)
        full, reduced = self.stiffness_rule(), self.membrane_rule()
        if state.is_null or reduced == full:
            return F
        N_gen = self.generalized_hygrothermal(state)
        C = self.section.C_ee
        G = np.linalg.solve(C[:3, :3], C[:3, 3:])
        for rule, sign in ((full, -1.0), (reduced, 1.0)):
            for xi, eta, w in rule:
                B_e = self.in_plane_operator(xi, eta)
                B_m = B_e[:3] + G @ B_e[3:]
                F += sign * (B_m.T @ N_gen[:3]) * (w * self._point(xi, eta)["detJ"])
        return F

    def pressure_load_vector(self, pressure) -> np.ndarray:
        F = np.zeros(self.n_dof)
        if not callable(pressure) and pressure == 0.0:
            return F
        d = self.dofs_per_node
        for xi, eta, w in self.load_rule():
            p_ = self._point(xi, eta)
            xyz = p_["N"] @ self.coordinates
            p = float(pressure(xyz)) if callable(pressure) else float(pressure)
            f = p * p_["frame"][2] * p_["detJ"] * w
            for i in range(self.N_NODES):
                F[d * i : d * i + 3] += p_["N"][i] * f
        return F

    def body_load_vector(self, acceleration) -> np.ndarray:
        a = np.asarray(acceleration, dtype=float)
        f, moment = self._laminate.areal_density() * a, self._density_first_moment()
        F = np.zeros(self.n_dof)
        d = self.dofs_per_node
        for xi, eta, w in self.load_rule():
            p_ = self._point(xi, eta)
            m = moment * cross3(p_["frame"][2], a)
            dA = p_["detJ"] * w
            for i in range(self.N_NODES):
                F[d * i : d * i + 3] += p_["N"][i] * f * dA
                F[d * i + 3 : d * i + 6] += p_["N"][i] * m * dA
        return F

    def quality(self) -> Dict[str, float]:
        q = super().quality()
        q["curvature_ratio"] = self.curvature_deviation / max(self.characteristic_length, 1e-300)
        return q


class CurvedQuad8ShellElement(CurvedShellElement):
    """8-node curved serendipity shell (S8R node order: corners, then mid-sides)."""

    TOPOLOGY = "quad8_curved"
    N_NODES = 8
    N_CORNERS = 4
    NATURAL_NODES = _Q8_NODES
    NATURAL_CENTROID = (0.0, 0.0)
    EDGES = ((0, 4, 1), (1, 5, 2), (2, 6, 3), (3, 7, 0))

    def __init__(self, *args, integration: str = "selective", **kwargs):
        if integration not in ("selective", "reduced", "full"):
            raise ValueError("integration must be 'selective', 'reduced' or 'full'")
        self.integration = integration
        super().__init__(*args, **kwargs)

    def _options(self) -> dict:
        return {**super()._options(), "integration": self.integration}

    def shape_functions(self, xi, eta):
        N = np.zeros(8)
        dN = np.zeros((2, 8))
        for i, (a, b) in enumerate(_Q8_NODES):
            if i < 4:
                N[i] = 0.25 * (1 + a * xi) * (1 + b * eta) * (a * xi + b * eta - 1)
                dN[0, i] = 0.25 * a * (1 + b * eta) * (2 * a * xi + b * eta)
                dN[1, i] = 0.25 * b * (1 + a * xi) * (a * xi + 2 * b * eta)
            elif a == 0.0:
                N[i] = 0.5 * (1 - xi * xi) * (1 + b * eta)
                dN[0, i] = -xi * (1 + b * eta)
                dN[1, i] = 0.5 * b * (1 - xi * xi)
            else:
                N[i] = 0.5 * (1 + a * xi) * (1 - eta * eta)
                dN[0, i] = 0.5 * a * (1 - eta * eta)
                dN[1, i] = -eta * (1 + a * xi)
        return N, dN

    def stiffness_rule(self):
        return _tensor_rule(2 if self.integration == "reduced" else 3)

    def membrane_rule(self):
        return _tensor_rule(3 if self.integration == "full" else 2)

    def shear_rule(self):
        return _tensor_rule(2)

    def load_rule(self):
        return _tensor_rule(3)

    def recovery_rule(self):
        return _tensor_rule(2)

    def recovery_basis(self, xi, eta):
        return np.array([1.0, xi, eta, xi * eta])


class CurvedQuad4ShellElement(CurvedShellElement):
    """4-node degenerated shell with MITC4 shear (Dvorkin and Bathe 1984): ``"quad4_curved"``.

    Bilinear geometry, a director at each node, global rotations and the drilling
    penalty of the curved elements, the covariant transverse shear strains tied at
    the edge midpoints (MITC4), and the Wilson/Taylor incompatible membrane modes of
    the flat Quad4 (``membrane="incompatible"``, the default), the bilinear membrane
    (``"standard"``) or the MITC4+ assumed membrane (``"mitc4+"``, see
    ``MITC4PlusShellElement``). 2 x 2 Gauss points.

    The curvature comes from the directors, not from the bilinear geometry (whose
    elements are flat on a cylinder). Pass ``directors`` (4 x 3, the unit normals
    of the true surface at the nodes, shared with the neighbouring elements); the
    structured mesh builders do so from their exact geometry. Without them each
    node takes the normal of the element's own bilinear surface, and the element
    is a warped MITC4 facet.

    Reference: E. N. Dvorkin and K.-J. Bathe, "A continuum mechanics based
    four-node shell element for general nonlinear analysis", Eng. Comput. 1 (1984) 77-88.
    """

    TOPOLOGY = "quad4_curved"
    N_NODES = 4
    N_CORNERS = 4
    NATURAL_NODES = np.array([[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]])
    NATURAL_CENTROID = (0.0, 0.0)
    EDGES = ((0, 1), (1, 2), (2, 3), (3, 0))

    MEMBRANES = ("incompatible", "standard", "mitc4+")

    def __init__(self, *args, directors: Optional[np.ndarray] = None, membrane: str = "incompatible", **kwargs):
        if membrane not in self.MEMBRANES:
            raise ValueError(f"membrane must be one of {', '.join(repr(m) for m in self.MEMBRANES)}")
        self.membrane = membrane
        if directors is not None:
            directors = np.asarray(directors, dtype=float).reshape(4, 3)
            directors = directors / np.linalg.norm(directors, axis=1, keepdims=True)
        self._given_directors = directors
        super().__init__(*args, **kwargs)

    def _options(self) -> dict:
        return {**super()._options(), "membrane": self.membrane, "directors": self._given_directors}

    def shape_functions(self, xi, eta):
        return _bilinear(xi, eta)

    def stiffness_rule(self):
        return _tensor_rule(2)

    def shear_rule(self):
        return _tensor_rule(2)

    def load_rule(self):
        return _tensor_rule(2)

    def recovery_rule(self):
        return _tensor_rule(2)

    def recovery_basis(self, xi, eta):
        return np.array([1.0, xi, eta, xi * eta])

    def _covariant_rows(self, xi: float, eta: float) -> np.ndarray:
        """Displacement-based covariant shear rows [e_xi; e_eta] (2 x 24) at (xi, eta)."""
        rows = self._standard_rows(xi, eta)[6:8]  # [gamma_yz; gamma_xz] in the point frame
        return self._point(xi, eta)["J"] @ rows[[1, 0]]

    def _gamma0_operator(self, xi, eta):
        """MITC4: e_xi tied at the midpoints of eta = -1, 1 and e_eta at xi = -1, 1."""
        g_xi = 0.5 * (1.0 - eta) * self._covariant_rows(0.0, -1.0)[0] + 0.5 * (1.0 + eta) * self._covariant_rows(0.0, 1.0)[0]
        g_eta = 0.5 * (1.0 - xi) * self._covariant_rows(-1.0, 0.0)[1] + 0.5 * (1.0 + xi) * self._covariant_rows(1.0, 0.0)[1]
        cartesian = np.linalg.solve(self._point(xi, eta)["J"], np.vstack([g_xi, g_eta]))  # [gamma_xz; gamma_yz]
        return cartesian[[1, 0]]

    def _incompatible_operator(self, xi, eta):
        return Quad4ShellElement._incompatible_operator(self, xi, eta)

    # ------------------------------------------------------- MITC4+ membrane
    # Tying points A (0, 1), B (0, -1) for e_rr, C (1, 0), D (-1, 0) for e_ss and E (0, 0)
    # for e_rs, as Ko, Lee and Bathe (2017) number them.
    _MITC4P_POINTS = ((0.0, 1.0), (0.0, -1.0), (1.0, 0.0), (-1.0, 0.0), (0.0, 0.0))

    def _covariant_membrane_rows(self, xi: float, eta: float) -> np.ndarray:
        """Displacement-based covariant membrane rows [e_rr; e_ss; e_rs] (3 x 24) at (xi, eta)."""
        p = self._point(xi, eta)
        rows = self._standard_rows(xi, eta)[:3]  # [e_xx, e_yy, 2 e_xy] in the point frame
        J = p["J"]  # J[r, c] = a_r . e_c

        def cov(u: int, v: int) -> np.ndarray:
            gu, gv = J[u], J[v]
            return gu[0] * gv[0] * rows[0] + gu[1] * gv[1] * rows[1] + 0.5 * (gu[0] * gv[1] + gu[1] * gv[0]) * rows[2]

        return np.vstack([cov(0, 0), cov(1, 1), cov(0, 1)])

    def _mitc4p_coefficients(self) -> Tuple[float, float, float, float, float]:
        """a_A ... a_E of Ko, Lee and Bathe (2017), Eq. 24, from the element's distortion vectors."""
        cached = getattr(self, "_mitc4p_a", None)
        if cached is not None:
            return cached
        X = self.coordinates
        r, s = self.NATURAL_NODES[:, 0], self.NATURAL_NODES[:, 1]
        x_r, x_s, x_d = (0.25 * r) @ X, (0.25 * s) @ X, (0.25 * r * s) @ X
        M = np.linalg.inv(np.array([[x_r @ x_r, x_r @ x_s], [x_s @ x_r, x_s @ x_s]]))
        m_r, m_s = M[0, 0] * x_r + M[0, 1] * x_s, M[1, 0] * x_r + M[1, 1] * x_s
        c_r, c_s = float(x_d @ m_r), float(x_d @ m_s)
        d = c_r * c_r + c_s * c_s - 1.0
        a = (c_r * (c_r - 1) / (2 * d), c_r * (c_r + 1) / (2 * d), c_s * (c_s - 1) / (2 * d),
             c_s * (c_s + 1) / (2 * d), 2 * c_r * c_s / d)
        self._mitc4p_a = a
        return a

    def _mitc4p_membrane_rows(self, xi: float, eta: float) -> np.ndarray:
        """MITC4+ assumed membrane rows [e_xx, e_yy, 2 e_xy] (Ko, Lee and Bathe 2017, Eq. 27) at (xi, eta)."""
        aA, aB, aC, aD, aE = self._mitc4p_coefficients()
        tied = [self._covariant_membrane_rows(r, s) for r, s in self._MITC4P_POINTS]
        eA, eB, eC, eD, eE = tied[0][0], tied[1][0], tied[2][1], tied[3][1], tied[4][2]
        r, s = xi, eta
        e_rr = (0.5 * (1 - 2 * aA + s + 2 * aA * s * s) * eA + 0.5 * (1 - 2 * aB - s + 2 * aB * s * s) * eB
                + (s * s - 1) * (aC * eC + aD * eD + aE * eE))
        e_ss = ((r * r - 1) * (aA * eA + aB * eB + aE * eE) + 0.5 * (1 - 2 * aC + r + 2 * aC * r * r) * eC
                + 0.5 * (1 - 2 * aD - r + 2 * aD * r * r) * eD)
        e_rs = (0.25 * (r + 4 * aA * r * s) * eA + 0.25 * (-r + 4 * aB * r * s) * eB
                + 0.25 * (s + 4 * aC * r * s) * eC + 0.25 * (-s + 4 * aD * r * s) * eD + (1 + aE * r * s) * eE)
        # covariant tensor E_cov = J E J^T, so E = J^-1 E_cov J^-T in the point frame
        P = np.linalg.inv(self._point(xi, eta)["J"])  # P[c, r]
        return np.vstack([
            P[0, 0] ** 2 * e_rr + 2 * P[0, 0] * P[0, 1] * e_rs + P[0, 1] ** 2 * e_ss,
            P[1, 0] ** 2 * e_rr + 2 * P[1, 0] * P[1, 1] * e_rs + P[1, 1] ** 2 * e_ss,
            2 * (P[0, 0] * P[1, 0] * e_rr + (P[0, 0] * P[1, 1] + P[0, 1] * P[1, 0]) * e_rs + P[0, 1] * P[1, 1] * e_ss),
        ])

    def in_plane_operator(self, xi: float, eta: float) -> np.ndarray:
        B = super().in_plane_operator(xi, eta)
        if self.membrane == "mitc4+":
            B[:3] = self._expand_standard(self._mitc4p_membrane_rows(xi, eta))
        return B


class MITC4PlusShellElement(CurvedQuad4ShellElement):
    """The MITC4+ shell (Ko, Lee and Bathe 2017): ``"quad4_mitc4p"``.

    ``quad4_curved`` with ``membrane="mitc4+"``: the MITC4 transverse shear and the
    MITC4+ assumed membrane strains, the covariant e_rr tied at (0, +-1), e_ss at
    (+-1, 0) and e_rs at the centre and interpolated with the element's distortion
    coefficients, which removes membrane locking of curved and distorted elements. On a
    flat element it reduces to the bilinear membrane and equals OpenSG's MITC4+ ([V10]).
    Directors as ``quad4_curved``.

    Reference: Y. Ko, P.-S. Lee and K.-J. Bathe, "A new MITC4+ shell element",
    Computers & Structures 182 (2017) 404-418.
    """

    TOPOLOGY = "quad4_mitc4p"

    def __init__(self, *args, directors: Optional[np.ndarray] = None, membrane: str = "mitc4+", **kwargs):
        super().__init__(*args, directors=directors, membrane=membrane, **kwargs)


class Tri6ShellElement(CurvedShellElement):
    """6-node curved triangle (Gmsh / CalculiX S6 node order: corners, then mid-sides 12, 23, 31).

    MITC6-type assumed strains for both transverse shear and membrane. The shear is
    the rotated Raviart-Thomas field below. The membrane (``membrane="mitc"``, the
    default) interpolates the covariant strains along the three edge directions,
    e_rr, e_ss and e_qq (q along edge 2-3), each linearly over the element, tied to
    its displacement-based value at the two Gauss points of its own edge and to its
    element mean. e_rs follows from e_qq = e_rr - 2 e_rs + e_ss. The tying treats
    the three edges alike, keeps the six rigid-body modes, passes the membrane patch
    test on straight-sided elements (with curved in-plane edges a constant strain is
    reproduced only approximately), and removes the membrane locking of the quadratic
    triangle on thin curved shells. ``membrane="standard"`` gives the displacement-based membrane on the
    3-point rule (the earlier Tri6), which locks at large R/t. ``tying="none"`` drops
    both tyings and integrates every term on the 6-point rule: the untied Tri6 of
    OpenSG, equal to it on a flat element ([V10]); it locks on thin shells.
    """

    TOPOLOGY = "tri6"
    N_NODES = 6
    N_CORNERS = 3
    NATURAL_NODES = _TRI6_NODES
    NATURAL_CENTROID = (1.0 / 3.0, 1.0 / 3.0)
    EDGES = ((0, 3, 1), (1, 4, 2), (2, 5, 0))

    def __init__(self, *args, membrane: str = "mitc", tying: str = "mitc", **kwargs):
        if membrane not in ("mitc", "standard"):
            raise ValueError("membrane must be 'mitc' or 'standard'")
        if tying not in ("mitc", "none"):
            raise ValueError("tying must be 'mitc' or 'none'")
        self.tying = tying
        self.membrane = "standard" if tying == "none" else membrane
        super().__init__(*args, **kwargs)

    def _options(self) -> dict:
        return {**super()._options(), "membrane": self.membrane, "tying": self.tying}

    def shape_functions(self, xi, eta):
        r, s = xi, eta
        t = 1.0 - r - s
        N = np.array([t * (2 * t - 1), r * (2 * r - 1), s * (2 * s - 1), 4 * r * t, 4 * r * s, 4 * s * t])
        dN = np.array(
            [
                [-(4 * t - 1), 4 * r - 1, 0.0, 4 * (t - r), 4 * s, -4 * s],
                [-(4 * t - 1), 0.0, 4 * s - 1, -4 * r, 4 * r, 4 * (t - s)],
            ]
        )
        return N, dN

    def stiffness_rule(self):
        return self.load_rule()

    def shear_rule(self):
        return self.stiffness_rule() if self.tying == "none" else list(_TRI3_POINT)

    def membrane_rule(self):
        # the tied membrane field is already reduced; the standard one uses the 3-point rule
        if self.tying == "none" or self.membrane == "mitc":
            return self.stiffness_rule()
        return list(_TRI3_POINT)

    def recovery_rule(self):
        return list(_TRI3_POINT)

    def load_rule(self):
        # 6-point (degree 4) rule for consistent pressure and body loads
        a, b = 0.445948490915965, 0.091576213509771
        wa, wb = 0.223381589678011 / 2, 0.109951743655322 / 2
        return [(a, a, wa), (1 - 2 * a, a, wa), (a, 1 - 2 * a, wa), (b, b, wb), (1 - 2 * b, b, wb), (b, 1 - 2 * b, wb)]

    def recovery_basis(self, xi, eta):
        return np.array([1.0, xi, eta])

    # MITC6-type assumed transverse shear (rotated Raviart-Thomas space of degree 1)
    _G = 0.5 / np.sqrt(3.0)
    _EDGE_POINTS = (0.5 - _G, 0.5 + _G)

    @staticmethod
    def _rt1(r: float, s: float) -> Tuple[np.ndarray, np.ndarray]:
        """Basis of the assumed covariant shear: e_r = phi_r . c, e_s = phi_s . c."""
        q = (s * r, s * s)
        phi_r = np.array([1.0, r, s, 0.0, 0.0, 0.0, q[0], q[1]])
        phi_s = np.array([0.0, 0.0, 0.0, 1.0, r, s, -r * r, -r * s])
        return phi_r, phi_s

    def _covariant_rows(self, r: float, s: float) -> np.ndarray:
        """Displacement-based covariant shear rows [e_r; e_s] (2 x 6n) at (r, s)."""
        rows = self._standard_rows(r, s)[6:8]  # [gamma_yz; gamma_xz] in the point frame
        J = self._point(r, s)["J"]
        return J @ rows[[1, 0]]

    def _mitc_coefficients(self) -> np.ndarray:
        cached = getattr(self, "_mitc_coeff", None)
        if cached is not None:
            return cached
        A, R = [], []
        for t in self._EDGE_POINTS:
            pr, ps = self._rt1(t, 0.0)  # edge 1-2: tangential e_r
            A.append(pr)
            R.append(self._covariant_rows(t, 0.0)[0])
            pr, ps = self._rt1(0.0, t)  # edge 3-1: tangential e_s
            A.append(ps)
            R.append(self._covariant_rows(0.0, t)[1])
            pr, ps = self._rt1(1.0 - t, t)  # edge 2-3: tangential e_s - e_r
            A.append(ps - pr)
            rows = self._covariant_rows(1.0 - t, t)
            R.append(rows[1] - rows[0])
        mean_r, mean_s = np.zeros(8), np.zeros(8)
        raw_r, raw_s = np.zeros(6 * self.N_NODES), np.zeros(6 * self.N_NODES)
        for r, s, w in self.load_rule():
            pr, ps = self._rt1(r, s)
            rows = self._covariant_rows(r, s)
            mean_r += pr * w
            mean_s += ps * w
            raw_r += rows[0] * w
            raw_s += rows[1] * w
        A += [mean_r, mean_s]
        R += [raw_r, raw_s]
        self._mitc_coeff = np.linalg.solve(np.array(A), np.array(R))
        return self._mitc_coeff

    def _gamma0_operator(self, xi, eta):
        """MITC6-type transverse shear: covariant strains tied to their tangential values
        at two points per edge and to their element means (a rotated Raviart-Thomas
        field of degree 1), which removes shear locking of the quadratic triangle."""
        if self.tying == "none":
            return self._standard_rows(xi, eta)[6:8]
        c = self._mitc_coefficients()
        pr, ps = self._rt1(xi, eta)
        covariant = np.vstack([pr @ c, ps @ c])
        cartesian = np.linalg.solve(self._point(xi, eta)["J"], covariant)  # [gamma_xz; gamma_yz]
        return cartesian[[1, 0]]


    # MITC6-type membrane: covariant e_rr, e_ss, e_qq, each linear, tied on its own edge
    _MEMBRANE_EDGES = (
        ((_EDGE_POINTS[0], 0.0), (_EDGE_POINTS[1], 0.0)),  # e_rr on edge 1-2 (s = 0)
        ((0.0, _EDGE_POINTS[0]), (0.0, _EDGE_POINTS[1])),  # e_ss on edge 3-1 (r = 0)
        ((_EDGE_POINTS[1], _EDGE_POINTS[0]), (_EDGE_POINTS[0], _EDGE_POINTS[1])),  # e_qq on edge 2-3
    )

    @staticmethod
    def _to_covariant(J: np.ndarray) -> np.ndarray:
        """T (3 x 3) with [e_rr, e_ss, e_rs] = T [eps_x, eps_y, gamma_xy] for base vectors J."""

        def row(a: int, b: int) -> list:
            return [J[a, 0] * J[b, 0], J[a, 1] * J[b, 1], 0.5 * (J[a, 0] * J[b, 1] + J[a, 1] * J[b, 0])]

        return np.array([row(0, 0), row(1, 1), row(0, 1)])

    def _edge_membrane_rows(self, r: float, s: float) -> np.ndarray:
        """Displacement-based [e_rr, e_ss, e_qq] rows (3 x 6n) at (r, s)."""
        e = self._to_covariant(self._point(r, s)["J"]) @ self._standard_rows(r, s)[:3]
        return np.vstack([e[0], e[1], e[0] - 2.0 * e[2] + e[1]])

    def _membrane_coefficients(self) -> np.ndarray:
        """(3, 3, 6n): for e_rr, e_ss, e_qq, the coefficients of 1, r and s."""
        cached = getattr(self, "_membrane_coeff", None)
        if cached is not None:
            return cached
        mean_phi = np.zeros(3)
        mean_rows = np.zeros((3, 6 * self.N_NODES))
        for r, s, w in self.load_rule():  # degree 4: exact for the mean of the strain rows on flat elements
            mean_phi += np.array([1.0, r, s]) * w
            mean_rows += self._edge_membrane_rows(r, s) * w
        coeff = []
        for k, points in enumerate(self._MEMBRANE_EDGES):
            A = [np.array([1.0, r, s]) for r, s in points] + [mean_phi]
            R = [self._edge_membrane_rows(r, s)[k] for r, s in points] + [mean_rows[k]]
            coeff.append(np.linalg.solve(np.array(A), np.array(R)))
        self._membrane_coeff = np.array(coeff)
        return self._membrane_coeff

    def _membrane_rows(self, xi: float, eta: float) -> np.ndarray:
        """Assumed membrane rows [eps_x, eps_y, gamma_xy] (3 x 6n) in the point frame."""
        e_rr, e_ss, e_qq = np.einsum("j,kjn->kn", np.array([1.0, xi, eta]), self._membrane_coefficients())
        covariant = np.vstack([e_rr, e_ss, 0.5 * (e_rr + e_ss - e_qq)])
        return np.linalg.solve(self._to_covariant(self._point(xi, eta)["J"]), covariant)

    def in_plane_operator(self, xi, eta):
        B = super().in_plane_operator(xi, eta)
        if self.membrane == "mitc":
            B[:3] = self._expand_standard(self._membrane_rows(xi, eta))
        return B


_A9, _B9 = 1.0 / np.sqrt(3.0), np.sqrt(0.6)


def _mitc9_shear_basis(r: float, s: float) -> Tuple[np.ndarray, np.ndarray]:
    """Assumed covariant shear of MITC9: e_r on 1, r, s, rs, s^2, rs^2 and e_s on 1, s, r, rs, r^2, r^2 s."""
    z = np.zeros(6)
    m_r = np.array([1.0, r, s, r * s, s * s, r * s * s])
    m_s = np.array([1.0, s, r, r * s, r * r, r * r * s])
    return np.concatenate([m_r, z]), np.concatenate([z, m_s])


#: MITC9 shear tying (Bucalem and Bathe 1993): e_r at r = +-1/sqrt3, s = -1, 0, 1; e_s at s = +-1/sqrt3, r = -1, 0, 1.
_MITC9_SHEAR_TIES = [(r, t, 0) for r in (-_A9, _A9) for t in (-1.0, 0.0, 1.0)] + \
                    [(t, s, 1) for s in (-_A9, _A9) for t in (-1.0, 0.0, 1.0)]
_MITC9_SHEAR_INV = np.linalg.inv(np.array([_mitc9_shear_basis(r, s)[k] for r, s, k in _MITC9_SHEAR_TIES]))


def _basis_rr(r, s):
    return np.array([1.0, r, s, r * s, s * s, r * s * s])


def _basis_ss(r, s):
    return np.array([1.0, s, r, r * s, r * r, r * r * s])


def _basis_rs(r, s):
    return np.array([1.0, r, s, r * s])


#: MITC9 in-plane tying (Chapelle and Bathe 2011, Fig. 8.9), used for membrane strains and curvatures alike.
_MITC9_PLANE = tuple(
    (comp, pts, f, np.linalg.inv(np.array([f(r, s) for r, s in pts])))
    for comp, f, pts in (
        ("rr", _basis_rr, [(r, s) for r in (-_A9, _A9) for s in (-_B9, 0.0, _B9)]),
        ("ss", _basis_ss, [(r, s) for s in (-_A9, _A9) for r in (-_B9, 0.0, _B9)]),
        ("rs", _basis_rs, [(r, s) for r in (-_A9, _A9) for s in (-_A9, _A9)]),
    )
)


class _MITC9Mixin:
    """MITC9 tying (Bucalem and Bathe 1993) of the transverse shear, membrane strains and curvatures.

    The covariant shear is interpolated on 12 coefficients tied at 12 points, the
    covariant in-plane strains e_rr, e_ss (6 points each) and e_rs (4 points) on the
    fields of ``_MITC9_PLANE``, for the membrane rows and the curvature rows alike; all
    from the displacement-based strains of the curved shell at the tying points. 3 x 3
    Gauss points for every term.
    """

    if TYPE_CHECKING:  # provided by CurvedShellElement
        _point: Callable[[float, float], dict]
        _standard_rows: Callable[[float, float], np.ndarray]

    def stiffness_rule(self):
        return _tensor_rule(3)

    def membrane_rule(self):
        return _tensor_rule(3)

    def shear_rule(self):
        return _tensor_rule(3)

    def load_rule(self):
        return _tensor_rule(3)

    def recovery_rule(self):
        return _tensor_rule(2)

    def recovery_basis(self, xi, eta):
        return np.array([1.0, xi, eta, xi * eta])

    def _mitc9_shear_coefficients(self) -> np.ndarray:
        cached = getattr(self, "_mitc9_shear", None)
        if cached is None:
            rows = []
            for r, s, k in _MITC9_SHEAR_TIES:
                g = self._standard_rows(r, s)[6:8]  # [gamma_yz; gamma_xz]
                rows.append((self._point(r, s)["J"] @ g[[1, 0]])[k])  # a_r . gamma or a_s . gamma
            cached = _MITC9_SHEAR_INV @ np.array(rows)
            self._mitc9_shear = cached
        return cached

    def _gamma0_operator(self, xi, eta):
        c = self._mitc9_shear_coefficients()
        f_r, f_s = _mitc9_shear_basis(xi, eta)
        cartesian = np.linalg.solve(self._point(xi, eta)["J"], np.vstack([f_r @ c, f_s @ c]))  # [xz; yz]
        return cartesian[[1, 0]]

    def _mitc9_plane_coefficients(self) -> list:
        cached = getattr(self, "_mitc9_plane", None)
        if cached is None:
            cached = []
            for first in (0, 3):  # membrane rows, then curvature rows
                parts = {}
                for comp, pts, f, inv in _MITC9_PLANE:
                    u, v = {"rr": (0, 0), "ss": (1, 1), "rs": (0, 1)}[comp]
                    measured = []
                    for r, s in pts:
                        rows = self._standard_rows(r, s)[first:first + 3]
                        J = self._point(r, s)["J"]
                        gu, gv = J[u], J[v]
                        measured.append(gu[0] * gv[0] * rows[0] + gu[1] * gv[1] * rows[1]
                                        + 0.5 * (gu[0] * gv[1] + gu[1] * gv[0]) * rows[2])
                    parts[comp] = (f, inv @ np.array(measured))
                cached.append(parts)
            self._mitc9_plane = cached
        return cached

    def _mitc9_plane_rows(self, xi: float, eta: float) -> np.ndarray:
        """Tied in-plane rows (6 x 6n): [e_xx, e_yy, 2 e_xy, k_xx, k_yy, 2 k_xy] in the point frame."""
        P = np.linalg.inv(self._point(xi, eta)["J"])  # P[c, r]
        out = []
        for parts in self._mitc9_plane_coefficients():
            e = {comp: f(xi, eta) @ coeff for comp, (f, coeff) in parts.items()}
            e_rr, e_ss, e_rs = e["rr"], e["ss"], e["rs"]
            out += [
                P[0, 0] ** 2 * e_rr + 2 * P[0, 0] * P[0, 1] * e_rs + P[0, 1] ** 2 * e_ss,
                P[1, 0] ** 2 * e_rr + 2 * P[1, 0] * P[1, 1] * e_rs + P[1, 1] ** 2 * e_ss,
                2 * (P[0, 0] * P[1, 0] * e_rr + (P[0, 0] * P[1, 1] + P[0, 1] * P[1, 0]) * e_rs
                     + P[0, 1] * P[1, 1] * e_ss),
            ]
        return np.array(out)

    def in_plane_operator(self, xi: float, eta: float) -> np.ndarray:
        B = super().in_plane_operator(xi, eta)  # type: ignore[misc]
        B[:6] = self._expand_standard(self._mitc9_plane_rows(xi, eta))  # type: ignore[attr-defined]
        return B


class MITC9Quad8ShellElement(_MITC9Mixin, CurvedQuad8ShellElement):
    """The MITC9 tying on the 8-node curved serendipity quad: ``"quad8_mitc9"``.

    The tying of ``_MITC9Mixin`` (Bucalem and Bathe 1993) on ``quad8_curved``'s
    geometry and directors, 3 x 3 Gauss points throughout. On a flat element it equals
    OpenSG's 8-node MITC9 to round-off ([V10]).
    """

    TOPOLOGY = "quad8_mitc9"

    def __init__(self, *args, **kwargs):
        kwargs.pop("integration", None)
        super().__init__(*args, integration="full", **kwargs)


_Q9_NODES = np.vstack([_Q8_NODES, [[0.0, 0.0]]])


class MITC9ShellElement(_MITC9Mixin, CurvedShellElement):
    """The MITC9 shell (Bucalem and Bathe 1993): 9-node curved Lagrange quad, ``"quad9_mitc9"``.

    Node order: corners counter-clockwise, mid-sides 12, 23, 34, 41, then the centre
    (Gmsh's 9-node quad). Directors from the element's own biquadratic surface. On a
    flat element it equals OpenSG's MITC9 to round-off ([V10]).

    Reference: M. L. Bucalem and K.-J. Bathe, "Higher-order MITC general shell
    elements", Int. J. Numer. Meth. Engng 36 (1993) 3729-3754.
    """

    TOPOLOGY = "quad9_mitc9"
    N_NODES = 9
    N_CORNERS = 4
    NATURAL_NODES = _Q9_NODES
    NATURAL_CENTROID = (0.0, 0.0)
    EDGES = ((0, 4, 1), (1, 5, 2), (2, 6, 3), (3, 7, 0))

    @staticmethod
    def _lagrange(x: float) -> Tuple[np.ndarray, np.ndarray]:
        """Quadratic Lagrange values and derivatives at the points -1, 0, 1."""
        return (np.array([0.5 * x * (x - 1.0), 1.0 - x * x, 0.5 * x * (x + 1.0)]),
                np.array([x - 0.5, -2.0 * x, x + 0.5]))

    def shape_functions(self, xi, eta):
        lr, dr = self._lagrange(xi)
        ls, ds = self._lagrange(eta)
        N, dN = np.zeros(9), np.zeros((2, 9))
        for i, (a, b) in enumerate(_Q9_NODES):
            ia, ib = int(a) + 1, int(b) + 1
            N[i] = lr[ia] * ls[ib]
            dN[0, i] = dr[ia] * ls[ib]
            dN[1, i] = lr[ia] * ds[ib]
        return N, dN


_T7A, _T7B = (6.0 - np.sqrt(15.0)) / 21.0, (6.0 + np.sqrt(15.0)) / 21.0
_T7WA, _T7WB = (155.0 - np.sqrt(15.0)) / 2400.0, (155.0 + np.sqrt(15.0)) / 2400.0
#: The 7-point triangle rule (degree 5), weights summing to 1/2.
_TRI7 = [(1.0 / 3.0, 1.0 / 3.0, 9.0 / 80.0)] + [
    (r, s, w) for a, w in ((_T7A, _T7WA), (_T7B, _T7WB)) for r, s in ((a, a), (1.0 - 2.0 * a, a), (a, 1.0 - 2.0 * a))
]


class MITC3PlusShellElement(CurvedShellElement):
    """The MITC3+ shell (Lee, Lee and Bathe 2014): ``"tri3_mitc3p"``.

    Linear geometry with a director at each node (curved as ``quad4_curved``: pass
    ``directors``, the unit normals of the true surface at the nodes, or each node
    takes the facet normal), the displacement-based membrane, and the rotations
    enriched with the cubic bubble f4 = 27 r s (1 - r - s) on two rotation amplitudes
    about axes in the tangent plane at the centroid, condensed out element by element.
    The transverse shear of the corner and bubble rotations alike is tied at the
    points A to F of Lee, Lee and Bathe (Table 1, d = 1e-4):

        e_rt = 2/3 (e_rt^B - 1/2 e_st^B) + 1/3 (e_rt^C + e_st^C) + 1/3 c (3 s - 1)
        e_st = 2/3 (e_st^A - 1/2 e_rt^A) + 1/3 (e_rt^C + e_st^C) + 1/3 c (1 - 3 r)
        c    = e_rt^F - e_rt^D - e_st^F + e_st^E

    Every term is integrated on the 7-point rule. On a flat element it equals OpenSG's
    MITC3+ to round-off ([V10]); with directors it carries the curvature terms of
    ``CurvedShellElement``. Classical kinematics only (FSDT, or CLPT for a penalty
    Kirchhoff-Love limit).

    Reference: Y. Lee, P.-S. Lee and K.-J. Bathe, "The MITC3+ shell element and its
    performance", Computers & Structures 138 (2014) 12-23.
    """

    TOPOLOGY = "tri3_mitc3p"
    N_NODES = 3
    N_CORNERS = 3
    NATURAL_NODES = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]])
    NATURAL_CENTROID = (1.0 / 3.0, 1.0 / 3.0)
    EDGES = ((0, 1), (1, 2), (2, 0))
    TYING_OFFSET = 1.0e-4

    def __init__(self, *args, directors: Optional[np.ndarray] = None, **kwargs):
        if directors is not None:
            directors = np.asarray(directors, dtype=float).reshape(3, 3)
            directors = directors / np.linalg.norm(directors, axis=1, keepdims=True)
        self._given_directors = directors
        super().__init__(*args, **kwargs)
        if self.n_enrichment:
            raise ValueError("tri3_mitc3p takes classical kinematics (FSDT or CLPT), not enriched ones")

    def _options(self) -> dict:
        return {**super()._options(), "directors": self._given_directors}

    def shape_functions(self, xi, eta):
        return np.array([1.0 - xi - eta, xi, eta]), np.array([[-1.0, 1.0, 0.0], [-1.0, 0.0, 1.0]])

    def stiffness_rule(self):
        return list(_TRI7)

    def shear_rule(self):
        return list(_TRI7)

    def load_rule(self):
        return list(_TRI3_POINT)

    def recovery_rule(self):
        return list(_TRI3_POINT)

    def recovery_basis(self, xi, eta):
        return np.array([1.0, xi, eta])

    # ------------------------------------------------------------- the bubble
    def _bubble_axes(self) -> np.ndarray:
        """Two unit axes (2 x 3) in the tangent plane at the centroid: the bubble rotation amplitudes."""
        return self._point(*self.NATURAL_CENTROID)["frame"][:2]

    @staticmethod
    def _f4(r: float, s: float) -> Tuple[float, float, float]:
        return 27.0 * r * s * (1.0 - r - s), 27.0 * s * (1.0 - 2.0 * r - s), 27.0 * r * (1.0 - r - 2.0 * s)

    def _bubble_standard_rows(self, xi: float, eta: float) -> np.ndarray:
        """Rows (9 x 2) of the bubble amplitudes, as ``_standard_rows``: bending and shear [yz, xz] only."""
        p = self._point(xi, eta)
        e1, e2, e3 = p["frame"]
        f, fr, fs = self._f4(xi, eta)
        grad = np.linalg.solve(p["J"], np.array([fr, fs]))  # f4,x ; f4,y in the point frame
        d, dd = p["d"], p["dd"]
        B = np.zeros((9, 2))
        for k, axis in enumerate(self._bubble_axes()):
            b = cross3(axis, d)  # beta = f4 (axis x d)
            db = [cross3(axis, dd[0]), cross3(axis, dd[1])]
            B[3, k] = grad[0] * (e1 @ b) + f * (e1 @ db[0])
            B[4, k] = grad[1] * (e2 @ b) + f * (e2 @ db[1])
            B[5, k] = grad[1] * (e1 @ b) + grad[0] * (e2 @ b) + f * (e1 @ db[1] + e2 @ db[0])
            B[6, k] = f * (e2 @ b)
            B[7, k] = f * (e1 @ b)
        return B

    # ------------------------------------------------------- the tied shear
    def _tying_points(self) -> Tuple[Tuple[float, float], ...]:
        d = self.TYING_OFFSET
        third = 1.0 / 3.0
        return ((1 / 6, 2 / 3), (2 / 3, 1 / 6), (1 / 6, 1 / 6), (third + d, third - 2 * d), (third - 2 * d, third + d),
                (third + d, third + d))

    def _covariant(self, rows: np.ndarray, xi: float, eta: float) -> np.ndarray:
        """Covariant shears [e_rt; e_st] (a_r . gamma, a_s . gamma) from rows [gamma_yz; gamma_xz]."""
        return self._point(xi, eta)["J"] @ rows[[1, 0]]

    def _tied_shear(self, which: str, xi: float, eta: float) -> np.ndarray:
        """Tied shear rows [gamma_yz; gamma_xz] at (xi, eta) of the corner DOFs or the bubble amplitudes."""
        rows = self._standard_rows if which == "corner" else self._bubble_standard_rows
        e = [self._covariant(rows(r, s)[6:8], r, s) for r, s in self._tying_points()]
        A, B, C, D, E, F = e
        c = (F[0] - D[0]) - (F[1] - E[1])
        con = (C[0] + C[1]) / 3.0
        e_rt = 2.0 / 3.0 * (B[0] - 0.5 * B[1]) + con + c * (3.0 * eta - 1.0) / 3.0
        e_st = 2.0 / 3.0 * (A[1] - 0.5 * A[0]) + con + c * (1.0 - 3.0 * xi) / 3.0
        cartesian = np.linalg.solve(self._point(xi, eta)["J"], np.vstack([e_rt, e_st]))  # [gamma_xz; gamma_yz]
        return cartesian[[1, 0]]

    def _gamma0_operator(self, xi, eta):
        return self._tied_shear("corner", xi, eta)

    def _bubble_operators(self, xi: float, eta: float) -> Tuple[np.ndarray, np.ndarray]:
        """In-plane (6 x 2) and shear (2 x 2) rows of the bubble amplitudes at (xi, eta)."""
        return self._bubble_standard_rows(xi, eta)[:6], self._tied_shear("bubble", xi, eta)

    def _bubble_blocks(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """The nodal block (the base element's stiffness), K_bu (2 x n_dof) and K_bb (2 x 2)."""
        K = CurvedShellElement.local_stiffness_matrix(self).copy()
        section = self.section
        K_bb, K_bu = np.zeros((2, 2)), np.zeros((2, self.n_dof))
        for xi, eta, w in self.stiffness_rule():
            dA = w * self._point(xi, eta)["detJ"]
            Be, Bs = self._bubble_operators(xi, eta)
            Ue, Us = self.in_plane_operator(xi, eta), self.shear_operator(xi, eta)
            K_bb += (Be.T @ section.C_ee @ Be + Bs.T @ section.C_ss @ Bs) * dA
            K_bu += (Be.T @ section.C_ee @ Ue + Bs.T @ section.C_ss @ Us) * dA
        return K, K_bu, K_bb

    def uncondensed_stiffness_matrix(self) -> np.ndarray:
        """Stiffness before condensation, in the basis of Lee, Lee and Bathe: n_dof nodal DOFs, then two bubble rotations.

        Lee, Lee and Bathe (2014, eq. 7) interpolate the corner rotations with
        f_i = h_i - f4 / 3, so that the bubble amplitudes are the rotations of the
        internal node; this element interpolates them with h_i and condenses the
        bubble out. The two bases span the same field on a flat element and condense
        to the same ``stiffness_matrix()``; this method returns the matrix in the
        paper's basis, whose eigenvalues Lee, Jeon, Lee and Bathe (2015, Table 2)
        print for one element. On a curved element the change of basis keeps the
        tangential part of each corner rotation at the centroid.
        """
        K, K_bu, K_bb = self._bubble_blocks()
        full = np.block([[K, K_bu.T], [K_bu, K_bb]])
        T = np.eye(self.n_dof + 2)
        d = self.dofs_per_node
        for k, axis in enumerate(self._bubble_axes()):  # own amplitude = paper's - 1/3 sum of corner rotations
            for i in range(self.N_NODES):
                T[self.n_dof + k, d * i + 3 : d * i + 6] = -axis / 3.0
        full = T.T @ full @ T
        return 0.5 * (full + full.T)

    def local_stiffness_matrix(self) -> np.ndarray:
        if self._K_local is not None:
            return self._K_local
        K, K_bu, K_bb = self._bubble_blocks()
        self._recovery_map = -np.linalg.solve(K_bb, K_bu)  # bubble amplitudes = R u
        K = K + K_bu.T @ self._recovery_map
        self._K_local = 0.5 * (K + K.T)
        return self._K_local

    def strain_state(self, u_elem: np.ndarray, xi: float, eta: float) -> Tuple[np.ndarray, np.ndarray]:
        e, s = super().strain_state(u_elem, xi, eta)
        self.local_stiffness_matrix()  # builds the recovery map
        q = self._recovery_map @ np.asarray(u_elem, dtype=float)
        Be, Bs = self._bubble_operators(xi, eta)
        return e + Be @ q, s + Bs @ q


__all__ = ["CurvedQuad4ShellElement", "CurvedShellElement", "CurvedQuad8ShellElement", "MITC3PlusShellElement",
           "MITC4PlusShellElement", "MITC9Quad8ShellElement", "MITC9ShellElement", "Tri6ShellElement"]


def _register() -> None:
    from shell_fem.pre_processing.element_library.shell import DEFAULT_ELEMENTS

    if "quad8_curved" not in DEFAULT_ELEMENTS.names():
        DEFAULT_ELEMENTS.register(CurvedQuad8ShellElement)
        DEFAULT_ELEMENTS.register(Tri6ShellElement)
    if "quad4_curved" not in DEFAULT_ELEMENTS.names():
        DEFAULT_ELEMENTS.register(CurvedQuad4ShellElement)
    if "quad4_mitc4p" not in DEFAULT_ELEMENTS.names():
        DEFAULT_ELEMENTS.register(MITC4PlusShellElement)
    if "tri3_mitc3p" not in DEFAULT_ELEMENTS.names():
        DEFAULT_ELEMENTS.register(MITC3PlusShellElement)
    if "quad9_mitc9" not in DEFAULT_ELEMENTS.names():
        DEFAULT_ELEMENTS.register(MITC9Quad8ShellElement)
        DEFAULT_ELEMENTS.register(MITC9ShellElement)


_register()
