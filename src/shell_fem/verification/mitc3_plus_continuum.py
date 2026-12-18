"""MITC3+ as Lee, Lee and Bathe write it: a stand-alone check on ``tri3_mitc3p`` and on published tables.

``tri3_mitc3p`` (:class:`~shell_fem.MITC3PlusShellElement`) is a resultant shell on
shell-fem's curved director base, with six unknowns per node and a drilling penalty.
This module holds a second MITC3+ that shares none of that code: the 3D continuum
mechanics based shell of Lee, Lee and Bathe (2014), with five unknowns per node (u, v,
w and the rotations alpha, beta about the nodal vectors V1 and V2), the corner
rotations on f_i = h_i - f4 / 3 and the internal node's two rotations on the cubic
bubble f4 (their eq. 7 to 9), the transverse shear tied at points A to F with
d = 1e-4, the strains in the convected 3D frame, plane stress, the 7-point rule in
the plane and 2 Gauss points through the thickness, and no shear correction factor
(``shear_correction=1``), which is how the single-element eigenvalues of Lee, Jeon,
Lee and Bathe (2015, Table 2) come out.

It answers SO-001 (D6): the published MITC3+ column of Ko, Lee, Lee and Bathe (2017)
on the pinched cylinder is not reached by this element either, on any mesh pattern
tried, while their plate columns are (:data:`KO2017_PLATE`, on the mesh whose
diagonals alternate row by row).

Only the two problems below are built here, on structured N x N meshes, two triangles
a cell: :func:`continuum_pinched_cylinder` and :func:`continuum_square_plate`.
``diagonals`` sets the split of the cells: ``"uniform"`` (every cell cut from its
first corner to its third, as shell-fem's structured builders cut it), ``"flipped"``
(the other diagonal) or ``"alternate"`` (flipped in the even rows j = 0, 2, ... of cells and uniform in the odd ones).

References: Y. Lee, P.-S. Lee and K.-J. Bathe, Comput. Struct. 138 (2014) 12-23;
Y. Lee, H.-M. Jeon, P.-S. Lee and K.-J. Bathe, Comput. Struct. 153 (2015) 148-164;
Y. Ko, Y. Lee, P.-S. Lee and K.-J. Bathe, Comput. Struct. 193 (2017) 187-206.
"""

from __future__ import annotations

from typing import Callable, Dict, List, Tuple

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

_A, _B = 0.101286507323456, 0.470142064105115
_WA, _WB = 0.125939180544827 / 2.0, 0.132394152788506 / 2.0
#: The 7-point triangle rule (degree 5), weights summing to 1/2.
TRI7: List[Tuple[float, float, float]] = [(1.0 / 3.0, 1.0 / 3.0, 9.0 / 80.0)] + [
    (r, s, w) for a, w in ((_A, _WA), (_B, _WB)) for r, s in ((a, a), (1.0 - 2.0 * a, a), (a, 1.0 - 2.0 * a))
]
_THICKNESS_RULE = ((-1.0 / np.sqrt(3.0), 1.0), (1.0 / np.sqrt(3.0), 1.0))
_D = 1.0e-4
#: Tying points A to F (Lee, Lee and Bathe 2014, Table 1).
TYING_POINTS = ((1 / 6, 2 / 3), (2 / 3, 1 / 6), (1 / 6, 1 / 6), (1 / 3 + _D, 1 / 3 - 2 * _D),
                (1 / 3 - 2 * _D, 1 / 3 + _D), (1 / 3 + _D, 1 / 3 + _D))

#: The eleven non-zero eigenvalues of the 17 x 17 stiffness of one right-angled element with legs 1,
#: a/L = 1e-4, E = 1.7472e7 and nu = 0.3, as Lee, Jeon, Lee and Bathe print them (2015, Table 2).
LEE2015_EIGENVALUES = (6.6685e-07, 7.9621e-07, 2.4921e-06, 8.3107e-06, 1.3599e-05, 1.4128e-05,
                       4.6667e02, 8.3813e02, 1.1760e03, 1.3440e03, 3.0019e03)

#: The plate centre over the reference for MITC3+ on the regular mesh at t/L = 1/100, by support and
#: N, as Ko, Lee, Lee and Bathe print it (2017, Tables 2 and 4).
KO2017_PLATE: Dict[str, Dict[int, float]] = {
    "clamped": {4: 0.9321, 8: 0.9817, 16: 0.9947},
    "simply_supported": {4: 0.9690, 8: 0.9963, 16: 1.002},
}


def nodal_vectors(normal) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """V1, V2, Vn at a node: V1 is the global x axis projected on the tangent plane (y if the normal is near x)."""
    vn = np.asarray(normal, dtype=float) / np.linalg.norm(normal)
    ref = np.array([1.0, 0.0, 0.0]) if abs(vn[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    v1 = ref - (ref @ vn) * vn
    v1 /= np.linalg.norm(v1)
    return v1, np.cross(vn, v1), vn


class ContinuumMITC3Plus:
    """One MITC3+ element as a 3D continuum shell: 15 nodal unknowns plus 2 bubble rotations.

    ``X`` (3 x 3) are the corner positions, ``normals`` (3 x 3) the nodal directors V_n.
    """

    def __init__(self, X, normals, thickness: float, E: float, nu: float, shear_correction: float = 1.0):
        self.X = np.asarray(X, dtype=float)
        self.a = float(thickness)
        self.E, self.nu, self.k = float(E), float(nu), float(shear_correction)
        self.V = [nodal_vectors(v) for v in np.asarray(normals, dtype=float)]
        self.V4 = nodal_vectors(np.mean([v[2] for v in self.V], axis=0))

    @staticmethod
    def _functions(r: float, s: float):
        h = np.array([1.0 - r - s, r, s])
        hr, hs = np.array([-1.0, 1.0, 0.0]), np.array([-1.0, 0.0, 1.0])
        f4, f4r, f4s = 27 * r * s * (1 - r - s), 27 * s * (1 - 2 * r - s), 27 * r * (1 - r - 2 * s)
        return h, hr, hs, f4, f4r, f4s

    def _base(self, r: float, s: float, t: float) -> np.ndarray:
        h, hr, hs, *_ = self._functions(r, s)
        Vn = np.array([v[2] for v in self.V])
        half = 0.5 * self.a
        return np.array([hr @ self.X + t * half * (hr @ Vn), hs @ self.X + t * half * (hs @ Vn), half * (h @ Vn)])

    def _gradients(self, r: float, s: float, t: float):
        """u,r  u,s  u,t as 3 x 17 rows on (u_i, alpha_i, beta_i) and (alpha_4, beta_4)."""
        h, hr, hs, f4, f4r, f4s = self._functions(r, s)
        f, fr, fs = h - f4 / 3.0, hr - f4r / 3.0, hs - f4s / 3.0
        half = 0.5 * self.a
        Ur, Us, Ut = np.zeros((3, 17)), np.zeros((3, 17)), np.zeros((3, 17))
        for i in range(3):
            c = 5 * i
            Ur[:, c:c + 3], Us[:, c:c + 3] = hr[i] * np.eye(3), hs[i] * np.eye(3)
            v1, v2, _ = self.V[i]
            R = np.column_stack([-v2, v1])
            Ur[:, c + 3:c + 5], Us[:, c + 3:c + 5], Ut[:, c + 3:c + 5] = t * half * fr[i] * R, t * half * fs[i] * R, \
                half * f[i] * R
        v1, v2, _ = self.V4
        R = np.column_stack([-v2, v1])
        Ur[:, 15:], Us[:, 15:], Ut[:, 15:] = t * half * f4r * R, t * half * f4s * R, half * f4 * R
        return Ur, Us, Ut

    def _covariant(self, r: float, s: float, t: float):
        g = self._base(r, s, t)
        Ur, Us, Ut = self._gradients(r, s, t)
        return g, {
            (0, 0): g[0] @ Ur,
            (1, 1): g[1] @ Us,
            (0, 1): 0.5 * (g[0] @ Us + g[1] @ Ur),
            (0, 2): 0.5 * (g[0] @ Ut + g[2] @ Ur),
            (1, 2): 0.5 * (g[1] @ Ut + g[2] @ Us),
        }

    def _tied_shear(self, r: float, s: float, t: float) -> Tuple[np.ndarray, np.ndarray]:
        A, B, C, D, E, F = [(e[(0, 2)], e[(1, 2)]) for e in (self._covariant(p, q, t)[1] for p, q in TYING_POINTS)]
        c = (F[0] - D[0]) - (F[1] - E[1])
        common = (C[0] + C[1]) / 3.0
        e_rt = 2.0 / 3.0 * (B[0] - 0.5 * B[1]) + common + c * (3.0 * s - 1.0) / 3.0
        e_st = 2.0 / 3.0 * (A[1] - 0.5 * A[0]) + common + c * (1.0 - 3.0 * r) / 3.0
        return e_rt, e_st

    def full_stiffness(self) -> np.ndarray:
        """The 17 x 17 stiffness before the bubble rotations are condensed out."""
        E, nu = self.E, self.nu
        Dm = E / (1 - nu ** 2) * np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]])
        G = self.k * E / (2 * (1 + nu))
        K = np.zeros((17, 17))
        for r, s, w in TRI7:
            for t, wt in _THICKNESS_RULE:
                g, e = self._covariant(r, s, t)
                e[(0, 2)], e[(1, 2)] = self._tied_shear(r, s, t)
                contra = np.linalg.inv(g).T
                e3 = g[2] / np.linalg.norm(g[2])
                e1 = g[0] - (g[0] @ e3) * e3
                e1 /= np.linalg.norm(e1)
                e2 = np.cross(e3, e1)

                def local(a, b):
                    row = np.zeros(17)
                    for (i, j), eij in e.items():
                        row += eij * (contra[i] @ a) * (contra[j] @ b)
                        if i != j:
                            row += eij * (contra[j] @ a) * (contra[i] @ b)
                    return row

                Bm = np.array([local(e1, e1), local(e2, e2), 2 * local(e1, e2)])
                Bs = np.array([2 * local(e1, e3), 2 * local(e2, e3)])
                K += (Bm.T @ Dm @ Bm + G * Bs.T @ Bs) * abs(np.linalg.det(g)) * w * wt
        return 0.5 * (K + K.T)

    def stiffness(self) -> np.ndarray:
        """The 15 x 15 stiffness on the nodal unknowns (bubble condensed out)."""
        K = self.full_stiffness()
        return K[:15, :15] - K[:15, 15:] @ np.linalg.solve(K[15:, 15:], K[15:, :15])


def _triangles(n: int, diagonals: str) -> List[Tuple[Tuple[int, int], Tuple[int, int], Tuple[int, int]]]:
    if diagonals not in ("uniform", "flipped", "alternate"):
        raise ValueError("diagonals is 'uniform', 'flipped' or 'alternate'")
    tris = []
    for i in range(n):
        for j in range(n):
            c = ((i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1))
            flip = diagonals == "flipped" or (diagonals == "alternate" and j % 2 == 0)
            tris += [(c[0], c[1], c[3]), (c[1], c[2], c[3])] if flip else [(c[0], c[1], c[2]), (c[0], c[2], c[3])]
    return tris


def _solve(n: int, point: Callable, normal: Callable, thickness: float, E: float, nu: float, diagonals: str,
           fixed: Callable, nodal_load: Callable, shear_correction: float, pressure: float = 0.0) -> np.ndarray:
    """Assemble on an (n + 1)^2 grid of parameters (i/n, j/n) and return the displacement vector."""
    index = {(i, j): i * (n + 1) + j for i in range(n + 1) for j in range(n + 1)}
    X = {ij: point(ij[0] / n, ij[1] / n) for ij in index}
    N = {ij: normal(ij[0] / n, ij[1] / n) for ij in index}
    rows, cols, vals = [], [], []
    n_dof = 5 * len(index)
    F = np.zeros(n_dof)
    for tri in _triangles(n, diagonals):
        if pressure:  # consistent load of a pressure along -z on a flat triangle: a third of its area a node
            area = 0.5 * np.linalg.norm(np.cross(X[tri[1]] - X[tri[0]], X[tri[2]] - X[tri[0]]))
            for c in tri:
                F[5 * index[c] + 2] -= pressure * area / 3.0
        Ke = ContinuumMITC3Plus([X[c] for c in tri], [N[c] for c in tri], thickness, E, nu,
                                shear_correction).stiffness()
        dofs = np.concatenate([np.arange(5 * index[c], 5 * index[c] + 5) for c in tri])
        rows.append(np.repeat(dofs, 15))
        cols.append(np.tile(dofs, 15))
        vals.append(Ke.ravel())
    K = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n_dof, n_dof)).tocsr()
    held = set()
    for (i, j), m in index.items():
        held |= {5 * m + d for d in fixed(i, j)}
        F[5 * m:5 * m + 5] += nodal_load(i, j, X[(i, j)])
    free = np.array(sorted(set(range(n_dof)) - held))
    u = np.zeros(n_dof)
    u[free] = spsolve(K[free][:, free].tocsc(), F[free])
    return u


def continuum_pinched_cylinder(n: int, diagonals: str = "uniform", thickness: float = 3.0,
                               shear_correction: float = 1.0) -> float:
    """Pinched cylinder of :func:`~shell_fem.verification.shell_benchmarks.pinched_cylinder`, over 1.8248e-5.

    One octant on n x n cells (i round the arc from z = 0, j along the axis from the
    diaphragm), the exact surface normals as directors, a quarter of the unit load at
    the top of the mid-length section. V1 is the axis at every node, so alpha is the
    rotation about the axis and beta the rotation about the circumferential tangent.
    """
    R, L = 300.0, 600.0

    def point(p, q):
        phi = 0.5 * np.pi * p
        return np.array([0.5 * L * q, R * np.cos(phi), R * np.sin(phi)])

    def normal(p, q):
        return np.array([0.0, np.cos(0.5 * np.pi * p), np.sin(0.5 * np.pi * p)])

    def fixed(i, j):
        held = set()
        if j == 0:
            held |= {1, 2, 3}       # diaphragm: v = w = 0, rotation about the axis
        if j == n:
            held |= {0, 4}          # mid-length symmetry: u = 0, rotation in the y-z plane
        if i == 0:
            held |= {2, 3}          # z = 0 symmetry: w = 0, rotation about x
        if i == n:
            held |= {1, 3}          # y = 0 symmetry: v = 0, rotation about x
        return held

    def load(i, j, x):
        return np.array([0.0, 0.0, -0.25, 0.0, 0.0]) if (i, j) == (n, n) else np.zeros(5)

    u = _solve(n, point, normal, thickness, 3.0e6, 0.3, diagonals, fixed, load, shear_correction)
    return float(-u[5 * (n * (n + 1) + n) + 2] / 1.8248e-5)


def continuum_square_plate(n: int, support: str = "clamped", diagonals: str = "alternate",
                           shear_correction: float = 1.0) -> float:
    """Square plate of Ko et al. (2017, Fig. 3) at t/L = 1/100, centre deflection over their reference.

    Side 2L = 2, E = 1e4, nu = 0.3, t = 0.01, pressure 1e-2; one quarter on n x n
    cells with the centre at the origin. ``support`` is "clamped" or
    "simply_supported" (u = v = w = 0 on the outer edges).
    """
    if support not in KO2017_PLATE:
        raise ValueError("support is 'clamped' or 'simply_supported'")
    t, q = 0.01, 1.0e-2
    reference = 0.22137 if support == "clamped" else 0.70971

    def fixed(i, j):
        held = set()
        if j == 0:
            held |= {1, 3}          # y = 0 symmetry: v = 0, rotation about x
        if i == 0:
            held |= {0, 4}          # x = 0 symmetry: u = 0, rotation about y
        if i == n or j == n:
            held |= {0, 1, 2} | ({3, 4} if support == "clamped" else set())
        return held

    u = _solve(n, lambda p, r: np.array([p, r, 0.0]), lambda p, r: np.array([0.0, 0.0, 1.0]), t, 1.0e4, 0.3,
               diagonals, fixed, lambda i, j, x: np.zeros(5), shear_correction, pressure=q)
    return float(-u[2] / reference)


__all__ = ["KO2017_PLATE", "LEE2015_EIGENVALUES", "TRI7", "TYING_POINTS", "ContinuumMITC3Plus",
           "continuum_pinched_cylinder", "continuum_square_plate", "nodal_vectors"]
