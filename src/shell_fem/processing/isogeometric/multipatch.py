"""Several isogeometric Kirchhoff-Love patches joined along shared edges.

A real shell, a blade above all, is more than one spline patch: its partitions meet at
smooth seams, at kinks (a sharp trailing edge) and at T-junctions (a shear web on the
skin). A Kirchhoff-Love patch has no rotation unknowns, so joining two patches takes
two conditions along the seam:

* the displacement is continuous. Where the two edges carry the same spline (same
  degree and knot spans along the edge, and the same point at each edge parameter,
  possibly reversed), the edge control points are merged: the coupling is exact;
* the angle between the patches is kept: the rotation of each patch about the seam
  tangent tau is the same. With a_3 the patch normal and m = tau x a_3 the in-surface
  direction across the seam, the linearised rotation about tau is

      phi = da_3 . m = -(a_3 . u,a)(a^a . m),

  which is a rigid rotation's component along tau for either orientation of a_3, so
  smooth seams, kinks and webs are treated alike. The difference is held by a penalty
  (Herrema, Johnson, Proserpio, Wu, Kiendl and Hsu 2019),

      1/2 k int_seam (phi_A - phi_B)^2 dl,   k = alpha * D / h,

  with D the larger bending stiffness (largest diagonal term of D in either laminate)
  and h the smaller element size across the seam. ``alpha = 1e3`` (the default) holds
  the angle to about 0.1 % of the bending rotation; the result is insensitive to it
  over several decades.

At a junction of three or more edges (a web on a skin seam), every edge is coupled to
the first. Edges whose splines do not match are not supported: give the patches the
same spans and degree along a shared edge.

:meth:`KirchhoffLoveShell.connect` finds the shared edges by geometry. Loads and
boundary conditions are set on the patches, as for one patch, before the shell is
solved; their control points are renumbered globally here.

Reference: L. J. Herrema, E. L. Johnson, D. Proserpio, M. C. H. Wu, J. Kiendl and
M.-C. Hsu, "Penalty coupling of non-matching isogeometric Kirchhoff-Love shell
patches with application to composite wind turbine blades", Comput. Methods Appl.
Mech. Engrg. 346 (2019) 810-840.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import List, Optional, Sequence, Tuple

import numpy as np

from shell_fem.processing.isogeometric.kirchhoff_love import EDGES, KirchhoffLovePatch, KirchhoffLoveSolution
from shell_fem.processing.isogeometric.reissner_mindlin import ReissnerMindlinPatch, ReissnerMindlinSolution

try:  # pragma: no cover - exercised when scipy is installed
    import scipy.sparse as _sp
    import scipy.sparse.linalg as _spla
except ImportError:  # pragma: no cover
    _sp = None
    _spla = None


@dataclass(frozen=True)
class Seam:
    """Edge ``edge_a`` of patch ``a`` on edge ``edge_b`` of patch ``b``.

    ``reversed`` is True when the edges run in opposite directions (edge parameter
    u on ``a`` meets 1 - u on ``b``).
    """

    a: int
    edge_a: str
    b: int
    edge_b: str
    reversed: bool = False


def _edge_point(edge: str, u: float) -> Tuple[float, float]:
    return {"s0": (0.0, u), "s1": (1.0, u), "t0": (u, 0.0), "t1": (u, 1.0)}[edge]


def _along(edge: str) -> int:
    """Parameter direction the edge runs along (0 = s, 1 = t)."""
    return 1 if edge in ("s0", "s1") else 0


class KirchhoffLoveShell:
    """Kirchhoff-Love patches joined along seams.

    Parameters
    ----------
    patches:
        The :class:`KirchhoffLovePatch` objects.
    seams:
        :class:`~shell_fem.processing.isogeometric.multipatch.Seam` objects; more can be added with :meth:`couple` or found with
        :meth:`connect`.
    alpha:
        Rotation penalty factor (see the module notes).
    """

    #: The patch class the shell joins, and the solution each patch gets.
    patch_class: type = KirchhoffLovePatch
    solution_class: type = KirchhoffLoveSolution
    #: Unknowns at each control point.
    dofs_per_control = 3

    def __init__(self, patches: Sequence[KirchhoffLovePatch], seams: Sequence[Seam] = (),
                 alpha: float = 1.0e3) -> None:
        self.patches = list(patches)
        if not self.patches:
            raise ValueError("a shell needs at least one patch")
        for p in self.patches:
            if p.dofs_per_control != self.dofs_per_control:
                raise TypeError(f"{type(self).__name__} joins {self.patch_class.__name__} objects, "
                                f"not {type(p).__name__}")
        self.seams: List[Seam] = []
        self.alpha = float(alpha)
        self._layout: Optional[Tuple[List[np.ndarray], int]] = None
        for seam in seams:
            self.couple(seam.a, seam.edge_a, seam.b, seam.edge_b, seam.reversed)

    # ----------------------------------------------------------------- seams
    def _edge_xyz(self, k: int, edge: str, u: np.ndarray) -> np.ndarray:
        surface = self.patches[k].surface
        return np.array([surface.derivatives(*_edge_point(edge, float(v)))["x"] for v in u])

    def couple(self, a: int, edge_a: str, b: int, edge_b: str, reversed: bool = False,
               tol: float = 1e-6) -> "KirchhoffLoveShell":
        """Join edge ``edge_a`` of patch ``a`` to ``edge_b`` of patch ``b``.

        The edges must carry the same spline and meet point by point (within ``tol``
        of the patch size), u on ``a`` against u (or 1 - u when ``reversed``) on ``b``.
        """
        if edge_a not in EDGES or edge_b not in EDGES:
            raise ValueError(f"edges must be among {EDGES}")
        if a == b and edge_a == edge_b:
            raise ValueError("an edge cannot be coupled to itself")
        ba = self.patches[a].basis[_along(edge_a)]
        bb = self.patches[b].basis[_along(edge_b)]
        if (ba.degree, ba.spans) != (bb.degree, bb.spans):
            raise ValueError(f"patch {a} edge {edge_a} and patch {b} edge {edge_b} carry different splines "
                             f"(degree {ba.degree}/{bb.degree}, spans {ba.spans}/{bb.spans}); "
                             "non-matching seams are not supported")
        u = np.linspace(0.0, 1.0, 5)
        xa = self._edge_xyz(a, edge_a, u)
        xb = self._edge_xyz(b, edge_b, 1.0 - u if reversed else u)
        scale = max(float(np.ptp(xa, axis=0).max()), float(np.ptp(xb, axis=0).max()), 1e-300)
        gap = float(np.abs(xa - xb).max())
        if gap > tol * scale:
            raise ValueError(f"patch {a} edge {edge_a} and patch {b} edge {edge_b} do not meet "
                             f"(largest gap {gap:.3g})")
        self.seams.append(Seam(a, edge_a, b, edge_b, bool(reversed)))
        self._layout = None
        return self

    def connect(self, tol: float = 1e-6) -> "KirchhoffLoveShell":
        """Couple every pair of patch edges that meet (forwards or reversed), by geometry.

        Edges on the same curve form one junction; each is coupled to the first, so a
        web on a skin seam joins both skin patches. Returns the shell.
        """
        u = np.linspace(0.0, 1.0, 5)
        edges = [(k, e) for k in range(len(self.patches)) for e in EDGES]
        xyz = {key: self._edge_xyz(*key, u) for key in edges}
        size = max(float(np.ptp(np.vstack(list(xyz.values())), axis=0).max()), 1e-300)
        taken = set()
        for i, first in enumerate(edges):
            if first in taken:
                continue
            group = []
            for other in edges[i + 1:]:
                if other in taken:
                    continue
                xa, xb = xyz[first], xyz[other]
                if float(np.ptp(xa, axis=0).max()) <= tol * size:
                    continue  # a degenerate (collapsed) edge
                for rev in (False, True):
                    if float(np.abs(xa - (xb[::-1] if rev else xb)).max()) <= tol * size:
                        group.append((other, rev))
                        break
            for (k, e), rev in group:
                self.couple(first[0], first[1], k, e, rev, tol=tol * size / max(
                    float(np.ptp(xyz[first], axis=0).max()), 1e-300))
                taken.add((k, e))
            if group:
                taken.add(first)
        return self

    # ---------------------------------------------------------------- layout
    def _numbering(self) -> Tuple[List[np.ndarray], int]:
        """Global control-point number of every patch control point, and their count."""
        if self._layout is not None:
            return self._layout
        offsets = np.concatenate([[0], np.cumsum([p.n_control for p in self.patches])])
        parent = np.arange(int(offsets[-1]))

        def root(i: int) -> int:
            while parent[i] != i:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i

        for seam in self.seams:
            ra = self.patches[seam.a].edge_rows(seam.edge_a)
            rb = self.patches[seam.b].edge_rows(seam.edge_b)
            if seam.reversed:
                rb = rb[::-1]
            for ia, ib in zip(ra, rb):
                x, y = root(int(offsets[seam.a] + ia)), root(int(offsets[seam.b] + ib))
                if x != y:
                    parent[max(x, y)] = min(x, y)
        roots = np.array([root(i) for i in range(parent.size)])
        _, number = np.unique(roots, return_inverse=True)
        maps = [number[offsets[k]:offsets[k + 1]] for k in range(len(self.patches))]
        self._layout = (maps, int(number.max()) + 1)
        return self._layout

    @property
    def n_control(self) -> int:
        """Number of distinct control points once seams are merged."""
        return self._numbering()[1]

    @property
    def n_dof(self) -> int:
        """Number of unknowns (three displacements for each control point)."""
        return self.dofs_per_control * self.n_control

    def _dofs(self, k: int) -> np.ndarray:
        cp = self._numbering()[0][k]
        nd = self.dofs_per_control
        return (nd * cp[:, None] + np.arange(nd)[None, :]).ravel()

    # ------------------------------------------------------------- penalties
    def _penalty_entries(self):
        """(rows, cols, values) of the rotation penalty stiffness, in global DOFs."""
        rows, cols, vals = [], [], []
        for seam in self.seams:
            pa, pb = self.patches[seam.a], self.patches[seam.b]
            D = max(pa._bending_scale(), pb._bending_scale())
            ga, gb = self._dofs(seam.a), self._dofs(seam.b)
            pts, wts = pa.basis[_along(seam.edge_a)].gauss()
            for u, w in zip(pts, wts):
                sa, ta = _edge_point(seam.edge_a, float(u))
                sb, tb = _edge_point(seam.edge_b, 1.0 - float(u) if seam.reversed else float(u))
                g = pa._evaluate(sa, ta).geometry
                x_u = g["x_t"] if _along(seam.edge_a) == 1 else g["x_s"]
                dl = float(np.linalg.norm(x_u))
                tau = x_u / dl
                ra, da, ha = pa.rotation_operator(sa, ta, tau)
                rb, db, hb = pb.rotation_operator(sb, tb, tau)
                k = self.alpha * D / min(ha, hb)
                row = np.concatenate([ra, -rb])
                dofs = np.concatenate([ga[da], gb[db]])
                block = k * w * dl * np.outer(row, row)
                rows.append(np.repeat(dofs, dofs.size))
                cols.append(np.tile(dofs, dofs.size))
                vals.append(block.ravel())
        if not rows:
            return np.zeros(0, int), np.zeros(0, int), np.zeros(0)
        return np.concatenate(rows), np.concatenate(cols), np.concatenate(vals)

    # ---------------------------------------------------------------- solve
    def stiffness_triplets(self):
        """(rows, cols, values) of the global stiffness: the patches plus the seam penalty."""
        rows, cols, vals = [], [], []
        for k, patch in enumerate(self.patches):
            K = patch.stiffness_matrix()
            dofs = self._dofs(k)
            nz = np.nonzero(K)
            rows.append(dofs[nz[0]])
            cols.append(dofs[nz[1]])
            vals.append(K[nz])
        r, c, v = self._penalty_entries()
        return np.concatenate(rows + [r]), np.concatenate(cols + [c]), np.concatenate(vals + [v])

    def clear_loads(self) -> "KirchhoffLoveShell":
        """Remove the loads of every patch (stiffnesses are kept for the next load case)."""
        for patch in self.patches:
            patch.clear_loads()
        return self

    def load_vector(self) -> np.ndarray:
        """The patches' loads in global DOFs."""
        F = np.zeros(self.n_dof)
        for k, patch in enumerate(self.patches):
            np.add.at(F, self._dofs(k), patch._F)
        return F

    def _constraints(self) -> Tuple[np.ndarray, np.ndarray]:
        """Global DOF -> independent DOF (``-1`` when held), and the number of independent DOFs."""
        n = self.n_dof
        parent = np.arange(n)

        def root(i: int) -> int:
            while parent[i] != i:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i

        fixed: set = set()
        for k, patch in enumerate(self.patches):
            dofs = self._dofs(k)
            for slave, master in patch._ties:
                x, y = root(int(dofs[slave])), root(int(dofs[master]))
                if x != y:
                    parent[max(x, y)] = min(x, y)
            fixed.update(int(dofs[d]) for d in patch._fixed)
        roots = np.array([root(i) for i in range(n)])
        held = {int(roots[d]) for d in fixed}
        free = sorted({int(r) for r in roots} - held)
        column = {d: j for j, d in enumerate(free)}
        return np.array([column.get(int(r), -1) for r in roots]), np.array(len(free))

    def solve(self) -> "KirchhoffLoveShellSolution":
        """Assemble the patches and seam penalties, apply every patch's supports and loads, and solve."""
        rows, cols, vals = self.stiffness_triplets()
        F = self.load_vector()
        index, n_free = self._constraints()
        nf = int(n_free)
        keep = (index[rows] >= 0) & (index[cols] >= 0)
        r, c, v = index[rows[keep]], index[cols[keep]], vals[keep]
        f = np.zeros(nf)
        np.add.at(f, index[index >= 0], F[index >= 0])
        if _sp is not None:
            K = _sp.csc_matrix((v, (r, c)), shape=(nf, nf))
            x = _spla.spsolve(K, f)
        else:  # pragma: no cover
            K = np.zeros((nf, nf))
            np.add.at(K, (r, c), v)
            x = np.linalg.solve(K, f)
        u = np.where(index >= 0, x[np.maximum(index, 0)], 0.0)
        return self._solution(u)

    def _solution(self, u: np.ndarray) -> "KirchhoffLoveShellSolution":
        return KirchhoffLoveShellSolution(self, u)


class KirchhoffLoveShellSolution:
    """The solved shell: one :class:`~shell_fem.KirchhoffLoveSolution` per patch, from the global control displacements."""

    def __init__(self, shell: KirchhoffLoveShell, control_displacements: np.ndarray) -> None:
        self.shell = shell
        self.u = control_displacements
        self.patches = [shell.solution_class(p, control_displacements[shell._dofs(k)])
                        for k, p in enumerate(shell.patches)]

    def displacement(self, patch: int, s: float, t: float) -> np.ndarray:
        """Global displacement of point (s, t) of patch number ``patch``."""
        return self.patches[patch].displacement(s, t)

    def resultants(self, patch: int, s: float, t: float):
        """``(N, M, frame)`` at (s, t) of patch number ``patch`` (see :meth:`~shell_fem.KirchhoffLoveSolution.resultants`)."""
        return self.patches[patch].resultants(s, t)


class ReissnerMindlinShell(KirchhoffLoveShell):
    """Reissner-Mindlin patches joined along seams.

    A :class:`~shell_fem.ReissnerMindlinPatch` carries a rotation vector in global
    components at each control point, so two patches whose edges carry the same spline
    are joined by merging the edge control points, displacements and rotations alike.
    The coupling is exact at smooth seams, kinks and T-junctions, and there is no
    rotation penalty (``alpha`` is not used). Seams are found, and loads and supports
    set, as for :class:`KirchhoffLoveShell`.
    """

    patch_class = ReissnerMindlinPatch
    solution_class = ReissnerMindlinSolution
    dofs_per_control = 6

    def _penalty_entries(self):
        return np.zeros(0, int), np.zeros(0, int), np.zeros(0)

    def _solution(self, u: np.ndarray) -> "ReissnerMindlinShellSolution":
        return ReissnerMindlinShellSolution(self, u)


class ReissnerMindlinShellSolution(KirchhoffLoveShellSolution):
    """The solved shell: one :class:`~shell_fem.ReissnerMindlinSolution` per patch."""

    def rotation(self, patch: int, s: float, t: float) -> np.ndarray:
        """Global rotation vector at point (s, t) of patch number ``patch``."""
        return self.patches[patch].rotation(s, t)  # type: ignore[attr-defined]

    def resultants(self, patch: int, s: float, t: float):
        """``(N, M, Q, frame)`` at (s, t) of patch number ``patch`` (see :meth:`~shell_fem.ReissnerMindlinSolution.resultants`)."""
        return self.patches[patch].resultants(s, t)


__all__ = ["KirchhoffLoveShell", "KirchhoffLoveShellSolution", "ReissnerMindlinShell", "ReissnerMindlinShellSolution",
           "Seam"]
