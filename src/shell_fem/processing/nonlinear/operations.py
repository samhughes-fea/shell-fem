"""Stages of a geometrically nonlinear static solve.

``NonlinearState`` holds the current node positions and nodal rotation matrices.
``AssembleTangentSystem`` gives the internal force ``f_int(u)`` and the consistent
tangent ``K_T(u)`` of every shell element on that configuration (element-independent
corotational, see ``shell_fem.processing.nonlinear.corotational``), plus grounded
springs. ``NewtonEquilibrium`` iterates one load increment to equilibrium,

    T^T (lambda F - f_int(u)) = 0,   u = T q + lambda g,

on the same constraint elimination as the linear solver (supports, prescribed
values, multi-point constraints). Prescribed values scale with the load factor,
which gives displacement control. Loads are dead (they keep their undeformed
direction and size) except a pressure assembled by ``AssembleFollowerPressure``,
which acts along the current normal and adds its load stiffness to the tangent.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, List, Optional, Protocol, Tuple

import numpy as np

from shell_fem.pre_processing import BoundaryConditions, FEAMesh, LoadCase, STANDARD_DOFS
from shell_fem.processing.nonlinear.corotational import CorotationalShellGroup, element_second_order_operators
from shell_fem.processing.nonlinear.rotations import batch_skew, rotation_matrix, rotation_vector
from shell_fem.processing.nonlinear.scope import GeometricNonlinearityNotImplemented
from shell_fem.processing.static import (
    HAVE_SCIPY,
    scipy_sparse,
    scipy_sparse_linalg,
    SingularStiffnessError,
)


class NonlinearConvergenceError(RuntimeError):
    """Raised when a load increment cannot be brought to equilibrium, even after cutting it back."""


def check_nonlinear_mesh(mesh: FEAMesh) -> None:
    """Raise unless every element is a shell with the six standard DOFs per node."""
    for element in mesh.elements:
        if getattr(element, "IS_SOLID", False):
            raise GeometricNonlinearityNotImplemented(
                f"element {element.element_id} is a layered solid; the nonlinear solver takes shells only")
        if element.dofs_per_node != STANDARD_DOFS:
            raise GeometricNonlinearityNotImplemented(
                f"element {element.element_id} carries enrichment DOFs (full RZT or layerwise); the nonlinear "
                "solver takes FSDT, CLPT and condensed kinematics")


@dataclass
class NonlinearState:
    """Current configuration: node translations ``u`` and rotation matrices ``R``, in mesh node order."""

    X: np.ndarray
    u: np.ndarray
    R: np.ndarray
    dofs: np.ndarray  # (n_nodes, 6) global DOF indices

    @classmethod
    def undeformed(cls, mesh: FEAMesh) -> "NonlinearState":
        X = mesh.coordinates_array()
        n = X.shape[0]
        return cls(X=X.copy(), u=np.zeros_like(X), R=np.tile(np.eye(3), (n, 1, 1)), dofs=mesh.standard_dof_indices())

    @property
    def x(self) -> np.ndarray:
        """Current node positions."""
        return self.X + self.u

    def copy(self) -> "NonlinearState":
        return NonlinearState(self.X, self.u.copy(), self.R.copy(), self.dofs)

    def apply(self, dU: np.ndarray) -> None:
        """Add an increment: translations add, rotation components are spatial spins."""
        inc = np.asarray(dU)[self.dofs]
        self.u += inc[:, :3]
        for a in np.flatnonzero(np.any(inc[:, 3:] != 0.0, axis=1)):
            self.R[a] = rotation_matrix(inc[a, 3:]) @ self.R[a]

    def displacements(self, n_dof: int) -> np.ndarray:
        """Global vector: translations x - X and rotation vectors log(R) (angles in [0, pi])."""
        U = np.zeros(n_dof)
        U[self.dofs[:, :3]] = self.u
        U[self.dofs[:, 3:]] = np.array([rotation_vector(R) for R in self.R])
        return U


class AssembleTangentSystem:
    """Stage: internal force and consistent tangent of the whole mesh on the current configuration.

    ``second_order`` adds the second-order membrane strains within each element
    (``element_second_order_operators``). By default (None) the quadratic elements
    (Quad8, curved Quad8, Tri6) take them and Tri3 and Quad4 do not: a linear element
    has no rotation within it to correct, and on Quad4 the extra terms lock (the
    pinched hemisphere reads 7% stiff with them at 12 x 12, 4% without).
    """

    def __init__(self, mesh: FEAMesh, bcs: Optional[BoundaryConditions] = None, sparse: Optional[bool] = None,
                 second_order: Optional[bool] = None):
        check_nonlinear_mesh(mesh)
        self.mesh = mesh
        self.n_dof = mesh.n_dof
        self.sparse = HAVE_SCIPY if sparse is None else bool(sparse)
        row = {n: i for i, n in enumerate(mesh.node_ids)}
        by_size: dict = {}
        for element in mesh.elements:
            by_size.setdefault(type(element), []).append(element)
        self._groups = []
        rows, cols = [], []
        for elements in by_size.values():
            nodes = np.array([[row[n] for n in e.node_ids] for e in elements], dtype=int)
            dofs = np.array([mesh.element_dofs(e) for e in elements], dtype=int)
            so = None
            if second_order if second_order is not None else elements[0].N_NODES > 4:
                ops = [element_second_order_operators(e) for e in elements]
                so = {k: np.array([o[k] for o in ops]) for k in ops[0]}
            group = CorotationalShellGroup(np.array([e.coordinates for e in elements]),
                                           np.array([e.stiffness_matrix() for e in elements]), so)
            self._groups.append((nodes, dofs, group))
            size = dofs.shape[1]
            rows.append(np.repeat(dofs, size, axis=1).ravel())
            cols.append(np.tile(dofs, (1, size)).ravel())
        springs = bcs.springs if bcs is not None else {}
        self._spring_dofs = np.array([mesh.dof_index(n, d) for n, d in springs], dtype=int)
        self._spring_k = np.array(list(springs.values()), dtype=float)
        rows.append(self._spring_dofs)
        cols.append(self._spring_dofs)
        self._rows, self._cols = np.concatenate(rows), np.concatenate(cols)
        # round-off level of f_int: stiffness times the precision of the element geometry
        scale = max((np.abs(g.stiffness).max() * np.abs(g.X_rel).max() for _, _, g in self._groups), default=0.0)
        self.force_noise = 64.0 * np.finfo(float).eps * scale * np.sqrt(self.n_dof)

    def run(self, state: NonlinearState, tangent: bool = True):
        """(f_int, K_T); K_T is None when ``tangent`` is False."""
        f = np.zeros(self.n_dof)
        vals = []
        for nodes, dofs, group in self._groups:
            f_e, K_e = group.force_and_tangent(state.u[nodes], state.R[nodes], tangent)
            np.add.at(f, dofs, f_e)
            if K_e is not None:
                vals.append(K_e.ravel())
        if self._spring_dofs.size:
            U = state.displacements(self.n_dof)
            np.add.at(f, self._spring_dofs, self._spring_k * U[self._spring_dofs])
        if not tangent:
            return f, None
        vals.append(self._spring_k)
        v = np.concatenate(vals)
        if self.sparse:
            return f, scipy_sparse.csr_matrix((v, (self._rows, self._cols)), shape=(self.n_dof, self.n_dof))
        K = np.zeros((self.n_dof, self.n_dof))
        np.add.at(K, (self._rows, self._cols), v)
        return f, K


def _solve(K_r, r: np.ndarray) -> np.ndarray:
    """Solve the (generally unsymmetric) reduced tangent system."""
    try:
        if HAVE_SCIPY and hasattr(K_r, "tocsc"):
            lu = scipy_sparse_linalg.splu(K_r.tocsc(), permc_spec="MMD_ATA")
            return lu.solve(r)
        return np.linalg.solve(np.asarray(K_r), r)
    except (RuntimeError, np.linalg.LinAlgError) as exc:
        raise SingularStiffnessError("the tangent stiffness is singular (a limit point, or a mechanism)") from exc


class FollowerLoad(Protocol):
    """A load that moves with the structure, at unit load factor."""

    active: bool

    def run(self, state: NonlinearState, tangent: bool = True) -> Tuple[np.ndarray, Any]:
        """The load vector at ``state`` and, with ``tangent``, its derivative (None if not asked for)."""


@dataclass
class NewtonIncrement:
    """Outcome of one load increment."""

    converged: bool
    iterations: int
    residual_norms: List[float] = field(default_factory=list)


class NewtonEquilibrium:
    """Full Newton-Raphson iteration of one load increment to equilibrium.

    Converged when ``|T^T (lambda F - f_int)| <= tolerance * max(|T^T lambda F|, |f_int|)``,
    where ``|f_int|`` runs over every DOF, so that the reactions set the scale under
    displacement control, or when the residual is at the round-off level of the
    internal force (``AssembleTangentSystem.force_noise``), which matters only for
    loads far too small to be nonlinear. The first iteration carries the prescribed-value increment
    through the tangent (a consistent predictor), so displacement control converges
    like load control.
    """

    def __init__(self, tolerance: float = 1.0e-6, max_iterations: int = 25):
        self.tolerance = float(tolerance)
        self.max_iterations = int(max_iterations)

    def run(self, system: AssembleTangentSystem, state: NonlinearState, T, F: np.ndarray, g: np.ndarray,
            lam: float, d_lam: float, follower: Optional[FollowerLoad] = None) -> NewtonIncrement:
        """Advance ``state`` (modified in place) from load factor ``lam`` to ``lam + d_lam``.

        ``follower`` adds a load that moves with the structure, such as a pressure along
        the current normal: ``lambda f_p(u)`` joins the load and ``-lambda K_p`` the tangent.
        """
        lam_end = lam + d_lam
        dg = d_lam * g
        norms: List[float] = []
        for iteration in range(1, self.max_iterations + 1):
            f, K = system.run(state)
            F_target, K = with_follower(F, K, follower, state, lam_end)
            r = np.asarray(T.T @ (F_target - f)).ravel()
            if iteration == 1 and np.any(dg):
                r -= np.asarray(T.T @ (K @ dg)).ravel()
            else:
                ref = max(np.linalg.norm(T.T @ F_target), np.linalg.norm(f), 1e-300)
                norms.append(float(np.linalg.norm(r) / ref))
                if norms[-1] <= max(self.tolerance, system.force_noise / ref):
                    return NewtonIncrement(True, iteration - 1, norms)
                if not np.isfinite(norms[-1]) or (len(norms) > 3 and norms[-1] > 1e3 * norms[0]):
                    return NewtonIncrement(False, iteration, norms)
            K_r = T.T @ K @ T
            try:
                dq = _solve(K_r, r)
            except SingularStiffnessError:
                return NewtonIncrement(False, iteration, norms)
            dU = np.asarray(T @ dq).ravel()
            if iteration == 1:
                dU = dU + dg
            if not np.all(np.isfinite(dU)):
                return NewtonIncrement(False, iteration, norms)
            state.apply(dU)
        f, _ = system.run(state, tangent=False)
        F_target, _ = with_follower(F, None, follower, state, lam_end)
        r = np.asarray(T.T @ (F_target - f)).ravel()
        ref = max(np.linalg.norm(T.T @ F_target), np.linalg.norm(f), 1e-300)
        norms.append(float(np.linalg.norm(r) / ref))
        return NewtonIncrement(norms[-1] <= max(self.tolerance, system.force_noise / ref), self.max_iterations, norms)


def with_follower(F: np.ndarray, K, follower: Optional[FollowerLoad], state: "NonlinearState",
                  lam: float) -> Tuple[np.ndarray, Any]:
    """(lambda (F + f_p), K - lambda K_p); without a follower, (lambda F, K)."""
    if follower is None or not follower.active:
        return lam * F, K
    f_p, K_p = follower.run(state, tangent=K is not None)
    return lam * (F + f_p), (None if K is None else K - lam * K_p)


class AssembleFollowerPressure:
    """Stage: pressure along the current normal, and its load stiffness.

    On each shell element the surface is interpolated from the current node positions
    ``x_a`` with the element's shape functions, and the pressure acts along its
    current normal on its current area:

        f_a = integral p N_a (x,xi x x,eta) dxi deta,
        K_p[a, b] = d f_a / d x_b = integral p N_a (N_b,eta S(x,xi) - N_b,xi S(x,eta)) dxi deta,

    with ``S(v)`` the cross-product matrix, on each element's load rule. The force acts
    on translations only. ``K_p`` is not symmetric element by element (it is for a
    closed surface, or one whose edges are held), so the solvers subtract
    ``lambda K_p`` from the tangent and solve the general system. The pressure is the
    load case's (``add_pressure``, mesh-wide and per element, numbers or fields of
    position); a field is evaluated at the undeformed load points, so it moves with
    the material. Its sign follows the element normal, as for the dead pressure: on
    the undeformed mesh a flat or isoparametric element gets the dead pressure's load.

    The mesh may hold layered solids, as long as the pressure is on shells.

    ``run(state)`` returns ``(f_p, K_p)`` for unit load factor; ``active`` is False
    when the load case has no pressure.
    """

    def __init__(self, mesh: FEAMesh, load_case: LoadCase):
        self.n_dof = mesh.n_dof
        self.sparse = HAVE_SCIPY
        row = {n: i for i, n in enumerate(mesh.node_ids)}
        by_type: dict = {}
        for element in mesh.elements:
            if load_case.has_pressure(element.element_id):
                if getattr(element, "IS_SOLID", False):
                    raise GeometricNonlinearityNotImplemented(
                        f"element {element.element_id} is a layered solid; a follower pressure acts on shells only "
                        "(give add_pressure their element_ids)")
                by_type.setdefault(type(element), []).append(element)
        self._groups = []
        rows, cols = [], []
        for elements in by_type.values():
            rule = elements[0].load_rule()
            shapes = [elements[0].shape_functions(xi, eta) for xi, eta, _ in rule]
            N = np.array([sh[0] for sh in shapes])  # (g, n)
            dN = np.array([sh[1] for sh in shapes])  # (g, 2, n)
            w = np.array([wt for _, _, wt in rule])
            X = np.array([e.coordinates for e in elements])  # (E, n, 3)
            pressures = []
            for e in elements:
                p = load_case.pressure_on(e.element_id)
                points = N @ e.coordinates
                pressures.append([float(p(x)) for x in points] if callable(p) else [float(p)] * len(rule))
            P = np.array(pressures) * w[None, :]  # (E, g) pressure times weight
            normal = np.cross(np.einsum("n,enk->ek", dN[0, 0], X), np.einsum("n,enk->ek", dN[0, 1], X))
            e3 = np.array([_reference_normal(e) for e in elements])
            sign = np.where(np.einsum("ek,ek->e", normal, e3) < 0.0, -1.0, 1.0)
            nodes = np.array([[row[n] for n in e.node_ids] for e in elements], dtype=int)
            dofs = np.array([[mesh.dof_index(n, k) for n in e.node_ids for k in range(3)] for e in elements],
                            dtype=int)
            self._groups.append((nodes, dofs, N, dN, P * sign[:, None]))
            size = dofs.shape[1]
            rows.append(np.repeat(dofs, size, axis=1).ravel())
            cols.append(np.tile(dofs, (1, size)).ravel())
        self.active = bool(self._groups)
        self._rows = np.concatenate(rows) if rows else np.zeros(0, dtype=int)
        self._cols = np.concatenate(cols) if cols else np.zeros(0, dtype=int)

    def run(self, state: NonlinearState, tangent: bool = True):
        """(f_p, K_p) at unit load factor on the current configuration; K_p is None when ``tangent`` is False."""
        f = np.zeros(self.n_dof)
        vals = []
        for nodes, dofs, N, dN, P in self._groups:
            x = state.x[nodes]  # (E, n, 3)
            g1 = np.einsum("gn,enk->egk", dN[:, 0], x)
            g2 = np.einsum("gn,enk->egk", dN[:, 1], x)
            area = np.cross(g1, g2)  # (E, g, 3), normal times the area element
            f_e = np.einsum("eg,ga,egk->eak", P, N, area)
            np.add.at(f, dofs, f_e.reshape(len(dofs), -1))
            if tangent:
                S1, S2 = batch_skew(g1), batch_skew(g2)  # (E, g, 3, 3)
                K_e = (np.einsum("eg,ga,gb,egij->eaibj", P, N, dN[:, 1], S1)
                       - np.einsum("eg,ga,gb,egij->eaibj", P, N, dN[:, 0], S2))
                vals.append(K_e.ravel())  # flat: element types differ in size
        if not tangent:
            return f, None
        v = np.concatenate(vals) if vals else np.zeros(0)
        if self.sparse:
            return f, scipy_sparse.csr_matrix((v, (self._rows, self._cols)), shape=(self.n_dof, self.n_dof))
        K = np.zeros((self.n_dof, self.n_dof))
        np.add.at(K, (self._rows, self._cols), v)
        return f, K


def _reference_normal(element) -> np.ndarray:
    """The element's undeformed +normal at its centre (the direction a positive dead pressure acts)."""
    point = getattr(element, "_point", None)
    if point is not None:
        return np.asarray(point(*element.NATURAL_CENTROID)["frame"][2], dtype=float)
    return np.asarray(element.frame[2], dtype=float)


def without_pressure(load_case: LoadCase) -> LoadCase:
    """A copy of ``load_case`` with its pressures removed (they are assembled as follower loads)."""
    out = load_case.scaled(1.0)
    out.name = load_case.name
    out.global_pressure = 0.0
    out.element_pressures = {}
    return out
