"""Linear buckling simulation runner.

The runner sequences the static and buckling stages and owns their results; it
does no mechanics itself:

    AssembleGlobalSystem -> ConstrainGlobalSystem -> ReduceConstrainedSystem
    -> SolveReducedSystem (factorise once)
    -> AssembleLoadVector -> SolveReducedSystem.solve -> ReconstructGlobalField
    -> ComputePrimaryResults                      (the reference static solution)
    -> AssembleGeometricStiffness                 (K_g of its membrane prestress)
    -> AssembleFollowerPressure                   (K_g - sym K_p, with pressure="follower")
    -> extra_geometric_stiffness                  (K_g + the caller's matrix, when given)
    -> SolveBucklingEigenproblem                  (K_r phi = lambda (-K_g,r) phi)
    -> ComputeBucklingModes

``linear_buckling(mesh, bcs, load_case, n_modes=1)`` runs this runner and returns its
positive load factors with full-system modes and per-element mode energy. The
geometric stiffness and the eigen-solve are reported on the ``blade.stage`` logger
as ``geometric_stiffness`` and ``eigen_solve``.

The load factor of a mode multiplies the whole reference load case. Loads that
should not scale (a dead weight under a varying wind load, say) need a nonlinear
or a two-step analysis, which this runner does not do. Post-buckling is
``GeometricNonlinearRunner``'s job; ``K_g`` here is the linear-buckling matrix only.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Any, Callable, Iterator, List, Optional

import numpy as np

from shell_fem.pre_processing.containers.boundary_conditions import BoundaryConditions
from shell_fem.pre_processing.containers.mesh import FEAMesh
from shell_fem.pre_processing.load_library.load_case import LoadCase
from shell_fem.processing.buckling.eigen import SolveBucklingEigenproblem
from shell_fem.processing.buckling.geometric import AssembleGeometricStiffness
from shell_fem.processing.buckling.results.modes import BucklingMode, ComputeBucklingModes
from shell_fem.processing.nonlinear import AssembleFollowerPressure, NonlinearState
from shell_fem.processing.static.operations.assembly import AssembleGlobalSystem, AssembleLoadVector, GlobalAssembler
from shell_fem.processing.static.operations.constraints import ConstrainGlobalSystem, ConstraintEliminator
from shell_fem.processing.static.operations.linear_solvers import LinearSystemSolver, default_linear_solver
from shell_fem.processing.static.operations.reconstruction import ReconstructGlobalField
from shell_fem.processing.static.operations.reduction import ReduceConstrainedSystem
from shell_fem.processing.static.operations.solution import SolveReducedSystem
from shell_fem.processing.static.results.compute_primary import ComputePrimaryResults
from shell_fem.processing.static.results.containers import SolutionResult
from shell_fem.processing.stage_log import stage
from shell_fem.simulation_runner.static.linear_static_simulation import StaticDiagnostics, _Timer


def _nonzeros(matrix: object) -> int:
    nnz = getattr(matrix, "nnz", None)
    if isinstance(nnz, int) and not isinstance(nnz, bool):
        return nnz
    return int(np.count_nonzero(np.asarray(matrix)))


@dataclass
class LinearBucklingResults:
    """The buckling modes (lowest load factor first), the reference static solution and the diagnostics."""

    modes: List[BucklingMode]
    reference: SolutionResult
    diagnostics: StaticDiagnostics
    eigen_method: str = ""

    @property
    def load_factors(self) -> np.ndarray:
        return np.array([m.load_factor for m in self.modes])

    @property
    def critical_load_factor(self) -> float:
        """The lowest load factor (nan when the reference load compresses nothing)."""
        return self.modes[0].load_factor if self.modes else float("nan")

    def __getitem__(self, k: int) -> BucklingMode:
        return self.modes[k]

    def __iter__(self) -> Iterator[BucklingMode]:
        return iter(self.modes)

    def __len__(self) -> int:
        return len(self.modes)


class LinearBucklingRunner:
    """Linear (eigenvalue) buckling of one mesh under one reference load case.

    >>> results = LinearBucklingRunner(mesh, bcs, load, n_modes=4).execute().get_results()
    >>> results.critical_load_factor, results[0].displacement_array()

    The prestress is the field of the linear static solution of ``load_case``
    (membrane resultants on shells, Cauchy stress on layered solids); the
    buckling problem uses the same constraints.

    Loads are dead by default: they keep their direction as the structure buckles.
    ``pressure="follower"`` lets the load case's pressure turn with the surface, as that of
    water or air does, by taking the symmetric part of its load stiffness K_p at the
    undeformed shape off K_g. Use it for closed sections under outside pressure, where the
    dead load can be far too low or too high (bug log SO-011). K_p is symmetric but for the
    open edges of the loaded surface; there the symmetric part can only lower the lowest
    factor (R7.4). The reference static solution is the same either way.

    ``extra_geometric_stiffness`` adds the geometric stiffness of members the mesh does not
    hold, such as springs a custom ``assembler`` puts into K. It is called with the reference
    ``SolutionResult`` and returns an (n_dof, n_dof) matrix, in the sign of K_g (tension
    stiffens): for a spring of length L and tension N along the unit vector d, N/L (I - d d^T) between
    the translations of its ends. Members that carry load and leave it out unbalance the prestress,
    and the load factors can come out far too high (R7.4).
    """

    def __init__(
        self,
        mesh: FEAMesh,
        bcs: BoundaryConditions,
        load_case: LoadCase,
        n_modes: int = 5,
        eigensolver: Optional[SolveBucklingEigenproblem] = None,
        linear_solver: Optional[LinearSystemSolver] = None,
        assembler: Optional[GlobalAssembler] = None,
        eliminator: Optional[ConstraintEliminator] = None,
        pressure: str = "dead",
        extra_geometric_stiffness: Optional[Callable[[SolutionResult], Any]] = None,
    ):
        if pressure not in ("dead", "follower"):
            raise ValueError("pressure must be 'dead' or 'follower'")
        self.pressure = pressure
        self.extra_geometric_stiffness = extra_geometric_stiffness
        self.mesh, self.bcs, self.load_case = mesh, bcs, load_case
        self.eigensolver = eigensolver or SolveBucklingEigenproblem(n_modes)
        self.linear_solver = linear_solver or default_linear_solver()
        self.assembler = assembler or GlobalAssembler()
        self.eliminator = eliminator or ConstraintEliminator()
        self._results: Optional[LinearBucklingResults] = None

    def execute(self) -> "LinearBucklingRunner":
        mesh, bcs, d = self.mesh, self.bcs, StaticDiagnostics()
        with _Timer(d, "assemble"):
            system = AssembleGlobalSystem(mesh, bcs, self.assembler).run()
        with _Timer(d, "constrain"):
            constrained = ConstrainGlobalSystem(mesh, bcs, self.eliminator).run(system)
        with _Timer(d, "reduce"):
            reduced = ReduceConstrainedSystem().run(constrained)
        solver = SolveReducedSystem(self.linear_solver)
        with _Timer(d, "factorise"):
            factorised = solver.factorise(reduced)
        with _Timer(d, "assemble_loads"):
            F = AssembleLoadVector(mesh, self.assembler).run(self.load_case)
        with _Timer(d, "solve"):
            U = ReconstructGlobalField().run(reduced, solver.solve(factorised, F))
        info = {"n_dof": mesh.n_dof, "n_free": constrained.n_free, "linear_solver": self.linear_solver.name}
        with _Timer(d, "primary_results"):
            reference = ComputePrimaryResults(mesh, system).run(U, F, self.load_case, 0.0, info)
        with _Timer(d, "assemble_geometric"), stage("shell_fem", "geometric_stiffness") as rec:
            geometric = AssembleGeometricStiffness(mesh, self.assembler.sparse).run(reference)
            if self.pressure == "follower":
                geometric = self._with_load_stiffness(geometric)
            if self.extra_geometric_stiffness is not None:
                geometric = self._with_extra(geometric, self.extra_geometric_stiffness(reference))
            rec.set("elements", int(mesh.n_elements))
            rec.set("nonzeros", _nonzeros(geometric.K_g))
        with _Timer(d, "eigen"), stage("shell_fem", "eigen_solve") as rec:
            state = self.eigensolver.run(factorised, geometric)
            rec.set("modes", int(state.n_modes))
        with _Timer(d, "modes"):
            modes = ComputeBucklingModes(mesh).run(reduced, state)
        d.n_dof, d.n_free, d.linear_solver = mesh.n_dof, constrained.n_free, self.linear_solver.name
        self._results = LinearBucklingResults(modes, reference, d, state.method)
        return self

    def _with_load_stiffness(self, geometric: Any) -> Any:
        """K_g less the symmetric part of the follower pressure's load stiffness."""
        follower = AssembleFollowerPressure(self.mesh, self.load_case)
        if not follower.active:
            return geometric
        K_p: Any = follower.run(NonlinearState.undeformed(self.mesh))[1]
        if not self.assembler.sparse and hasattr(K_p, "toarray"):
            K_p = K_p.toarray()
        return replace(geometric, K_g=geometric.K_g - 0.5 * (K_p + K_p.T))

    def _with_extra(self, geometric: Any, extra: Any) -> Any:
        """K_g plus the caller's geometric stiffness, checked for shape."""
        n = self.mesh.n_dof
        if getattr(extra, "shape", None) != (n, n):
            raise ValueError(f"extra_geometric_stiffness must return a ({n}, {n}) matrix, "
                             f"got {getattr(extra, 'shape', type(extra).__name__)}")
        if not self.assembler.sparse and hasattr(extra, "toarray"):
            extra = extra.toarray()
        return replace(geometric, K_g=geometric.K_g + extra)

    def get_results(self) -> LinearBucklingResults:
        if self._results is None:
            raise RuntimeError("Call execute() before get_results()")
        return self._results
