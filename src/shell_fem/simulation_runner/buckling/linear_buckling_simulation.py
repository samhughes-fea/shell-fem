"""Linear buckling simulation runner.

The runner sequences the static and buckling stages and owns their results; it
does no mechanics itself:

    AssembleGlobalSystem -> ConstrainGlobalSystem -> ReduceConstrainedSystem
    -> SolveReducedSystem (factorise once)
    -> AssembleLoadVector -> SolveReducedSystem.solve -> ReconstructGlobalField
    -> ComputePrimaryResults                      (the reference static solution)
    -> AssembleGeometricStiffness                 (K_g of its membrane prestress)
    -> SolveBucklingEigenproblem                  (K_r phi = lambda (-K_g,r) phi)
    -> ComputeBucklingModes

``linear_buckling(mesh, bcs, load_case, n_modes=1)`` runs this runner and returns its
positive load factors with full-system modes and per-element mode energy. The
geometric stiffness and the eigen-solve are reported on the ``blade.stage`` logger
as ``geometric_stiffness`` and ``eigen_solve``.

The load factor of a mode multiplies the whole reference load case. Loads that
should not scale (a dead weight under a varying wind load, say) need a nonlinear
or a two-step analysis, which this runner does not do. Post-buckling of panels
and webs is scoped in ``GeometricNonlinearRunner`` (Newton and follower
pressure are still missing; ``K_g`` here is the linear-buckling matrix only).
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass
from typing import Iterator, List, Optional

import numpy as np

from shell_fem.pre_processing import BoundaryConditions, FEAMesh, LoadCase, ModelChecker
from shell_fem.processing import (
    AssembleGeometricStiffness,
    AssembleGlobalSystem,
    AssembleLoadVector,
    BucklingMode,
    ComputeBucklingModes,
    ComputePrimaryResults,
    ConstrainGlobalSystem,
    ConstraintEliminator,
    default_linear_solver,
    GlobalAssembler,
    LinearSystemSolver,
    ReconstructGlobalField,
    ReduceConstrainedSystem,
    SolutionResult,
    SolveBucklingEigenproblem,
    SolveReducedSystem,
    stage,
)
from shell_fem.simulation_runner.static import PhaseTimer, StaticDiagnostics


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
    buckling problem uses the same constraints. ``execute`` warns when shell elements use a
    fixed FSDT shear factor on a wall with a soft core, whose buckling load it overstates.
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
    ):
        self.mesh, self.bcs, self.load_case = mesh, bcs, load_case
        self.eigensolver = eigensolver or SolveBucklingEigenproblem(n_modes)
        self.linear_solver = linear_solver or default_linear_solver()
        self.assembler = assembler or GlobalAssembler()
        self.eliminator = eliminator or ConstraintEliminator()
        self._results: Optional[LinearBucklingResults] = None

    def execute(self) -> "LinearBucklingRunner":
        mesh, bcs, d = self.mesh, self.bcs, StaticDiagnostics()
        soft = ModelChecker().soft_core_issue(mesh)
        if soft is not None:
            warnings.warn(f"{soft.message} ({len(soft.element_ids)} elements, first {soft.element_ids[0]})",
                          UserWarning, stacklevel=2)
        with PhaseTimer(d, "assemble"):
            system = AssembleGlobalSystem(mesh, bcs, self.assembler).run()
        with PhaseTimer(d, "constrain"):
            constrained = ConstrainGlobalSystem(mesh, bcs, self.eliminator).run(system)
        with PhaseTimer(d, "reduce"):
            reduced = ReduceConstrainedSystem().run(constrained)
        solver = SolveReducedSystem(self.linear_solver)
        with PhaseTimer(d, "factorise"):
            factorised = solver.factorise(reduced)
        with PhaseTimer(d, "assemble_loads"):
            F = AssembleLoadVector(mesh, self.assembler).run(self.load_case)
        with PhaseTimer(d, "solve"):
            U = ReconstructGlobalField().run(reduced, solver.solve(factorised, F))
        info = {"n_dof": mesh.n_dof, "n_free": constrained.n_free, "linear_solver": self.linear_solver.name}
        with PhaseTimer(d, "primary_results"):
            reference = ComputePrimaryResults(mesh, system).run(U, F, self.load_case, 0.0, info)
        with PhaseTimer(d, "assemble_geometric"), stage("shell_fem", "geometric_stiffness") as rec:
            geometric = AssembleGeometricStiffness(mesh, self.assembler.sparse).run(reference)
            rec.set("elements", int(mesh.n_elements))
            rec.set("nonzeros", _nonzeros(geometric.K_g))
        with PhaseTimer(d, "eigen"), stage("shell_fem", "eigen_solve") as rec:
            state = self.eigensolver.run(factorised, geometric)
            rec.set("modes", int(state.n_modes))
        with PhaseTimer(d, "modes"):
            modes = ComputeBucklingModes(mesh).run(reduced, state)
        d.n_dof, d.n_free, d.linear_solver = mesh.n_dof, constrained.n_free, self.linear_solver.name
        self._results = LinearBucklingResults(modes, reference, d, state.method)
        return self

    def get_results(self) -> LinearBucklingResults:
        if self._results is None:
            raise RuntimeError("Call execute() before get_results()")
        return self._results
