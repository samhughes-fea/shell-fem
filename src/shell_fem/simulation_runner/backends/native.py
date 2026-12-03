"""Adapter over the in-house solver pipeline."""

from __future__ import annotations

from typing import Dict, Optional

import numpy as np

from shell_fem.verification.benchmark_stress import ThicknessProfile
from shell_fem.simulation_runner.buckling.linear_buckling_simulation import LinearBucklingRunner
from shell_fem.simulation_runner.static.linear_static_simulation import StructuralGlobalSolver
from shell_fem.processing.static.results.stress_recovery import ExactStressRecoverer, StressRecoverer
from .base import GLOBAL_COMPONENTS, MATERIAL_COMPONENTS, AnalysisModel, FEAKernel, KernelResult, KernelStatus, gauss2_heights, normalised_shape


class NativePythonKernelAdapter(FEAKernel):
    """Adapter over ``StructuralGlobalSolver`` and a ``StressRecoverer``.

    ``model.buckling_modes`` > 0 also runs ``LinearBucklingRunner`` on the load case.
    """

    name = "native"

    def __init__(self, solver: Optional[StructuralGlobalSolver] = None, recoverer: Optional[StressRecoverer] = None):
        self.solver = solver or StructuralGlobalSolver()
        self.recoverer = recoverer or ExactStressRecoverer()

    def _execute(self, model: AnalysisModel) -> KernelResult:
        solution = self.solver.solve(model.mesh, model.boundary_conditions, model.load_case)
        profiles: Dict[int, Dict[str, ThicknessProfile]] = {}
        for eid in model.monitor_elements:
            element = model.mesh.element(eid)
            u_e = solution.element_displacements(eid)
            state = model.load_case.state_for(eid)
            z_g = gauss2_heights(element.laminate)
            points = self.recoverer.at_heights(element, u_e, z_g, state=state)
            glob = np.array([[*p.stress_global, *p.shear_global] for p in points])
            mids = self.recoverer.ply_midplane_states(element, u_e, state=state)
            mat = np.array([[*p.stress_material, *p.shear_material] for p in mids])
            mat_g = np.array([[*p.stress_material, *p.shear_material] for p in points])
            profiles[eid] = {
                "global": ThicknessProfile(eid, z_g, glob, GLOBAL_COMPONENTS, "global", self.name),
                "material": ThicknessProfile(eid, z_g, mat_g, MATERIAL_COMPONENTS, "material", self.name),
                "material_midply": ThicknessProfile(
                    eid, element.laminate.ply_midplanes(), mat, MATERIAL_COMPONENTS, "material", self.name
                ),
            }
        result = KernelResult(
            self.name,
            KernelStatus.SUCCESS,
            displacements=solution.displacement_map(),
            stress_profiles=profiles,
            info={"solve_time": solution.solve_time, **solution.info},
        )
        if model.buckling_modes > 0:
            mesh = model.mesh
            buckling = LinearBucklingRunner(mesh, model.boundary_conditions, model.load_case,
                                            n_modes=model.buckling_modes).execute().get_results()
            result.buckling_factors = buckling.load_factors
            result.buckling_shapes = [
                normalised_shape(dict(zip(mesh.node_ids, mode.displacement_array()[:, :3]))) for mode in buckling
            ]
        return result
