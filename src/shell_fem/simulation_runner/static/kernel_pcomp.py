"""Native static solve of a kernel shell mesh from one PCOMP per element.

The mesh and the assignment are built by ``KernelMeshBladeBuilder`` in
``pre_processing``. This runner only sequences that build and the static solve.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, Sequence

import numpy as np

from laminate_constitutive_model.laminate_kinematics import KinematicModel

from shell_fem.pre_processing.mesh_library.blade_kernel_mesh import PcompAssignment


@dataclass
class PcompCaseResult:
    """One load case of :func:`solve_kernel_pcomp`: the nodal displacements of the static solve.

    ``displacements`` maps node id to its displacement vector; ``info`` holds the solve
    time and the solver's diagnostics. A result is only returned for a solve that
    succeeded, so ``ok`` is always true (kept for code written against ``KernelResult``).
    """

    displacements: Dict[int, np.ndarray] = field(default_factory=dict)
    info: Dict[str, object] = field(default_factory=dict)
    solver: str = "native"

    @property
    def ok(self) -> bool:
        return True


def solve_kernel_pcomp(shell_mesh, assignments: Sequence[PcompAssignment], boundary_conditions,
                       load_cases, kinematics: KinematicModel | None = None, material_axes=None,
                       **element_options):
    """Solve the kernel shell mesh with the given PCOMP assignment.

    Returns ``(blade, results)``. ``results`` is one :class:`PcompCaseResult`
    per load case, from the native static solver. One factorisation serves every case.
    """
    from laminate_constitutive_model.laminate_kinematics import FSDTModel

    from shell_fem.pre_processing.load_library.load_case import LoadCase
    from shell_fem.pre_processing.mesh_library.blade_kernel_mesh import KernelMeshBladeBuilder
    from shell_fem.simulation_runner.static.linear_static_simulation import StructuralGlobalSolver

    if isinstance(load_cases, LoadCase):
        cases = [load_cases]
    else:
        cases = list(load_cases)
    if not cases:
        raise ValueError("solve_kernel_pcomp needs at least one load case")
    blade = KernelMeshBladeBuilder(shell_mesh).build_pcomp(
        assignments, FSDTModel() if kinematics is None else kinematics,
        material_axes=material_axes, **element_options)
    solutions = StructuralGlobalSolver().solve_many(blade.mesh, boundary_conditions, cases)
    results = [
        PcompCaseResult(sol.displacement_map(), {"solve_time": sol.solve_time, **sol.info})
        for sol in solutions
    ]
    return blade, results


__all__ = ["PcompCaseResult", "solve_kernel_pcomp"]
