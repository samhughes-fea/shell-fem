"""Linear buckling of a shell mesh under one reference load.

A thin call over ``LinearBucklingRunner``: the static solve supplies the prestress,
and the load factors multiply that reference load. The solve does not rebuild the
mesh and does not assemble a rotor.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from shell_fem.pre_processing.containers.boundary_conditions import BoundaryConditions
from shell_fem.pre_processing.load_library.load_case import LoadCase
from shell_fem.processing.buckling.eigen import SolveBucklingEigenproblem
from shell_fem.processing.eigenpairs import element_mode_energy
from shell_fem.processing.stage_log import stage
from shell_fem.simulation_runner.buckling.linear_buckling_simulation import LinearBucklingRunner
from shell_fem.simulation_runner.shell_mesh import as_shell_mesh


@dataclass(frozen=True)
class BucklingResult:
    """Linear buckling of one reference load.

    ``load_factors`` are the positive multipliers of ``load_case``, ascending,
    so the critical load is the first factor times the reference load.
    ``modes`` has shape (n_dof, n_modes). Each column is a full displacement
    vector scaled so its largest absolute component is 1.
    ``element_energy`` is 1/2 φ_e^T K_e φ_e per shell element per mode, in
    ``element_ids`` order.
    """

    load_factors: np.ndarray
    modes: np.ndarray
    load_case: str
    element_ids: np.ndarray
    element_energy: np.ndarray

    def __len__(self) -> int:
        return int(self.load_factors.size)


def linear_buckling(mesh, bcs: BoundaryConditions, load_case: LoadCase, n_modes: int = 1,
                    pressure: str = "dead") -> BucklingResult:
    """Buckling load factors of a shell mesh under ``load_case``.

    ``mesh`` is an ``FEAMesh`` or a blade mesh (its ``.mesh`` is used). The
    reference load is solved linearly, its membrane forces form the geometric
    stiffness, and (K + λ Kg) φ = 0 supplies the factors. ``n_modes`` is how
    many positive factors to return, lowest first. ``pressure="follower"`` lets the
    pressure turn with the surface (``LinearBucklingRunner``); by default it is dead.
    """
    with stage("shell_fem", "shell_buckling"):
        return _linear_buckling(mesh, bcs, load_case, n_modes, pressure)


def _linear_buckling(mesh, bcs: BoundaryConditions, load_case: LoadCase, n_modes: int,
                     pressure: str) -> BucklingResult:
    shell = as_shell_mesh(mesh)
    eigen = SolveBucklingEigenproblem(n_modes)
    results = LinearBucklingRunner(shell, bcs, load_case, eigensolver=eigen, pressure=pressure).execute().get_results()
    if len(results) < n_modes:
        raise ValueError(f"only {len(results)} positive buckling factors; requested {n_modes}")
    modes = np.column_stack([m.displacements for m in results]) if len(results) else np.zeros((shell.n_dof, 0))
    for j in range(modes.shape[1]):
        modes[:, j] /= modes[np.argmax(np.abs(modes[:, j])), j]
    ids, energy = element_mode_energy(shell, modes)
    return BucklingResult(results.load_factors, modes, load_case.name, ids, energy)
