"""Vibration stages: mass matrix, then the smallest natural frequencies."""

from __future__ import annotations

from typing import Optional, Tuple

import numpy as np

from shell_fem.pre_processing.containers.boundary_conditions import BoundaryConditions
from shell_fem.pre_processing.containers.mesh import FEAMesh
from shell_fem.processing.eigenpairs import expand_modes, reduce_matrices, vibration_eigenpairs
from shell_fem.processing.static.operations.assembly import GlobalAssembler


def rigid_body_displacements(mesh: FEAMesh) -> np.ndarray:
    """(n_dof, 6) rigid translations and rotations about the origin.

    Columns are UX, UY, UZ, RX, RY, RZ. Enrichment amplitudes stay at zero.
    """
    r = np.zeros((mesh.n_dof, 6))
    idx = mesh.standard_dof_indices()
    xyz = mesh.coordinates_array()
    r[idx[:, 0], 0] = 1.0
    r[idx[:, 1], 1] = 1.0
    r[idx[:, 2], 2] = 1.0
    r[idx[:, 1], 3] = -xyz[:, 2]
    r[idx[:, 2], 3] = xyz[:, 1]
    r[idx[:, 3], 3] = 1.0
    r[idx[:, 0], 4] = xyz[:, 2]
    r[idx[:, 2], 4] = -xyz[:, 0]
    r[idx[:, 4], 4] = 1.0
    r[idx[:, 0], 5] = -xyz[:, 1]
    r[idx[:, 1], 5] = xyz[:, 0]
    r[idx[:, 5], 5] = 1.0
    return r


def modal_mass_metrics(mesh: FEAMesh, modes: np.ndarray, mass) -> Tuple[np.ndarray, np.ndarray]:
    """Generalised mass φ^T M φ and mass participation φ^T M r for each mode.

    ``participation`` has shape (n_modes, 6) in the order UX, UY, UZ, RX, RY, RZ
    about the origin. Modes that are mass-normalised have generalised mass 1.
    """
    modes = np.asarray(modes, dtype=float)
    generalised = np.einsum("ij,ij->j", modes, mass @ modes)
    participation = modes.T @ (mass @ rigid_body_displacements(mesh))
    return generalised, participation


MASS_MATRICES = ("consistent", "lumped")


def hrz_lumped(mass: np.ndarray, dofs_per_node: int) -> np.ndarray:
    """Diagonal (HRZ) lumping of an element mass matrix ordered node by node.

    For each degree-of-freedom kind (the same position in every node's block) the
    diagonal terms are kept and scaled so that they sum to the kind's total, the sum
    of every term of the consistent matrix that couples two degrees of freedom of
    that kind. For a translation that total is the element's mass, so the lumped
    matrix carries the same mass as the consistent one and every term stays
    positive, also on the mid-side nodes of the quadratic elements (Hinton, Rock and
    Zienkiewicz 1976). Couplings between kinds, such as the offset of an
    unsymmetric laminate, are dropped.
    """
    mass = np.asarray(mass, dtype=float)
    lumped = np.zeros(mass.shape[0])
    for kind in range(dofs_per_node):
        idx = np.arange(kind, mass.shape[0], dofs_per_node)
        diagonal = np.diag(mass)[idx]
        if diagonal.sum() > 0.0:
            lumped[idx] = diagonal * (mass[np.ix_(idx, idx)].sum() / diagonal.sum())
    return np.diag(lumped)


def lumped_mass_matrix(element) -> np.ndarray:
    """HRZ-lumped mass of one element in global DOFs.

    A shell is lumped in its local axes (translations, rotations, enrichment
    amplitudes) and then turned to the global axes, so each node keeps the same
    translational mass in every direction. A layered solid is lumped on its three
    translations.
    """
    if hasattr(element, "local_mass_matrix"):
        T = element.transformation
        return T.T @ hrz_lumped(element.local_mass_matrix(), element.dofs_per_node) @ T
    return hrz_lumped(element.mass_matrix(), element.dofs_per_node)


class AssembleMassMatrix:
    """Stage: mass of every shell and layered solid, consistent (default) or HRZ-lumped."""

    def __init__(self, mesh: FEAMesh, assembler: Optional[GlobalAssembler] = None, matrix: str = "consistent"):
        if matrix not in MASS_MATRICES:
            raise ValueError(f"mass matrix must be one of {MASS_MATRICES}, got {matrix!r}")
        self.mesh = mesh
        self.assembler = assembler or GlobalAssembler()
        self.matrix = matrix

    def run(self):
        element_mass = lumped_mass_matrix if self.matrix == "lumped" else (lambda element: element.mass_matrix())
        return self.assembler.scatter_element_matrices(self.mesh, element_mass)


class SolveVibrationEigenproblem:
    """Stage: K φ = ω² M φ on the free degrees of freedom.

    Returns angular frequencies (rad/s) and full-system mode shapes
    (n_dof, n_modes), mass-normalised and ordered by increasing frequency.
    """

    def __init__(self, mesh: FEAMesh, bcs: BoundaryConditions, n_modes: int = 6):
        self.mesh = mesh
        self.bcs = bcs
        self.n_modes = n_modes

    def run(self, K, M, prestressed: bool = False) -> Tuple[np.ndarray, np.ndarray]:
        """``prestressed``: K holds a geometric stiffness (see ``vibration_eigenpairs``)."""
        T, (K_r, M_r), _ = reduce_matrices(self.mesh, self.bcs, K, M)
        omega, reduced = vibration_eigenpairs(K_r, M_r, self.n_modes, prestressed)
        return omega, expand_modes(T, reduced)
