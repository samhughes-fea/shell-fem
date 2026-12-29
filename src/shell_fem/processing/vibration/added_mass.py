"""Assemble the added mass in water: labelled strip-heave on shells, or matrices on whole sections.

Default vibration leaves this stage out. Pass a ``StripHeaveAddedMass`` to
``vibration_modes`` to add ``M_a`` after structural ``M``. Layered solids
contribute zeros: strip theory is a surface (shell) model. A ``SectionAddedMass`` stays a
low-rank term beside the sparse ``M``.
"""

from __future__ import annotations

from typing import Optional

import numpy as np

from shell_fem.pre_processing import (
    element_added_mass_matrix, FEAMesh, section_motion_rows, SectionAddedMass, ShellElement, StripHeaveAddedMass)
from shell_fem.processing.eigenpairs import LowRankMass
from shell_fem.processing.static import GlobalAssembler, HAVE_SCIPY, scipy_sparse


def add_section_added_mass(mesh: FEAMesh, mass, model: SectionAddedMass) -> LowRankMass:
    """``mass`` with the added mass that acts on the sections' heave, pitch and motion along the chord."""
    rows, pitch_rows, edge_rows = section_motion_rows(mesh, model)
    inner = model.heave_kg
    along_chord = None if model.edgewise_kg_m is None else model.edgewise_kg()
    for more, matrix in ((pitch_rows, model.pitch_kg_m2), (edge_rows, along_chord)):
        if matrix is not None:
            beside = np.zeros((len(inner), len(matrix)))
            rows, inner = np.vstack([rows, more]), np.block([[inner, beside], [beside.T, matrix]])
    return LowRankMass(mass, scipy_sparse.csr_matrix(rows) if HAVE_SCIPY else rows, inner)


class AssembleAddedMassMatrix:
    """Stage: consistent ``M_a`` of every shell from the labelled strip-heave model."""

    def __init__(
        self,
        mesh: FEAMesh,
        model: StripHeaveAddedMass,
        assembler: Optional[GlobalAssembler] = None,
    ):
        if not isinstance(model, StripHeaveAddedMass):
            raise TypeError(
                f"added_mass must be StripHeaveAddedMass (labelled strip_heave) or SectionAddedMass; got {type(model)!r}"
            )
        self.mesh = mesh
        self.model = model
        self.assembler = assembler or GlobalAssembler()

    def run(self):
        def matrix(element):
            if isinstance(element, ShellElement):
                return element_added_mass_matrix(element, self.model)
            return np.zeros((element.n_dof, element.n_dof))

        return self.assembler.scatter_element_matrices(self.mesh, matrix)
