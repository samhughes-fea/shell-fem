"""Blade vibration: consistent or lumped mass and the shell eigenproblem.

``rotating`` holds the stages for a structure that spins as a whole about a fixed axis
(centrifugal prestress, spin softening, Coriolis). The modes are the shell model's. A
rotor, hub or shaft is not assembled here.
Labelled strip-heave added mass is optional; the default path does not assemble it.
"""

from shell_fem.processing.vibration.added_mass import AssembleAddedMassMatrix, add_section_added_mass
from shell_fem.processing.vibration.operations import (
    MASS_MATRICES,
    AssembleMassMatrix,
    SolveVibrationEigenproblem,
    hrz_lumped,
    lumped_mass_matrix,
    modal_mass_metrics,
    rigid_body_displacements,
)
from shell_fem.processing.vibration.rotating import (
    AssembleRotatingSystem,
    DeformedRotatingSystem,
    RotatingSystem,
    gyroscopic_eigenpairs,
    whirl_ratio,
)

__all__ = [
    "AssembleAddedMassMatrix",
    "AssembleMassMatrix",
    "AssembleRotatingSystem",
    "DeformedRotatingSystem",
    "MASS_MATRICES",
    "RotatingSystem",
    "SolveVibrationEigenproblem",
    "add_section_added_mass",
    "gyroscopic_eigenpairs",
    "hrz_lumped",
    "lumped_mass_matrix",
    "modal_mass_metrics",
    "rigid_body_displacements",
    "whirl_ratio",
]
