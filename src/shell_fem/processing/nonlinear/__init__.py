"""Geometric nonlinearity: Newton equilibrium with corotational shells.

``NewtonEquilibrium`` iterates one load increment on the current configuration,
with the internal force and consistent tangent of ``AssembleTangentSystem``
(element-independent corotational shells: large displacements and rotations,
small strains). ``GeometricNonlinearRunner`` steps the load. Follower pressure and
arc-length are not implemented; ``geometric_nonlinearity_scope`` lists the gap.
``ModalImperfection`` seeds a geometric imperfection from linear buckling modes.
"""

from shell_fem.processing.nonlinear.corotational import CorotationalShell, best_fit_rotation
from shell_fem.processing.nonlinear.imperfections import Imperfection, ModalImperfection, perturbed_mesh
from shell_fem.processing.nonlinear.operations import (
    AssembleFollowerPressure,
    AssembleTangentSystem,
    NewtonEquilibrium,
    NewtonIncrement,
    NonlinearConvergenceError,
    NonlinearState,
)
from shell_fem.processing.nonlinear.scope import (
    GeometricNonlinearityNotImplemented,
    GeometricNonlinearityScope,
    geometric_nonlinearity_scope,
)

__all__ = [
    "AssembleFollowerPressure",
    "AssembleTangentSystem",
    "CorotationalShell",
    "GeometricNonlinearityNotImplemented",
    "GeometricNonlinearityScope",
    "Imperfection",
    "ModalImperfection",
    "NewtonEquilibrium",
    "NewtonIncrement",
    "NonlinearConvergenceError",
    "NonlinearState",
    "best_fit_rotation",
    "geometric_nonlinearity_scope",
    "perturbed_mesh",
]
