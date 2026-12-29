"""Geometric nonlinearity: Newton equilibrium with corotational shells.

``NewtonEquilibrium`` iterates one load increment on the current configuration,
with the internal force and consistent tangent of ``AssembleTangentSystem``
(element-independent corotational shells: large displacements and rotations,
small strains). ``GeometricNonlinearRunner`` steps the load; ``ArcLengthEquilibrium``
takes one Crisfield arc-length step for ``ArcLengthRunner``. ``AssembleFollowerPressure``
adds a pressure along the current normal; ``geometric_nonlinearity_scope`` lists what is missing.
``ModalImperfection`` seeds a geometric imperfection from linear buckling modes.
"""

# A name imported ``as`` itself is for shell_fem.processing only: a solve step or the scope
# inventory, not a public name.
from shell_fem.processing.nonlinear.arc_length import (
    ArcLengthEquilibrium as ArcLengthEquilibrium,
    ArcLengthIncrement,
    TangentFactor,
    factor_tangent,
)
from shell_fem.processing.nonlinear.corotational import CorotationalShell, best_fit_rotation
from shell_fem.processing.nonlinear.imperfections import Imperfection, ModalImperfection, perturbed_mesh
from shell_fem.processing.nonlinear.operations import (
    AssembleFollowerPressure as AssembleFollowerPressure,
    AssembleTangentSystem as AssembleTangentSystem,
    FollowerLoad,
    NewtonEquilibrium,
    NewtonIncrement,
    NonlinearConvergenceError,
    NonlinearState,
    with_follower as with_follower,
    without_pressure as without_pressure,
)
from shell_fem.processing.nonlinear.scope import (
    GeometricNonlinearityNotImplemented,
    GeometricNonlinearityScope as GeometricNonlinearityScope,
    geometric_nonlinearity_scope as geometric_nonlinearity_scope,
)

__all__ = [
    "ArcLengthIncrement",
    "CorotationalShell",
    "GeometricNonlinearityNotImplemented",
    "Imperfection",
    "FollowerLoad",
    "ModalImperfection",
    "NewtonEquilibrium",
    "NewtonIncrement",
    "NonlinearConvergenceError",
    "NonlinearState",
    "TangentFactor",
    "best_fit_rotation",
    "factor_tangent",
    "perturbed_mesh",
]
