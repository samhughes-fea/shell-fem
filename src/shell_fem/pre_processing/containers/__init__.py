"""Model containers: the mesh and its boundary conditions."""

from shell_fem.pre_processing.containers.boundary_conditions import BoundaryConditions, LinearConstraint
from shell_fem.pre_processing.containers.mesh import DOF, EnrichedDOF, FEAMesh

__all__ = [
    "BoundaryConditions",
    "DOF",
    "EnrichedDOF",
    "FEAMesh",
    "LinearConstraint",
]
