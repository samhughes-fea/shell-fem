"""Mesh builders: flat plates, cylindrical panels, Gmsh meshes and blades.

``blade_kernel_mesh`` builds on the geometry kernel's own shell mesh.
"""

from shell_fem.pre_processing.mesh_library.blade import BladeBuilder, BladeMesh
from shell_fem.pre_processing.mesh_library.blade_kernel_mesh import KernelMeshBladeBuilder, PcompAssignment
from shell_fem.pre_processing.mesh_library.blade_section import BladeSection, SectionSegment
from shell_fem.pre_processing.mesh_library.builders import (
    CylindricalPanelBuilder,
    NamedMesh,
    RectangularPlateBuilder,
    structured_mesh,
)
from shell_fem.pre_processing.mesh_library.gmsh import (
    CircularHole,
    GmshMesh,
    GmshMeshImporter,
    GmshPlateBuilder,
    GmshSession,
    GmshUnavailableError,
    UnsupportedMeshError,
)

__all__ = [
    "BladeBuilder",
    "BladeMesh",
    "BladeSection",
    "CircularHole",
    "CylindricalPanelBuilder",
    "GmshMesh",
    "GmshMeshImporter",
    "GmshPlateBuilder",
    "GmshSession",
    "GmshUnavailableError",
    "KernelMeshBladeBuilder",
    "NamedMesh",
    "PcompAssignment",
    "RectangularPlateBuilder",
    "SectionSegment",
    "UnsupportedMeshError",
    "structured_mesh",
]
