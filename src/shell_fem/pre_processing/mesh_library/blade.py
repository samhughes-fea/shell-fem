"""Blade and wing shell models on the geometry kernel's shell mesh.

The blade mesh is the geometry kernel's (its decision 0005):
``BladeBuilder.from_shell_mesh`` takes an ``implicit_geometry_kernel.mesh.ShellMesh``
(``shell_mesh(geometry, h=...)``), or its curved second-order version
(``quadratic_shell_mesh(shell_mesh(geometry, h=...), geometry)``, kernel decision
0021), and builds the shell model on the kernel's nodes with no remeshing (see
``blade_kernel_mesh``). The result is a ``BladeMesh``: the ``FEAMesh`` and its named
node and element sets.

Axes are the kernel's: z runs along the span, x along the chord (leading edge to
trailing edge) and y through the thickness (suction side positive), with the pitch
axis at x = 0. Skin nodes lie on the skin mid-surface; skin normals point out of the
section and web normals to the trailing edge.

The station mesher (``BladeBuilder(stations, regions, webs, ...)``) and
``BladeBuilder.from_geometry`` were removed in 0.3.0 (``docs/conventions/DEPRECATED.md``).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

import numpy as np

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from implicit_geometry_kernel import Station
    from shell_fem.pre_processing.containers.mesh import FEAMesh
    from shell_fem.pre_processing.mesh_library.blade_kernel_mesh import KernelMeshBladeBuilder


@dataclass
class BladeMesh:
    """The mesh, its named sets and the kernel mesh it was built on."""

    mesh: "FEAMesh"  # noqa: F821
    node_sets: Dict[str, List[int]] = field(default_factory=dict)
    element_sets: Dict[str, List[int]] = field(default_factory=dict)
    stations: Tuple[Station, ...] = ()
    span_positions: np.ndarray = field(default_factory=lambda: np.zeros(0))  # element-edge sections
    # the BladeGeometry the kernel mesh was cut from, when the builder was given it
    geometry: Optional[object] = field(default=None, repr=False, compare=False)
    # the kernel ShellMesh this model was built on
    shell_mesh: Optional[object] = field(default=None, repr=False, compare=False)
    # shell element ids created from each kernel element, in kernel order
    source_elements: Tuple[Tuple[int, ...], ...] = ()

    @property
    def surface(self) -> str:
        """``"mid"``: the kernel meshes the skins on their mid-surface."""
        return "mid"

    def nodes(self, name: str) -> List[int]:
        try:
            return self.node_sets[name]
        except KeyError as exc:
            raise KeyError(f"No node set '{name}'. Available: {', '.join(self.node_sets)}") from exc

    def elements(self, name: str) -> List[int]:
        try:
            return self.element_sets[name]
        except KeyError as exc:
            raise KeyError(f"No element set '{name}'. Available: {', '.join(self.element_sets)}") from exc

    def section_nodes(self, z: float, tol: float = 1e-9) -> List[int]:
        """Nodes of the cross-section at span position ``z`` (a mesh section)."""
        return [n for n in self.node_sets["all"] if abs(self.mesh.node_coordinates(n)[2] - z) <= tol]


class BladeBuilder:
    """Shell model of a blade or wing on the geometry kernel's shell mesh.

    Use ``BladeBuilder.from_shell_mesh(shell_mesh, geometry, exclude=...)``. Its own
    station mesher was removed in 0.3.0: the blade mesh is the kernel's.
    """

    def __init__(self, *args, **kwargs):
        raise TypeError(
            "BladeBuilder's station mesher was removed in shell-fem 0.3.0: the blade mesh is the geometry "
            "kernel's. Use BladeBuilder.from_shell_mesh(implicit_geometry_kernel.mesh.shell_mesh(geometry, h=...)), "
            "or quadratic_shell_mesh(...) of it for curved 8-node quads (docs/conventions/DEPRECATED.md)")

    @staticmethod
    def from_shell_mesh(shell_mesh, geometry=None, material_axis=(0.0, 0.0, 1.0),
                        exclude=(), kirchhoff=False) -> "KernelMeshBladeBuilder":  # noqa: F821
        """Use the geometry kernel's own ``ShellMesh`` (``implicit_geometry_kernel.mesh.shell_mesh``).

        See ``KernelMeshBladeBuilder``: kernel quads become ``quad4`` elements and rib and
        tip polygons ``tri3`` fans, on the kernel's nodes, with no remeshing. The kernel's
        curved mesh (``implicit_geometry_kernel.mesh.quadratic_shell_mesh(mesh, geometry)``)
        gives ``quad8_curved`` and ``tri6`` elements instead.
        ``build`` looks laminates up by label. ``build_pcomp`` takes one PCOMP per kernel
        element, including the cap offset ``eccentricity / thickness``.
        ``exclude=("tip_closure",)`` leaves the kernel's tip closure out, for an
        open-ended segment. ``kirchhoff=True`` takes the linear mesh as ``quad4_dkq`` and
        ``tri3_dkt`` elements (with ``CLPTModel()``).
        """
        from shell_fem.pre_processing.mesh_library.blade_kernel_mesh import KernelMeshBladeBuilder

        return KernelMeshBladeBuilder(shell_mesh, geometry, material_axis, exclude, kirchhoff)


__all__ = ["BladeBuilder", "BladeMesh"]

_KERNEL_NAMES = ("Airfoil", "Station")


def __getattr__(name: str):
    """``Airfoil`` and ``Station`` are the geometry kernel's: re-exported here until 0.4.0."""
    if name in _KERNEL_NAMES:
        import warnings

        warnings.warn(
            f"shell_fem's {name} is implicit_geometry_kernel.{name}; import it from "
            "implicit_geometry_kernel. The re-export is removed in shell-fem 0.4.0.",
            DeprecationWarning, stacklevel=2)
        import implicit_geometry_kernel

        return getattr(implicit_geometry_kernel, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
