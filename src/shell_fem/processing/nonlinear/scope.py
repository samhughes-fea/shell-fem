"""What geometric nonlinearity exists, and what post-buckling still needs.

Linear statics (``K u = F``), linear buckling (``(K + λ K_g) φ = 0``) and a
geometrically nonlinear static solve exist. The nonlinear solve is full Newton on
the current configuration with an element-independent corotational formulation of
every shell element (large displacements and rotations, small strains), under load
or displacement control.

Imperfections are seeded from linear buckling modes (``ModalImperfection``),
``ArcLengthRunner`` follows paths through limit points and snap-back, and a pressure
can follow the deformed surface (``AssembleFollowerPressure``). Large strains, layered
solids and enriched kinematics are still outside the nonlinear solve; they are named
here so they stay testable.
"""

from __future__ import annotations

from dataclasses import dataclass


class GeometricNonlinearityNotImplemented(NotImplementedError):
    """Raised when a geometrically nonlinear stage that does not exist yet is called.

    See ``geometric_nonlinearity_scope`` for what exists and what is missing.
    """


@dataclass(frozen=True)
class GeometricNonlinearityScope:
    """Inventory of geometric nonlinearity: present operators versus the gap.

    ``exists`` is what the linear static and linear buckling paths already do.
    ``missing`` is what a post-buckling / large-deflection solve would still
    have to add. ``intended_uses`` is the product scope of that future work,
    not a claim that it runs today.
    """

    exists: tuple[str, ...]
    missing: tuple[str, ...]
    intended_uses: tuple[str, ...]


_EXISTS = (
    "linear static: one factorisation of undeformed K, K u = F",
    "Newton equilibrium on the current configuration, tangent K_T(u) = material + geometric (corotational)",
    "large displacements and rotations of every shell element, small strains (element-independent corotational)",
    "load control and displacement control (prescribed values scale with the load factor)",
    "linear buckling: (K + λ Kg) φ = 0 after a linear prestress",
    "shell Kg of membrane prestress Nx, Ny, Nxy (bending and shear do not enter)",
    "solid Kg of Cauchy stress (layered Hex8/Hex20)",
    "dead pressure along the undeformed element +e3",
    "follower pressure along the current normal, with its (unsymmetric) load stiffness",
    "arc-length path following (Crisfield cylindrical) through limit points and snap-back, with "
    "limit-point and bifurcation detection",
    "imperfections seeded from linear buckling modes (scaled to a fraction of the wall thickness, seeded weights)",
)

_MISSING = (
    "large strains, layered solids and enriched (full RZT, layerwise) kinematics in the nonlinear solve",
)

_INTENDED_USES = (
    "post-buckling of blade panels and shear webs",
    "large deflection of plates (deflection on the order of thickness and beyond)",
)


def geometric_nonlinearity_scope() -> GeometricNonlinearityScope:
    """The labelled gap: Newton, arc length, imperfections and follower pressure exist; large strains do not."""
    return GeometricNonlinearityScope(exists=_EXISTS, missing=_MISSING, intended_uses=_INTENDED_USES)
