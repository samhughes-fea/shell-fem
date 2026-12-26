"""Reference case R6 for the generalised section model: fibre angles from a ply book's rules.

Roadmap D9, R6: a blade whose fibre angles vary element by element because a ply
follows a rule on the surface, not a fixed angle. The rule is the ply book's, the
geometry kernel evaluates it (kernel decision 0051: ``LayerExtent(fibre=...)`` gives
``ShellMesh.layer_angles``), and the element takes the angle through
``build_layered``'s ``angles=`` (plybook decision 0004, choice 1). shell-fem never
evaluates a rule; it only carries the angle from the kernel to the laminate.

**The structure.** A tube of circular section, clamped at the root and open at the
tip, on the kernel's ``0A-LC-0R`` layout (a skin and no webs): diameter 1 m at the
root, ``tip_chord`` at the tip, 4 m long. The wall is 4 mm of glass/epoxy
[0/90/90/0]. On the suction half of the skin a 2 mm carbon tape lies over the middle
of the half (``TAPE["window"]`` of its arc, ``TAPE["span"]`` of its length), laid as
a geodesic that leaves ``TAPE["z0"]`` at ``TAPE["angle"]`` from the meridian.

**What the rule gives.** On a cylinder a geodesic is a helix, so the tape is at its
start angle everywhere and the tube is the same as one whose tape has that angle as a
constant: the two agree to round-off (``tape_tube_case(tip_chord=1.0)``). On a cone
the geodesic's angle follows Clairaut's relation, r sin(a) = r0 sin(a0), growing
towards the narrow end. ``tape_angles`` checks every element's angle against it. The
tube's answers (extension and coupled twist under an axial load, twist under a
torque) are the reference the section model compares with; it must read the same
per-element angles from the kernel to land on them.

**Checks on this side.** The untaped tube's extension and twist against the thin
tube's closed forms ``q L^2 / (2 EA)`` and ``m L^2 / (2 GJ)`` (``bare_tube_case``);
the cylinder's rule against its constant angle; the cone's angles against Clairaut;
and the cone's answers over three meshes (grid convergence index).

``laminate_for`` here binds the kernel's angles the way plybook's
``PlyBook.laminate(..., angles=)`` does (radians to degrees, NaN keeps the ply's own
angle); plybook tests its own binding, and shell-fem never imports it (SCOPE.md).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Dict, Optional, Sequence, Tuple

import numpy as np

from laminate_constitutive_model.laminate_kinematics import FSDTModel, integrate_abd
from shell_fem.pre_processing.load_library.blade_loads import add_sectional_force, add_sectional_torque
from shell_fem.pre_processing.load_library.load_case import LoadCase
from shell_fem.processing.diagnostics.gci import GCIResult, grid_convergence_index
from shell_fem.simulation_runner.blade.blade_static_simulation import BladeStaticRunner

#: Root diameter, length (m) and wall thickness (m) of the R6 tube.
TUBE: Dict[str, float] = dict(root_chord=1.0, length=4.0, wall=0.004)
#: The tape's thickness (m), start angle from the meridian (degrees), start station z0 (m),
#: arc window on the suction half and span window (m).
TAPE: Dict[str, Any] = dict(thickness=0.002, angle=15.0, z0=2.0, window=(0.3, 0.7), span=(0.8, 3.2))
#: The distributed loads, axial force per length (N/m) and torque per length (N m/m).
LOADS: Dict[str, float] = dict(axial=1.0e4, torque=1.0e3)
WALL_MATERIAL, TAPE_MATERIAL = "E-glass/epoxy", "T300/5208"
HOST = "skin_suction_surface"
_GEODESIC_TOWS = 17


def _geometry(tip_chord: float):
    from implicit_geometry_kernel import Airfoil, BladeGeometry, Station

    foil = Airfoil.ellipse(1.0)  # a circle of diameter = chord about its centre
    stations = [Station(0.0, TUBE["root_chord"], foil, pitch_axis=0.5),
                Station(TUBE["length"], tip_chord, foil, pitch_axis=0.5)]
    return BladeGeometry(stations, "0A-LC-0R", TUBE["wall"], pitch_axis=0.5, trailing_edge="pinch")


def _extents(rule: bool, tape: bool):
    from implicit_geometry_kernel.structure import GeodesicFrom, LayerExtent

    if not tape:
        return []
    fibre = GeodesicFrom(math.radians(TAPE["angle"]), z0=TAPE["z0"], n_tows=_GEODESIC_TOWS) if rule else None
    # an element under a layer extent carries the extents' layers alone, so the wall is one too
    return [LayerExtent("wall", HOST, (0.0, 1.0), TUBE["wall"], position=0),
            LayerExtent("tape", HOST, TAPE["window"], TAPE["thickness"], TAPE["span"], position=1, fibre=fibre)]


def ply_book():
    """A stand-in ply book: the wall's layers are glass [0/90]s, the tape is carbon at its rule's angle.

    Returns ``laminate_for(keys, thicknesses, z, angles=None)`` for ``build_layered``.
    A finite kernel angle (radians about E's ``e1``) is bound in degrees; a NaN, or no
    angles, keeps the tape's own angle ``TAPE["angle"]``, as plybook does.
    """
    from laminate_constitutive_model import Laminate, create_default_library

    lib = create_default_library()
    wall, carbon = lib.get(WALL_MATERIAL), lib.get(TAPE_MATERIAL)

    def laminate_for(keys, thicknesses, z, angles=None):
        given = [math.nan] * len(keys) if angles is None else list(angles)
        plies = []
        for key, t, a in zip(keys, thicknesses, given):
            if key == "tape":
                angle = TAPE["angle"] if math.isnan(a) else math.degrees(a)
                plies += Laminate.from_angles(carbon, [angle], t).plies
            else:
                plies += Laminate.from_angles(wall, [0.0, 90.0, 90.0, 0.0], t / 4.0).plies
        return Laminate(plies, "+".join(keys))

    return laminate_for


def tape_tube(tip_chord: float = 0.6, h: float = 0.1, rule: bool = True, tape: bool = True,
              quadratic: bool = True):
    """The R6 tube as ``(blade_mesh, shell_mesh)``.

    ``h`` is the kernel's element size; ``quadratic`` takes the kernel's curved mesh
    (``quad8_curved``). ``rule=False`` lays the tape at its start angle everywhere
    (no fibre rule, the ply book's constant); ``tape=False`` leaves it out.
    """
    from implicit_geometry_kernel.mesh import apply_layer_extents, quadratic_shell_mesh, shell_mesh

    from shell_fem import BladeBuilder

    geo = _geometry(tip_chord)
    ex = _extents(rule, tape)
    sm = shell_mesh(geo, h=h, method="partition", sub_partitions=ex)
    if ex:
        sm = apply_layer_extents(sm, geo, ex)
    if quadratic:
        sm = quadratic_shell_mesh(sm, geo)
    blade = BladeBuilder.from_shell_mesh(sm, geo, exclude=("tip_closure",)).build_layered(ply_book(), FSDTModel())
    return blade, sm


@dataclass(frozen=True)
class TubeAnswer:
    """The R6 tube's answers: tip extension (m) and twist (rad) under each load, and the mesh.

    ``size`` is the mean element size, the square root of the skin's area over the
    element count. The kernel's ``h`` is a target and does not refine the mesh
    monotonically (its element count round the section snaps), so convergence is
    measured against ``size``.
    """

    tip_chord: float
    h: float
    rule: bool
    tape: bool
    n_dof: int
    n_elements: int
    size: float
    axial_extension: float
    axial_twist: float
    torque_extension: float
    torque_twist: float

    def as_dict(self) -> Dict[str, float]:
        return {k: getattr(self, k) for k in ("axial_extension", "axial_twist", "torque_extension", "torque_twist")}


def tape_tube_case(tip_chord: float = 0.6, h: float = 0.1, rule: bool = True, tape: bool = True,
                   quadratic: bool = True) -> TubeAnswer:
    """Tip extension and twist of the R6 tube under a uniform axial force and a uniform torque per length."""
    blade, _ = tape_tube(tip_chord, h, rule, tape, quadratic)
    out = {}
    for name, case in (("axial", add_sectional_force(LoadCase("axial"), blade, lambda z: (0.0, 0.0, LOADS["axial"]))),
                       ("torque", add_sectional_torque(LoadCase("torque"), blade, lambda z: LOADS["torque"]))):
        r = BladeStaticRunner(blade, [case]).execute().get_results()[name]
        out[name] = (float(r.tip_translation[2]), float(r.tip_twist))
    n = len(blade.element_sets["all"])
    D0, L = TUBE["root_chord"], TUBE["length"]
    area = math.pi * 0.5 * (D0 + tip_chord) * math.hypot(L, 0.5 * (D0 - tip_chord))
    return TubeAnswer(tip_chord, h, rule, tape, blade.mesh.n_dof, n, math.sqrt(area / n), out["axial"][0],
                      out["axial"][1], out["torque"][0], out["torque"][1])


def bare_tube_closed_form() -> Dict[str, float]:
    """Thin-tube extension q L^2 / (2 EA) and twist m L^2 / (2 GJ) of the untaped cylinder (mid-surface radius)."""
    from laminate_constitutive_model import Laminate, create_default_library

    wall = create_default_library().get(WALL_MATERIAL)
    A = np.asarray(integrate_abd(Laminate.from_angles(wall, [0.0, 90.0, 90.0, 0.0], TUBE["wall"] / 4.0)))[:3, :3]
    a = np.linalg.inv(A)
    r = TUBE["root_chord"] / 2.0 - TUBE["wall"] / 2.0
    EA = 2.0 * math.pi * r / a[0, 0]
    GJ = 2.0 * math.pi * r ** 3 / a[2, 2]
    L = TUBE["length"]
    return dict(axial_extension=LOADS["axial"] * L ** 2 / (2.0 * EA), torque_twist=LOADS["torque"] * L ** 2 / (2.0 * GJ))


def tape_angles(tip_chord: float = 0.6, h: float = 0.1) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Each taped element's centroid span ``z``, its tape angle from the kernel and Clairaut's, both in degrees.

    Clairaut: sin(a) = r(z0) sin(a0) / r(z), with r the cone's radius at the
    element's centroid span.
    """
    _, sm = tape_tube(tip_chord, h, rule=True, tape=True, quadratic=False)
    nodes = np.asarray(sm.nodes, dtype=float)
    z, a = [], []
    for i, keys in enumerate(sm.layers):
        if "tape" not in keys:
            continue
        c = nodes[list(sm.elements[i])]
        z.append(float(c[:, 2].mean()))
        a.append(math.degrees(sm.layer_angles[i][list(keys).index("tape")]))
    z_ = np.asarray(z)
    taper = (tip_chord - TUBE["root_chord"]) / TUBE["length"]
    r0 = 0.5 * (TUBE["root_chord"] + taper * TAPE["z0"])
    rz = 0.5 * (TUBE["root_chord"] + taper * z_)
    clairaut = np.degrees(np.arcsin(np.clip(r0 * math.sin(math.radians(TAPE["angle"])) / rz, -1.0, 1.0)))
    return z_, np.asarray(a), clairaut


def tape_tube_convergence(quantity: str, tip_chord: float = 0.6, hs: Sequence[float] = (0.1, 0.2, 0.3),
                          answers: Optional[Sequence[TubeAnswer]] = None) -> GCIResult:
    """Grid convergence index of one of the cone's answers over three meshes, fine first, against their mean element size."""
    got = answers if answers is not None else [tape_tube_case(tip_chord, h) for h in hs]
    return grid_convergence_index([a.size for a in got], [getattr(a, quantity) for a in got])


__all__ = ["LOADS", "TAPE", "TUBE", "TubeAnswer", "bare_tube_closed_form", "ply_book", "tape_angles", "tape_tube",
           "tape_tube_case", "tape_tube_convergence"]
