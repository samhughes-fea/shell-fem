"""Reference cases for the generalised section model (roadmap D9, R1 to R7).

The anisotropic-section-model compares its sectional answers with shell models of
the same structures. Each case here is one such structure with its loads, solved
with shell elements and checked on this side by mesh convergence and, where one
exists, a closed form. The numbers are compared by the section model, never read
by it as inputs (SCOPE.md).

**R1: short cantilever boxes under pressure, gravity and rotation.** A rectangular
box of width b (x), height h (y), wall t and length L (z), clamped at z = 0 and open
at the tip, with aluminium walls. It is short (L = 3b) so that the clamp's restraint of
warping and of the Poisson contraction is part of the answer.

=====================  ==========================================  ===================================================
case                   load                                        measured, and its check
=====================  ==========================================  ===================================================
``box_gravity``        gravity along -y                            tip deflection; beam theory, mesh convergence
``box_centrifugal``    rotation about the y axis through the root  tip extension; rho Omega^2 L^3 / (3 E)
``box_pressure``       internal pressure on the four walls         bulge of the wide wall at mid-span; mesh convergence
``tube_pressure``      internal pressure on a circular tube        radial growth at the tip; p R^2 / (E t)
=====================  ==========================================  ===================================================

Section motion is the mean of the four corners, which move with the webs; the mean
over every node of a section also holds the sag of the walls between the corners,
which under gravity is a fifth of the tip deflection of this box.

``box_gravity`` is set beside the Timoshenko cantilever, g rho A (L^4 / (8 EI) +
L^2 / (2 kGA)) with the thin-wall EI and the two webs as shear area. The shell is 5%
more flexible at this length (shear lag in the flanges) and within 0.05% at L = 12b.
``box_centrifugal`` is 2.4% stiffer than the bar formula through Poisson's ratio and
equal to it at nu = 0. ``box_pressure`` has no closed form (the walls bend as plates between the
corners): its check is the grid convergence index of three meshes.

**R2: curved and pretwisted closed tubes, isotropic and laminated.** A single-cell
elliptical tube from the geometry kernel (chord 0.4, 2 to 1, wall 8 mm, 2 m long),
clamped at the root: straight, pretwisted by 30 degrees, curved (the axis moves 0.2
along y at the tip, as z squared) and both. Walls: aluminium, a cross-ply, an
angle-ply and an off-axis stack of T300/5208 (``TUBE_WALLS``). Four loads per unit
span act on each (``TUBE_LOADS``): a force along x, y and z at the skin centroid and
a torque about z applied as a Bredt shear flow, so that the section is not distorted
by the way the load is put on. ``tube_response`` returns the tip translation and
twist of each: sixteen numbers per tube, the columns of a flexibility matrix for
uniform loads. The check is the straight aluminium tube against beam theory
(``tube_beam_theory``) and the change between two meshes (``tube_mesh_change``).

**R3: tapered and cored tubes.** The R2 tube with its chord (and so its thickness)
tapering linearly to half at the tip, and with a sandwich wall: two [0/90] faces of
T300/5208, 1 mm each, on 6 mm of PVC foam (``TUBE_WALLS["sandwich"]``,
``TUBE_VARIANTS["tapered"]``). ``tube_beam_theory(taper=)`` integrates the beam
equations along the tapering section for the aluminium wall.

**R4: heated and moisture-loaded tubes.** The straight R2 tube under a change of
temperature or moisture content, uniform or linear through the wall
(``HygrothermalState``, the loads of ``LoadCase.set_hygrothermal``). Away from the
clamp a closed tube is free to take its wall's free strains: ``tube_free_strain``
gives them from the laminate (A^-1 N_ht for these symmetric walls) and
``tube_hygrothermal_theory`` turns them into the tip extension eps_x L, the growth of
the section eps_y and, for a wall whose free strain has a shear part, the tip twist
-gamma P L / (2 A). A gradient through the wall wants a curvature that a closed
section cannot take, so away from the ends it moves nothing. ``tube_hygrothermal``
measures the three on the shell, and the distortion of the section (its growth along
y less that along x), which is zero in the free state and shows how far the clamp's
hold on the root's shape reaches. The laminate carries one temperature and one
gradient through the whole wall; a separate temperature per ply is not a load the
shell has. The shell is the kernel's flat Quad4 facets; the curved second-order mesh
gives the same (``flat=False``). This case found bug SO-002, since fixed: the curved
elements used to distort a heated section whose curvature varies.

**R5: stress near a clamp and at a ply drop.** The R1 box with loads put on over its
last 0.1 m, so that the clamp and the drop are far from them. ``box_clamp_stress``
reads the spanwise membrane force of the top wall at ``CLAMP_STATIONS`` from the
root: under a tip shear force, over the beam's M c t / I (shear lag); under a tip
torque, over the Bredt shear flow T / (2 A), where a beam with free warping has
none. ``box_ply_drop`` gives the box a laminated wall that loses its two inner plies
at mid-span (``PLY_DROP_STACK``) and pulls it: the neutral plane of the wall steps,
so the wall bends locally, read as the strain of the outer surface over its value
far from the drop. ``wall_state`` is the reading both use. What the shell cannot
give is said in V12: the corner value at the clamp line itself, and the interlaminar
stresses at the ply ends (Example 22's solid detail).

**R7: a ply of a general anisotropic material.** ``general_card`` gives T300/5208 as
the constitutive model's general 6 x 6 law (``AnisotropicProperties3D``), in the
fibre axes or with the stiffness turned about the ply normal, which leaves a material
monoclinic about z, the most general a ply of a shell can be. ``TUBE_WALLS["general"]``
is four such plies at 0 degrees with the stiffness turned by 20 degrees: the
``off_axis`` wall given as a material. ``tube_response`` of the two must agree, which
checks the path from a general C through the laminate to the shell.

R8, the spinning and prestressed box, is in :mod:`shell_fem.verification.rotating_benchmarks`.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Dict, Mapping, Optional, Sequence, Tuple

import numpy as np

from laminate_constitutive_model import (AnisotropicProperties3D, ElasticProperties3D, HygrothermalEngine, HygrothermalState, Laminate, MaterialCard, Ply, StrengthProperties3D,
                                         integrate_abd, rotate_stiffness_to_axes)
from laminate_constitutive_model.laminate_kinematics import FSDTModel
from laminate_constitutive_model.laminate_materials import create_default_library
from shell_fem.pre_processing.load_library.blade_loads import add_sectional_force
from shell_fem.pre_processing.load_library.load_case import LoadCase
from shell_fem.pre_processing.mesh_library.blade import BladeMesh
from shell_fem.pre_processing.mesh_library.builders import _structured
from shell_fem.processing.diagnostics.gci import GCIResult, grid_convergence_index
from shell_fem.simulation_runner.blade.blade_static_simulation import BladeStaticRunner
from shell_fem.verification import blade_benchmarks as _tube
from shell_fem.verification.shell_benchmarks import BenchmarkResult, isotropic_laminate

#: Width, height, wall thickness and length of the R1 box (m).
BOX = dict(width=0.4, height=0.2, thickness=0.008, length=1.2)
E, NU, RHO = 70.0e9, 0.3, 2700.0
GRAVITY = 9.81

#: Bulge of the wide wall at mid-span per unit internal pressure (m/Pa), the Richardson limit of
#: Quad8 on n = 2, 4 and 8.
BOX_PRESSURE_BULGE = 4.02548e-8


@dataclass(frozen=True)
class BoxSection:
    """Thin-wall properties of the rectangular box about its centre (mid-surface dimensions)."""

    width: float
    height: float
    thickness: float

    @property
    def area(self) -> float:
        return 2.0 * (self.width + self.height) * self.thickness

    @property
    def second_moment_x(self) -> float:
        """Second moment about the x axis, for bending in y, from the two flanges at +-h/2 and the two webs."""
        b, h, t = self.width, self.height, self.thickness
        return 2.0 * b * t * (h / 2.0) ** 2 + 2.0 * t * h ** 3 / 12.0

    @property
    def shear_area_y(self) -> float:
        """The two webs, which carry the shear force along y."""
        return 2.0 * self.height * self.thickness


def box_blade(element: str = "quad8", n: int = 4, width: float = BOX["width"], height: float = BOX["height"],
              thickness: float = BOX["thickness"], length: float = BOX["length"], laminate=None,
              **element_options) -> BladeMesh:
    """The cantilever box along z as a ``BladeMesh``, centred on the z axis.

    Each wall has elements of about the same size: ``n`` across the height, ``n`` times
    width / height across the width and ``n`` times length / height along the span
    (rounded). The mesh runs anticlockwise seen from +z, so element normals point
    out and a negative pressure acts from inside. Sets: nodes ``root`` and ``tip``;
    elements ``skin`` (all), ``top``, ``bottom``, ``left`` and ``right``.
    """
    lam = laminate if laminate is not None else isotropic_laminate(E, NU, thickness, density=RHO)
    nw, nh = max(1, round(n * width / height)), n
    nz = max(1, round(n * length / height))
    b, h = width / 2.0, height / 2.0
    corners = np.array([[b, -h], [b, h], [-b, h], [-b, -h], [b, -h]])       # right, top, left, bottom
    counts = np.array([nh, nw, nh, nw])
    breaks = np.concatenate([[0.0], np.cumsum(counts)]) / counts.sum()

    def point(s, t):
        k = min(int(np.searchsorted(breaks, s, side="right")) - 1, 3)
        f = (s - breaks[k]) / (breaks[k + 1] - breaks[k])
        xy = (1.0 - f) * corners[k] + f * corners[k + 1]
        return np.array([xy[0], xy[1], length * t])

    named = _structured(int(counts.sum()), nz, point, lam, FSDTModel(), element, ("", "", "root", "tip"),
                        element_options, periodic_u=True)
    sets: Dict[str, list] = {"skin": list(named.element_sets["all"]), "all": list(named.element_sets["all"]),
                             "right": [], "top": [], "left": [], "bottom": []}
    tol = 1e-9 * max(width, height)
    for e in named.element_sets["all"]:
        x, y, _ = np.asarray(named.mesh.element(e).centroid)
        name = ("right" if abs(x - b) < tol else "left" if abs(x + b) < tol else "top" if abs(y - h) < tol else "bottom")
        sets[name].append(e)
    return BladeMesh(named.mesh, dict(named.node_sets), sets, (), np.linspace(0.0, length, nz + 1))


def _run(blade: BladeMesh, load: LoadCase):
    return BladeStaticRunner(blade, [load]).execute().get_results()[load.name]


def _node_at(blade: BladeMesh, target: Sequence[float]) -> int:
    mesh = blade.mesh
    point = np.asarray(target, dtype=float)
    node = min(mesh.node_ids, key=lambda k: float(np.linalg.norm(np.asarray(mesh.node_coordinates(k)) - point)))
    if np.linalg.norm(np.asarray(mesh.node_coordinates(node)) - point) > 1e-9:
        raise ValueError(f"the mesh has no node at {tuple(point)}")
    return int(node)


def corner_translation(blade: BladeMesh, result, z: float) -> np.ndarray:
    """Mean translation of the four corners of the R1 box section at the station z.

    The corners move with the webs, so this is the motion of the section as a beam.
    The mean over every node of the section (``tip_translation``) also holds the sag
    or bulge of the walls between the corners.
    """
    b, h = BOX["width"] / 2.0, BOX["height"] / 2.0
    nodes = [_node_at(blade, (x, y, z)) for x in (-b, b) for y in (-h, h)]
    return np.mean([result.solution.node_displacement(k)[:3] for k in nodes], axis=0)


def box_gravity(element: str = "quad8", n: int = 4, length: float = BOX["length"]) -> BenchmarkResult:
    """Tip deflection (downward, positive) of the box under gravity along -y, over the Timoshenko cantilever.

    The deflection is that of the corners. At the R1 length (L = 3b) the shell is 5%
    more flexible than the beam: shear lag in the wide flanges, which leaves as the
    box lengthens (1% at L = 6b, 0.05% at L = 12b; pass ``length``).
    """
    blade = box_blade(element, n, length=length)
    result = _run(blade, LoadCase("gravity").add_body_load((0.0, -GRAVITY, 0.0)))
    v = -corner_translation(blade, result, length)[1]
    s = BoxSection(BOX["width"], BOX["height"], BOX["thickness"])
    q = RHO * s.area * GRAVITY
    G = E / (2.0 * (1.0 + NU))
    return BenchmarkResult("box_gravity", element, n, blade.mesh.n_dof, float(v),
                           q * length ** 4 / (8.0 * E * s.second_moment_x)
                           + q * length ** 2 / (2.0 * G * s.shear_area_y))


def box_centrifugal(element: str = "quad8", n: int = 4, omega: float = 20.0, poisson: float = NU) -> BenchmarkResult:
    """Tip extension of the box rotating about the y axis through the root, over rho Omega^2 L^3 / (3 E).

    The bar formula has no Poisson effect; with ``poisson=0`` the shell matches it to
    1e-6. At 0.3 the shell is 2.4% stiffer: the load's component across the section
    stretches the walls sideways, which shortens them along the span, and the clamp
    holds the root section's shape.
    """
    laminate = isotropic_laminate(E, poisson, BOX["thickness"], density=RHO)
    blade = box_blade(element, n, laminate=laminate)
    load = LoadCase("rotation").add_centrifugal(omega, origin=(0.0, 0.0, 0.0), axis=(0.0, 1.0, 0.0))
    w = corner_translation(blade, _run(blade, load), BOX["length"])[2]
    return BenchmarkResult("box_centrifugal", element, n, blade.mesh.n_dof, float(w),
                           RHO * omega ** 2 * BOX["length"] ** 3 / (3.0 * E))


def _bulge(blade: BladeMesh, result, z: float) -> float:
    """Outward displacement of the middle of the top wall at the station z, relative to the corners."""
    centre = result.solution.node_displacement(_node_at(blade, (0.0, BOX["height"] / 2.0, z)))[1]
    return float(centre - corner_translation(blade, result, z)[1])


def box_pressure(element: str = "quad8", n: int = 4, pressure: float = 1.0e4) -> BenchmarkResult:
    """Bulge of the wide wall at mid-span under internal pressure, over ``BOX_PRESSURE_BULGE``.

    The bulge is the outward displacement of the middle of the top wall relative to
    the corners. There is no closed form; the reference is the Richardson limit of
    the Quad8 meshes n = 2, 4 and 8 (``box_convergence``), per unit pressure.
    """
    blade = box_blade(element, n)
    result = _run(blade, LoadCase("pressure").add_pressure(pressure))
    return BenchmarkResult("box_pressure", element, n, blade.mesh.n_dof,
                           _bulge(blade, result, BOX["length"] / 2.0), BOX_PRESSURE_BULGE * pressure)


def tube_pressure(element: str = "quad8_curved", n_around: int = 16, n_span: int = 20,
                  pressure: float = 1.0e5) -> BenchmarkResult:
    """Radial growth at the free tip of the open tube of ``blade_benchmarks`` under internal pressure, over p R^2 / (E t)."""
    blade = _tube.tube_blade(element, n_around, n_span)
    result = _run(blade, LoadCase("pressure").add_pressure(pressure))
    mesh = blade.mesh
    growth = np.mean([float(np.dot(result.solution.node_displacement(k)[:2], np.asarray(mesh.node_coordinates(k))[:2]))
                      / _tube.R for k in blade.node_sets["tip"]])
    return BenchmarkResult("tube_pressure", element, n_span, mesh.n_dof, float(growth),
                           pressure * _tube.R ** 2 / (_tube.E * _tube.T))


def box_convergence(case: str, element: str = "quad8", ns: Sequence[int] = (8, 4, 2)) -> GCIResult:
    """Grid convergence index of a box case over three meshes, fine first (``ns`` elements across the height)."""
    if case not in ("box_gravity", "box_centrifugal", "box_pressure"):
        raise ValueError("case must be box_gravity, box_centrifugal or box_pressure")
    return grid_convergence_index([BOX["height"] / m for m in ns], [PROBLEMS[case](element, m).value for m in ns])


# ------------------------------------------------------------------------------------- R2
#: Chord, thickness ratio, wall thickness and length of the R2 tube (m).
TUBE = dict(chord=0.4, thickness_ratio=0.5, wall=0.008, length=2.0)

#: Pretwist at the tip (degrees, linear along the span), the tip's offset along y (m, as z squared) and, for
#: R3, the tip chord over the root chord, of each tube.
TUBE_VARIANTS: Dict[str, Dict[str, float]] = {
    "straight": dict(twist=0.0, curve=0.0),
    "pretwisted": dict(twist=30.0, curve=0.0),
    "curved": dict(twist=0.0, curve=0.2),
    "curved_pretwisted": dict(twist=30.0, curve=0.2),
    "tapered": dict(twist=0.0, curve=0.0, taper=0.5),
}

#: The walls, as ply angles of four 2 mm plies of T300/5208 from the span direction (``None`` is aluminium).
TUBE_WALLS: Dict[str, Optional[Tuple[float, ...]]] = {
    "aluminium": None,
    "cross_ply": (0.0, 90.0, 90.0, 0.0),
    "angle_ply": (45.0, -45.0, -45.0, 45.0),
    "off_axis": (20.0, 20.0, 20.0, 20.0),
    "sandwich": (0.0, 90.0, 90.0, 0.0),
    "general": (0.0, 0.0, 0.0, 0.0),
}

#: Angle (degrees) by which the stiffness of the ``general`` wall's material is turned about the ply normal.
GENERAL_TURN = 20.0

#: Face ply and core thickness (m) of the sandwich wall of R3, with [0/90] faces on a foam core, 8 mm in all.
SANDWICH = dict(face_ply=0.5e-3, core=6.0e-3)

#: Loads per unit span, a force (N/m) along x, y, z at the skin centroid and a torque (N m/m) about z.
TUBE_LOADS: Tuple[str, ...] = ("fx", "fy", "fz", "mz")
TUBE_LOAD = 1000.0

#: Thermal expansion of the aluminium wall (1/K).
ALPHA = 23.6e-6

#: The environments of R4, as changes from the stress-free state. The gradient is 50 K across the wall.
TUBE_STATES: Dict[str, HygrothermalState] = {
    "heated": HygrothermalState(delta_temperature=50.0),
    "moist": HygrothermalState(delta_moisture=0.005),
    "gradient": HygrothermalState(temperature_gradient=50.0 / TUBE["wall"]),
}


def general_card(turn: float = 0.0) -> MaterialCard:
    """T300/5208 as a general anisotropic material, its stiffness turned by ``turn`` degrees about the ply normal.

    The card holds the full 6 x 6 C (``AnisotropicProperties3D``) where the library
    card holds nine engineering constants. With ``turn`` the C is that of the fibre
    at that angle, so a ply of this card at 0 degrees is a ply of the library card at
    ``turn``. The card has no expansion data, and its strengths are still those of
    the fibre axes, so with a turn it is for stiffness only.
    """
    card = create_default_library().get("T300/5208")
    a = np.radians(turn)
    c, s = float(np.cos(a)), float(np.sin(a))
    axes = np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])
    stiffness = rotate_stiffness_to_axes(np.asarray(card.elastic.stiffness_matrix()), axes)
    return MaterialCard(name=f"T300/5208 general, turned {turn:g}", elastic=AnisotropicProperties3D(stiffness),
                        strength=card.strength, density=card.density,
                        description="T300/5208 as a full 6 x 6 stiffness (reference case R7)")


def tube_wall(name: str) -> Laminate:
    """The laminate of a wall of ``TUBE_WALLS``."""
    angles = TUBE_WALLS[name]
    if angles is None:
        return isotropic_laminate(E, NU, TUBE["wall"], alpha=ALPHA, density=RHO)
    if name == "general":
        return Laminate([Ply(general_card(GENERAL_TURN), TUBE["wall"] / len(angles), a) for a in angles], name="general")
    if name == "sandwich":
        skin, t = create_default_library().get("T300/5208"), SANDWICH["face_ply"]
        foam = MaterialCard(name="PVC foam H100", elastic=ElasticProperties3D.isotropic(105.0e6, 0.3),
                            strength=StrengthProperties3D(3.1e6, 1.9e6, 3.1e6, 1.9e6, 1.6e6), density=100.0,
                            description="Cross-linked PVC foam core (typical datasheet values)")
        plies = ([Ply(skin, t, a) for a in angles[:2]] + [Ply(foam, SANDWICH["core"], 0.0)]
                 + [Ply(skin, t, a) for a in angles[2:]])
        return Laminate(plies, name="sandwich")
    return Laminate.from_angles(create_default_library().get("T300/5208"), list(angles), TUBE["wall"] / len(angles))


def tube_geometry(twist: float = 0.0, curve: float = 0.0, stations: int = 9, taper: float = 1.0):
    """The kernel's ``BladeGeometry`` of the R2 tube (needs the ``blade`` extra).

    A single-cell elliptical section with no webs or caps (layout ``0A-LC-0R``) at
    ``stations`` equal steps, pitch axis at mid-chord, pretwisted linearly to ``twist``
    degrees and offset along y by ``curve`` (z / L)^2. ``taper`` is the tip chord over
    the root chord, linear between; the section keeps its shape, so its thickness
    tapers with it and the wall does not.
    """
    from implicit_geometry_kernel import Airfoil, BladeGeometry, Station

    L = TUBE["length"]
    section = Airfoil.ellipse(TUBE["thickness_ratio"])
    rows = [Station(float(z), TUBE["chord"] * (1.0 + (taper - 1.0) * z / L), section, twist=twist * z / L, pitch_axis=0.5,
                    offset=(0.0, curve * (z / L) ** 2)) for z in np.linspace(0.0, L, stations)]
    return BladeGeometry(rows, "0A-LC-0R", TUBE["wall"], pitch_axis=0.5, trailing_edge="pinch")


def tube_blade(variant: str = "straight", wall: str = "aluminium", h: float = 0.1, flat: bool = False) -> BladeMesh:
    """The R2 tube on the kernel's curved second-order mesh of size ``h``, the tip left open.

    ``flat`` keeps the kernel's first-order mesh of flat Quad4 facets instead.
    """
    import implicit_geometry_kernel.mesh as kernel_mesh

    from shell_fem.pre_processing.mesh_library.blade import BladeBuilder

    shape = TUBE_VARIANTS[variant]
    geometry = tube_geometry(shape["twist"], shape["curve"], taper=shape.get("taper", 1.0))
    mesh = kernel_mesh.shell_mesh(geometry, h=h)
    if not flat:
        mesh = kernel_mesh.quadratic_shell_mesh(mesh, geometry)
    return BladeBuilder.from_shell_mesh(mesh, geometry, exclude=("tip_closure",)).build(tube_wall(wall), FSDTModel())


def enclosed_area(blade: BladeMesh, z: float = 0.0) -> float:
    """Area enclosed by the wall's mid-line at the mesh section z (shoelace over its nodes)."""
    xy = np.array([blade.mesh.node_coordinates(k)[:2] for k in blade.section_nodes(float(z))])
    centre = xy.mean(axis=0)
    xy = xy[np.argsort(np.arctan2(xy[:, 1] - centre[1], xy[:, 0] - centre[0]))]
    x, y = xy[:, 0], xy[:, 1]
    return 0.5 * float(abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))))


def add_bredt_torque(load_case: LoadCase, blade: BladeMesh, torque_per_length: float) -> LoadCase:
    """A torque per unit span about z as the Bredt shear flow m / (2 A) along the wall.

    Each skin element takes a traction along its horizontal tangent (e_z x n, with n
    its outward normal), with A the enclosed area at its span position (the square
    root of A is interpolated between the blade's span positions, which is exact for
    a linear taper). On a section that is not circular this is the shear flow of
    torsion itself; ``add_sectional_torque`` spreads the torque as e_z x r, which
    also pushes on the wall and ovalises a section without ribs.
    """
    zs = np.asarray(blade.span_positions, dtype=float)
    roots = np.sqrt([enclosed_area(blade, z) for z in zs])
    for e in blade.elements("skin"):
        element = blade.mesh.element(e)
        area = float(np.interp(np.asarray(element.centroid)[2], zs, roots)) ** 2
        tangent = np.cross([0.0, 0.0, 1.0], np.asarray(element.frame)[2])
        load_case.add_traction(tuple(float(torque_per_length) / (2.0 * area) * tangent / np.linalg.norm(tangent)), [e])
    return load_case


def _uniform_force(direction: int) -> Callable[[float], object]:
    force = tuple(TUBE_LOAD if i == direction else 0.0 for i in range(3))
    return lambda z: force


def tube_response(variant: str = "straight", wall: str = "aluminium", h: float = 0.1) -> Dict[str, np.ndarray]:
    """Tip motion of the R2 tube under each load of ``TUBE_LOADS``: ``[u, v, w, twist]`` (m, m, m, rad)."""
    blade = tube_blade(variant, wall, h)
    cases = []
    for k, name in enumerate(TUBE_LOADS[:3]):
        cases.append(add_sectional_force(LoadCase(name), blade, _uniform_force(k), point=None))
    cases.append(add_bredt_torque(LoadCase("mz"), blade, TUBE_LOAD))
    results = BladeStaticRunner(blade, cases).execute().get_results()
    return {name: np.append(results[name].tip_translation, results[name].tip_twist) for name in TUBE_LOADS}


def tube_beam_theory(taper: float = 1.0) -> Dict[str, float]:
    """Beam theory for the straight aluminium tube: the tip motion along each load of ``TUBE_LOADS``.

    Thin-wall properties of the mid-line ellipse: Timoshenko bending (shear area the
    wall's projection on the load), a bar in extension and Bredt torsion, integrated
    along the span with the section of each station (``taper`` is the tip chord over
    the root chord).
    """
    t, L = TUBE["wall"], TUBE["length"]
    G = E / (2.0 * (1.0 + NU))
    theta = np.linspace(0.0, 2.0 * np.pi, 2001)

    def section(chord: float) -> Dict[str, float]:
        a = (chord - t) / 2.0
        b = (chord * TUBE["thickness_ratio"] - t) / 2.0
        x, y = a * np.cos(theta), b * np.sin(theta)
        dx, dy = np.gradient(x, theta), np.gradient(y, theta)
        ds = np.hypot(dx, dy)

        def around(f):
            return float(np.sum(0.5 * (f[1:] * ds[1:] + f[:-1] * ds[:-1]) * np.diff(theta)))

        perimeter = around(np.ones_like(theta))
        return dict(EIy=E * around(x ** 2) * t, GAx=G * around((dx / ds) ** 2) * t, EIx=E * around(y ** 2) * t,
                    GAy=G * around((dy / ds) ** 2) * t, EA=E * perimeter * t,
                    GJ=4.0 * (np.pi * a * b) ** 2 * G * t / perimeter)

    z = np.linspace(0.0, L, 401)
    rows = [section(TUBE["chord"] * (1.0 + (taper - 1.0) * v / L)) for v in z]

    def along(values):
        values = np.asarray(values)
        return float(np.sum(0.5 * (values[1:] + values[:-1]) * np.diff(z)))

    arm = L - z                                     # the load beyond z has resultant f (L - z) at (L + z) / 2
    out = {}
    for name, bending, shear in (("fx", "EIy", "GAx"), ("fy", "EIx", "GAy")):
        out[name] = TUBE_LOAD * (along([0.5 * r ** 2 * r / s[bending] for r, s in zip(arm, rows)])
                                 + along([r / s[shear] for r, s in zip(arm, rows)]))
    out["fz"] = TUBE_LOAD * along([r / s["EA"] for r, s in zip(arm, rows)])
    out["mz"] = TUBE_LOAD * along([r / s["GJ"] for r, s in zip(arm, rows)])
    return out


def tube_mesh_change(coarse: Mapping[str, np.ndarray], fine: Mapping[str, np.ndarray]) -> float:
    """Largest relative change of the direct terms (u under fx, v under fy, w under fz, twist under mz) between two meshes."""
    return max(abs(coarse[name][k] / fine[name][k] - 1.0) for k, name in enumerate(TUBE_LOADS))


# ------------------------------------------------------------------------------------- R4
def tube_free_strain(wall: str, state: HygrothermalState) -> np.ndarray:
    """Free mid-plane strains ``[eps_x, eps_y, gamma_xy]`` of a wall under ``state`` (x along the span, y round the section).

    The walls of ``TUBE_WALLS`` are symmetric, so this is A^-1 N_ht; the moment
    resultant of a gradient gives curvature alone and is left out.
    """
    laminate = tube_wall(wall)
    abd = np.asarray(integrate_abd(laminate))
    if np.abs(abd[:3, 3:]).max() > 1e-9 * np.abs(abd[:3, :3]).max() * laminate.thickness:
        raise ValueError("the free strain here is for a symmetric wall")
    return np.linalg.solve(abd[:3, :3], HygrothermalEngine().resultant_vector(laminate, state)[:3])


def tube_hygrothermal_theory(wall: str, state: HygrothermalState) -> Dict[str, float]:
    """Tip extension (m), growth of the section (strain), tip twist (rad) and distortion of the free closed tube.

    The extension is eps_x L and the growth eps_y. A free shear strain gamma turns
    each section against the next by gamma P / (2 A), with P the perimeter and A the
    enclosed area of the wall's mid-line, so the tip twists by that times L. The
    kernel's skin has its normal outward and x towards the tip, so y runs clockwise
    about z and a positive gamma twists the tip by a negative angle. The distortion
    (growth along y less growth along x) is zero: the section keeps its shape.
    """
    t, L = TUBE["wall"], TUBE["length"]
    a, b = (TUBE["chord"] - t) / 2.0, (TUBE["chord"] * TUBE["thickness_ratio"] - t) / 2.0
    h = ((a - b) / (a + b)) ** 2
    perimeter = np.pi * (a + b) * (1.0 + 3.0 * h / (10.0 + np.sqrt(4.0 - 3.0 * h)))      # Ramanujan, 1e-9 here
    eps = tube_free_strain(wall, state)
    return dict(extension=float(eps[0] * L), growth=float(eps[1]),
                twist=float(-eps[2] * perimeter * L / (2.0 * np.pi * a * b)), distortion=0.0)


def tube_hygrothermal(wall: str = "aluminium", state: str = "heated", h: float = 0.1, flat: bool = True) -> Dict[str, float]:
    """Tip extension, growth and distortion of the mid-span section and tip twist of the straight R2 tube under a state of ``TUBE_STATES``.

    The growth is the scale that best fits the in-plane displacement of the section's
    nodes about their centroid, and the distortion is that scale along y less the one
    along x. Both are read at the mesh section nearest mid-span, away from the clamp,
    which holds the root's shape, and from the free edge, which flares under a
    gradient through the wall.

    The mesh is the kernel's flat Quad4 facets by default; ``flat=False`` runs the
    curved second-order mesh, which agrees (it did not before bug SO-002 was fixed).
    """
    blade = tube_blade("straight", wall, h, flat=flat)
    result = _run(blade, LoadCase(state).set_hygrothermal(TUBE_STATES[state]))
    zs = np.asarray(blade.span_positions, dtype=float)
    nodes = blade.section_nodes(float(zs[np.argmin(np.abs(zs - TUBE["length"] / 2.0))]))
    xy = np.array([blade.mesh.node_coordinates(k)[:2] for k in nodes])
    u = np.array([result.solution.node_displacement(k)[:2] for k in nodes])
    r, du = xy - xy.mean(axis=0), u - u.mean(axis=0)
    along = [float(np.sum(r[:, k] * du[:, k]) / np.sum(r[:, k] ** 2)) for k in (0, 1)]
    return dict(extension=float(result.tip_translation[2]), growth=float(np.sum(r * du) / np.sum(r * r)),
                twist=float(result.tip_twist), distortion=along[1] - along[0])


# ------------------------------------------------------------------------------------- R5
#: Span over which the R5 tip loads act (m), and the distances from the root where the stress is read.
TIP_REGION = 0.1
CLAMP_STATIONS: Tuple[float, ...] = (0.1, 0.2, 0.4, 0.6)

#: The R5 ply drop. Ply angles from the inner face out; then the number of plies dropped from
#: that face, the ply thickness (m), the span position of the drop (m) and the pull (N).
PLY_DROP_STACK: Tuple[float, ...] = (0.0, 0.0, 0.0, 90.0, 0.0, 0.0, 90.0, 0.0)
PLY_DROP: Dict[str, float] = dict(dropped=2, ply=1.0e-3, z=0.6, force=1.0e5)
PLY_DROP_STATIONS: Tuple[float, ...] = (0.3, 0.5, 0.55, 0.6, 0.65, 0.7, 0.9)


def wall_state(blade: BladeMesh, result, wall: str, x: float, z: float, side: int = 0) -> Dict[str, float]:
    """Spanwise membrane force, moment, mid-surface strain and curvature of a horizontal box wall at (x, z).

    ``wall`` is ``"top"`` or ``"bottom"``. The element that holds the point is
    evaluated there, so the reading does not move with the mesh. On a line between
    two elements ``side`` picks the one towards the root (-1) or the tip (+1). The
    components are along z: N_zz and M_zz (about the shell's reference surface, in
    the element's own section) and the matching strain and curvature.
    """
    for e in blade.elements(wall):
        element = blade.mesh.element(e)
        xyz = np.array([blade.mesh.node_coordinates(k) for k in element.node_ids])
        lo, hi = xyz.min(axis=0), xyz.max(axis=0)
        tol = 1e-9 * (hi[2] - lo[2])
        if not (lo[0] - tol <= x <= hi[0] + tol and lo[2] - tol <= z <= hi[2] + tol):
            continue
        if side and (0.5 * (lo[2] + hi[2]) - z) * side < 0.0:
            continue
        p0 = np.asarray(element.global_coordinates(0.0, 0.0))
        d1 = np.asarray(element.global_coordinates(1.0, 0.0)) - p0
        d2 = np.asarray(element.global_coordinates(0.0, 1.0)) - p0
        xi, eta = np.linalg.solve(np.array([[d1[0], d2[0]], [d1[2], d2[2]]]), [x - p0[0], z - p0[2]])
        strain, shear = element.strain_state(result.solution.element_displacements(e), float(xi), float(eta))
        force, moment, _ = element.section_resultants(strain, shear, None)
        frame = np.asarray(element.frame)
        a, b = float(frame[0][2]), float(frame[1][2])
        return dict(force=float(force[0] * a * a + force[1] * b * b + 2.0 * force[2] * a * b),
                    moment=float(moment[0] * a * a + moment[1] * b * b + 2.0 * moment[2] * a * b),
                    strain=float(strain[0] * a * a + strain[1] * b * b + strain[2] * a * b),
                    curvature=float(strain[3] * a * a + strain[4] * b * b + strain[5] * a * b))
    raise ValueError(f"no element of {wall!r} holds x = {x}, z = {z}")


def _tip_elements(blade: BladeMesh, *walls: str) -> list:
    start = float(blade.span_positions[-1]) - TIP_REGION
    return [e for wall in walls for e in blade.elements(wall) if np.asarray(blade.mesh.element(e).centroid)[2] > start]


def box_clamp_stress(element: str = "quad8", n: int = 4, force: float = 1000.0, torque: float = 1000.0) -> Dict[str, np.ndarray]:
    """Spanwise membrane force of the box's top wall near the clamp, under a tip shear force and a tip torque.

    The force acts along y as a traction on the two webs over the last ``TIP_REGION``
    of the span, the torque as a Bredt shear flow on all four walls there. Returns
    arrays over ``CLAMP_STATIONS``: ``shear_corner`` and ``shear_centre`` are N_zz at
    the corner and at the middle of the top wall over the beam's M c t / I;
    ``torque_corner`` and ``torque_quarter`` are N_zz at the corner and a quarter of
    the width in from it over the shear flow T / (2 A). ``shear_centre_root`` and
    ``shear_corner_root`` are the two shear readings on the clamp line itself; the
    corner one does not converge (the clamped corner is singular).
    """
    blade = box_blade(element, n)
    b, h, t, L = (BOX[k] for k in ("width", "height", "thickness", "length"))
    section = BoxSection(b, h, t)
    flow = torque / (2.0 * b * h)
    shear = LoadCase("shear").add_traction((0.0, force / (2.0 * h * TIP_REGION), 0.0), _tip_elements(blade, "left", "right"))
    twist = LoadCase("torque")
    for e in _tip_elements(blade, "skin"):
        tangent = np.cross([0.0, 0.0, 1.0], np.asarray(blade.mesh.element(e).frame)[2])
        twist.add_traction(tuple(flow / TIP_REGION * tangent), [e])
    results = BladeStaticRunner(blade, [shear, twist]).execute().get_results()

    def beam(z: float) -> float:
        return -force * (L - 0.5 * TIP_REGION - z) * (h / 2.0) / section.second_moment_x * t

    def read(case: str, x: float, z: float) -> float:
        return wall_state(blade, results[case], "top", x, z)["force"]

    zs = CLAMP_STATIONS
    return dict(shear_corner=np.array([read("shear", b / 2.0, z) / beam(z) for z in zs]),
                shear_centre=np.array([read("shear", 0.0, z) / beam(z) for z in zs]),
                torque_corner=np.array([read("torque", b / 2.0, z) / flow for z in zs]),
                torque_quarter=np.array([read("torque", b / 4.0, z) / flow for z in zs]),
                shear_centre_root=np.array([read("shear", 0.0, 0.0) / beam(0.0)]),
                shear_corner_root=np.array([read("shear", b / 2.0, 0.0) / beam(0.0)]))


def ply_drop_walls() -> Tuple[Laminate, Laminate]:
    """The R5 walls of T300/5208: the full stack and the one beyond the drop.

    Plies are listed from the inner face. The outer face stays where it is, so the
    thin wall keeps the box's reference surface (the mid-plane of the full stack) and
    sits off it by half the dropped thickness.
    """
    card, t = create_default_library().get("T300/5208"), PLY_DROP["ply"]
    angles, dropped = PLY_DROP_STACK, int(PLY_DROP["dropped"])
    thick = Laminate([Ply(card, t, a) for a in angles], name="ply drop, full")
    thin = Laminate([Ply(card, t, a) for a in angles[dropped:]], name="ply drop, thin", offset=0.5 * dropped * t)
    return thick, thin


def box_ply_drop(element: str = "quad8", n: int = 4) -> Dict[str, np.ndarray]:
    """The box with a wall that drops its two inner plies at mid-span, pulled along z.

    The pull is a uniform traction on all four walls over the last ``TIP_REGION``.
    Returns ``extension`` (tip, m) and ``bar`` (the two-part bar with each wall's
    axial stiffness at zero curvature and free hoop strain), ``force`` (N_zz over
    the mean F / P at ``PLY_DROP_STATIONS``, middle of the top wall) and ``outer``
    (the outer surface's spanwise strain there over that of each part far from the
    drop; at the drop itself the thick side). ``outer_thin_side`` is the reading just
    beyond the drop, and ``outer_corner`` the thick-side reading at the corner, which
    converges slowly.
    """
    thick, thin = ply_drop_walls()
    b, h, L = (BOX[k] for k in ("width", "height", "length"))
    drop, pull = float(PLY_DROP["z"]), float(PLY_DROP["force"])
    blade = box_blade(element, n, thickness=thick.thickness, laminate=thick)
    for e in blade.elements("skin"):
        if np.asarray(blade.mesh.element(e).centroid)[2] > drop:
            blade.mesh.set_element_laminate(e, thin)
    blade.mesh.set_material_axis((0.0, 0.0, 1.0))                # 0 degrees is along the span
    perimeter = 2.0 * (b + h)
    result = _run(blade, LoadCase("pull").add_traction((0.0, 0.0, pull / (perimeter * TIP_REGION)), _tip_elements(blade, "skin")))
    top = 0.5 * thick.thickness                                  # the outer face, from the reference surface

    def outer(x: float, z: float, side: int = 0) -> float:
        state = wall_state(blade, result, "top", x, z, side)
        return state["strain"] + top * state["curvature"]

    def stiffness(laminate: Laminate) -> float:
        a = np.asarray(integrate_abd(laminate))[:3, :3]
        return float(a[0, 0] - a[0, 1] ** 2 / a[1, 1])

    far = {False: pull / (perimeter * stiffness(thick)), True: pull / (perimeter * stiffness(thin))}
    zs = PLY_DROP_STATIONS
    sides = [-1 if abs(z - drop) < 1e-12 else 0 for z in zs]
    return dict(extension=np.array([float(result.tip_translation[2])]),
                bar=np.array([far[False] * drop + far[True] * (L - 0.5 * TIP_REGION - drop)]),
                force=np.array([wall_state(blade, result, "top", 0.0, z, s)["force"] * perimeter / pull for z, s in zip(zs, sides)]),
                outer=np.array([outer(0.0, z, s) / far[z > drop] for z, s in zip(zs, sides)]),
                outer_thin_side=np.array([outer(0.0, drop, 1) / far[True]]),
                outer_corner=np.array([outer(b / 2.0, drop, -1) / far[False]]))


PROBLEMS: Dict[str, Callable[..., BenchmarkResult]] = {"box_gravity": box_gravity, "box_centrifugal": box_centrifugal, "box_pressure": box_pressure,
            "tube_pressure": tube_pressure}

__all__ = ["ALPHA", "BOX", "BOX_PRESSURE_BULGE", "BoxSection", "PROBLEMS", "SANDWICH", "TUBE", "TUBE_LOAD", "TUBE_LOADS", "TUBE_STATES", "TUBE_VARIANTS",
           "TUBE_WALLS", "add_bredt_torque", "box_blade", "box_centrifugal", "box_convergence", "box_gravity",
           "box_pressure", "corner_translation", "enclosed_area", "tube_beam_theory", "tube_blade", "tube_free_strain", "tube_geometry",
           "tube_hygrothermal", "tube_hygrothermal_theory",
           "tube_mesh_change", "tube_pressure", "tube_response", "tube_wall"]
