"""Blade models on the kernel's default (medial) trailing edge: the bond's laminate and the pressed skins."""

import numpy as np
import pytest

from laminate_constitutive_model import FSDTModel, Laminate, create_default_library
from shell_fem import BladeBuilder, BoundaryConditions, LoadCase, StructuralGlobalSolver
from shell_fem.pre_processing.load_library.blade_loads import add_sectional_force
from shell_fem.pre_processing.mesh_library.blade_trailing_edge import pressed_bond_laminate, pressed_skin_laminate

geometry = pytest.importorskip("implicit_geometry_kernel")
kernel_mesh = pytest.importorskip("implicit_geometry_kernel.mesh")

BOND = "trailing_edge_bond"


@pytest.fixture(scope="module")
def cards():
    lib = create_default_library()
    return lib.get("E-glass/epoxy"), lib.get("T300/5208")


def _blade(skin, twist=0.0, tip_chord=1.0, h=0.1, key="0A-LC-0R", length=0.4):
    airfoil = geometry.Airfoil.naca4("0024")
    stations = [geometry.Station(0.0, 1.0, airfoil, pitch_axis=0.3),
                geometry.Station(length, tip_chord, airfoil, twist=twist, pitch_axis=0.3)]
    webs = {} if key.startswith("0A") else dict(spar_cap_thickness=0.004, shear_web_thickness=0.002,
                                                web_positions=(0.18, 0.48))
    geo = geometry.BladeGeometry(stations, key, skin, pitch_axis=0.3, **webs)
    return geo, kernel_mesh.shell_mesh(geo, h=h, zs=np.linspace(0.0, length, 3))


def _normal(mesh, i):
    p = np.asarray(mesh.nodes)[list(mesh.elements[i])]
    return np.sum(np.cross(p, np.roll(p, -1, axis=0)), axis=0)


def test_pressed_laminates(cards):
    glass, carbon = cards
    top = Laminate.from_angles(glass, [45, 0], 0.001)
    bottom = Laminate.from_angles(carbon, [30, 90], 0.002)
    bond = pressed_bond_laminate(top, bottom, 0.003)
    assert [(p.material.name, p.angle) for p in bond.plies] == [
        (carbon.name, -90), (carbon.name, -30), (glass.name, 45), (glass.name, 0)]
    assert [p.thickness for p in bond.plies] == pytest.approx([0.001, 0.001, 0.0005, 0.0005])
    assert bond.offset == 0.0
    skin = pressed_skin_laminate(top, 0.75)
    assert skin.thickness == pytest.approx(0.0015)
    assert skin.offset + 0.5 * skin.thickness == pytest.approx(top.offset + 0.5 * top.thickness)  # outer face kept
    with pytest.raises(ValueError, match="positive"):
        pressed_bond_laminate(top, bottom, 0.0)
    with pytest.raises(ValueError, match="fraction"):
        pressed_skin_laminate(top, 0.0)


@pytest.mark.parametrize("layered", [False, True])
@pytest.mark.parametrize("quadratic", [False, True])
def test_the_bond_holds_both_skins_each_on_its_own_face(cards, layered, quadratic):
    glass, carbon = cards
    geo, linear = _blade(0.003, twist=20.0, tip_chord=0.7)
    mesh = kernel_mesh.quadratic_shell_mesh(linear, geo) if quadratic else linear
    suction, pressure = Laminate.from_angles(glass, [30, 0], 0.0015), Laminate.from_angles(carbon, [60, 90, 0], 0.001)
    walls = {"skin_suction_surface": suction, "skin_pressure_surface": pressure}

    def laminate_for(keys, thicknesses, z):
        return walls[keys[0].split(":")[0]]

    builder = BladeBuilder.from_shell_mesh(mesh, geo, exclude=("tip_closure",))
    blade = builder.build_layered(laminate_for, FSDTModel()) if layered else builder.build(walls, FSDTModel())
    skins = {side: np.sum([_normal(linear, i) for i, s in enumerate(linear.partition)
                           if side in s and i in _beside_bond(linear)], axis=0) for side in walls}
    bonds = blade.elements(BOND)
    assert len(bonds) == linear.surface.count(BOND) > 0
    for i, eids in enumerate(blade.source_elements):
        if linear.surface[i] != BOND:
            continue
        lam = blade.mesh.element(eids[0]).laminate
        # the kernel does not promise which way the bond's normal points, so read it off the mesh
        top, bottom = sorted(walls, key=lambda side: skins[side] @ _normal(linear, i), reverse=True)
        assert skins[top] @ _normal(linear, i) > 0.0 > skins[bottom] @ _normal(linear, i)
        assert [(p.material.name, p.angle) for p in lam.plies] == (
            [(p.material.name, -p.angle) for p in reversed(walls[bottom].plies)]
            + [(p.material.name, p.angle) for p in walls[top].plies])
        assert lam.thickness == pytest.approx(linear.thickness[i])
        assert lam.offset == 0.0


def _beside_bond(mesh):
    nodes = {n for i, s in enumerate(mesh.surface) if s == BOND for n in mesh.elements[i]}
    return {i for i, s in enumerate(mesh.surface) if s == "skin" and len(nodes & set(mesh.elements[i])) == 2}


def _section(rows):
    """Area, chordwise centroid and edgewise second moment from (area, centroid, own moment) rows."""
    a, x, own = (np.array(c) for c in zip(*rows))
    centre = a @ x / a.sum()
    return np.array([a.sum(), centre, a @ (x - centre) ** 2 + own.sum()])


def _solid_section(geo):
    """The same properties of the kernel's exact solid section, without the sandwich core."""
    solid = kernel_mesh.section_solid_mesh(geo.section_at(0.0), element_size=0.01, order=2)
    nodes, rows = np.asarray(solid.nodes)[:, :2], []
    for conn, region in zip(solid.elements, solid.region):
        if "core" in region:
            continue
        k = len(conn) // 2
        ring = nodes[[n for pair in zip(conn[:k], conn[k:]) for n in pair]]
        middle = ring.mean(axis=0)
        for a, b in zip(ring, np.roll(ring, -1, axis=0)):
            u, v = a - middle, b - middle
            area, x = 0.5 * abs(u[0] * v[1] - u[1] * v[0]), np.array([middle[0], a[0], b[0]])
            rows.append((area, x.mean(), area / 12.0 * np.sum((x - x.mean()) ** 2)))
    return _section(rows)


def test_trailing_edge_material_is_counted_once(cards):
    # A 12 mm skin on a 1 m chord: whole skins ahead of the bond overlap, which puts the edgewise
    # second moment 1.4% above the kernel's exact solid section. Pressed, it is within 0.2%.
    glass, _ = cards
    t = 0.012
    geo, mesh = _blade(t, h=0.03)
    builder = BladeBuilder.from_shell_mesh(mesh, geo, exclude=("tip_closure",))
    blade = builder.build_layered(lambda keys, ts, z: Laminate.from_angles(glass, [0] * len(keys), t), FSDTModel())
    nodes = np.asarray(mesh.nodes)

    def shell_section(pressed):
        rows = []
        for i, eids in enumerate(blade.source_elements):
            if not eids or mesh.owner_z[i] > 0.0:
                continue
            lam = blade.mesh.element(eids[0]).laminate
            wall, offset = (lam.thickness, lam.offset) if pressed else (sum(mesh.layer_thicknesses[i]), 0.0)
            p = nodes[list(mesh.elements[i])]
            a, b = p[p[:, 2] < 1e-9][:, :2]
            n = _normal(mesh, i)
            n = n / np.linalg.norm(n)
            width = np.linalg.norm(b - a)
            rows.append((width * wall, 0.5 * (a + b)[0] + offset * n[0],
                         width * wall * ((b - a)[0] ** 2 + (wall * n[0]) ** 2) / 12.0))
        return _section(rows)

    exact = _solid_section(geo)
    assert np.abs(shell_section(True) / exact - 1.0).max() < 2.0e-3
    assert shell_section(False)[2] / exact[2] - 1.0 > 0.01


def test_a_default_blade_solves_and_the_bond_can_be_left_out(cards):
    glass, carbon = cards
    geo, mesh = _blade(0.003, twist=5.0, tip_chord=0.8, key="2D-F-LC-0R", length=2.0, h=0.2)
    skin, web = Laminate.from_angles(glass, [45, 0, -45], 0.001), Laminate.from_angles(glass, [45, -45], 0.001)
    walls = {"skin_suction_surface": skin, "skin_pressure_surface": skin, "shear_web_0": web, "shear_web_1": web}
    for label in {name for layers in mesh.layers for name in layers if name.startswith("spar_cap")}:
        walls[label] = Laminate.from_angles(carbon, [0], 0.004)
    tips = []
    for exclude in (("tip_closure",), ("tip_closure", BOND)):
        blade = BladeBuilder.from_shell_mesh(mesh, geo, exclude=exclude).build(walls, FSDTModel())
        assert (BOND in blade.element_sets) == (BOND not in exclude)
        bcs = BoundaryConditions().clamp(blade.node_sets["root"])
        load = add_sectional_force(LoadCase("flap"), blade, lambda z: (0.0, 100.0, 0.0))
        solution = StructuralGlobalSolver().solve(blade.mesh, bcs, load)
        tips.append(np.mean([solution.node_displacement(n)[1] for n in blade.node_sets["tip"]]))
    assert tips[0] > 0.0
    assert tips[1] == pytest.approx(tips[0], rel=0.02)
