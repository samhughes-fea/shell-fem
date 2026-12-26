"""Blade models on the kernel mesh, connections (RBE2 / RBE3) and beam section properties."""

import numpy as np
import pytest

from _kernel_labels import by_label

from shell_fem import (
    DOF,
    Airfoil,
    BladeBuilder,
    BoundaryConditions,
    CalculiXDeckWriter,
    AnalysisModel,
    CylindricalPanelBuilder,
    FSDTModel,
    Laminate,
    LoadCase,
    Ply,
    Station,
    StructuralGlobalSolver,
    add_reference_node,
    beam_section_properties,
    distributing_link,
    rigid_link,
)

import implicit_geometry_kernel.mesh as kernel_mesh
from implicit_geometry_kernel import BladeGeometry

WEBS = (0.15, 0.45)


def _segment(cfrp, length=6.0, h=0.05, cap_angles=(0.0, 0.0), element="quad8_curved"):
    """A prismatic NACA 0024 box-spar segment on the kernel's mesh, tip open."""
    af = Airfoil.naca4("0024")
    stations = [Station(0, 1.0, af, pitch_axis=0.25), Station(length, 1.0, af, pitch_axis=0.25)]
    skin = Laminate.from_angles(cfrp, [45, -45, 0, -45, 45], 0.25e-3)
    web = Laminate.from_angles(cfrp, [45, -45, -45, 45], 0.25e-3)
    cap = lambda a: Laminate.from_angles(cfrp, [a] * 12, 0.25e-3)  # noqa: E731
    geo = BladeGeometry(stations, "2D-F-LC-0R", skin.thickness, spar_cap_thickness=cap(0).thickness,
                        shear_web_thickness=web.thickness, web_positions=WEBS, pitch_axis=0.25, trailing_edge="pinch")
    mesh = kernel_mesh.shell_mesh(geo, h=h, zs=list(np.linspace(0.0, length, int(round(length / (2 * h))) + 1)))
    if element == "quad8_curved":
        mesh = kernel_mesh.quadratic_shell_mesh(mesh, geo)
    return BladeBuilder.from_shell_mesh(mesh, geo, exclude=("tip_closure",)).build(
        by_label(mesh, skin=skin, web=web, spar_cap_suction_surface=cap(cap_angles[0]),
                 spar_cap_pressure_surface=cap(cap_angles[1])), FSDTModel())


def _tube(aluminium, t, radius, length, n_round, n_span, element):
    """A circular tube (outer radius ``radius``) on the kernel's mesh of its mid-surface, tip open."""
    circle = Airfoil.ellipse(1.0, 161)
    stations = [Station(0, 2 * radius, circle, pitch_axis=0.5), Station(length, 2 * radius, circle, pitch_axis=0.5)]
    geo = BladeGeometry(stations, "0A-LC-0R", t, pitch_axis=0.5, trailing_edge="pinch")
    mesh = kernel_mesh.shell_mesh(geo, h=2 * np.pi * radius / n_round, zs=list(np.linspace(0.0, length, n_span + 1)))
    if element == "quad8_curved":
        mesh = kernel_mesh.quadratic_shell_mesh(mesh, geo)
    return BladeBuilder.from_shell_mesh(mesh, geo, exclude=("tip_closure",)).build(
        by_label(mesh, skin=Laminate([Ply(aluminium, t)])), FSDTModel())


def test_airfoils():
    naca = Airfoil.naca4("0018")
    assert naca.max_thickness == pytest.approx(0.18, rel=2e-3)
    assert naca.surface("upper", 0.3) == pytest.approx(-naca.surface("lower", 0.3))
    cambered = Airfoil.naca4("4412")
    assert cambered.surface("upper", 0.4) + cambered.surface("lower", 0.4) == pytest.approx(0.08, abs=2e-3)
    circle = Airfoil.ellipse(1.0)
    assert circle.thickness(0.5) == pytest.approx(1.0, rel=1e-6)
    # Selig order or reversed gives the same surfaces
    pts = np.array([[1, 0], [0.5, 0.1], [0, 0], [0.5, -0.05], [1, 0]], float)
    assert Airfoil(pts).surface("upper", 0.5) == pytest.approx(Airfoil(pts[::-1]).surface("upper", 0.5))
    with pytest.raises(ValueError):
        Airfoil.naca4("18")


def test_the_station_mesher_is_gone():
    with pytest.raises(TypeError, match="from_shell_mesh"):
        BladeBuilder([Station(0, 1, Airfoil.naca4("0018")), Station(1, 1, Airfoil.naca4("0018"))], [])


@pytest.mark.parametrize("element", ["quad4", "quad8_curved"])
def test_beam_properties_of_a_thin_tube(aluminium, element):
    t, R = 2e-3, 0.25
    blade = _tube(aluminium, t, R + 0.5 * t, 6.0, 32 if element == "quad4" else 16, 24, element)
    p = beam_section_properties(blade)
    E = aluminium.elastic.E1
    G = E / (2 * (1 + aluminium.elastic.v12))
    tol = 0.012 if element == "quad4" else 2e-3
    assert p.EA == pytest.approx(E * 2 * np.pi * R * t, rel=tol)
    assert p.EI_x == pytest.approx(E * np.pi * R**3 * t, rel=tol)
    assert p.EI_y == pytest.approx(E * np.pi * R**3 * t, rel=tol)
    assert p.GJ == pytest.approx(G * 2 * np.pi * R**3 * t, rel=tol)
    assert np.allclose(p.shear_centre, 0.0, atol=1e-5) and np.allclose(p.tension_centre, 0.0, atol=1e-5)
    assert p.mass_per_length == pytest.approx(aluminium.density * 2 * np.pi * R * t, rel=tol)
    assert np.allclose(p.bend_twist_coupling, 0.0, atol=1e-5)


@pytest.mark.parametrize("element", ["quad4", "quad8_curved"])
def test_the_kernel_mid_surface_keeps_the_torsion_of_a_thick_tube(aluminium, element):
    t = 0.06  # t / R
    blade = _tube(aluminium, t, 1.0, 8.0, 48 if element == "quad4" else 24, 16, element)
    G = aluminium.elastic.E1 / (2 * (1 + aluminium.elastic.v12))
    gj = beam_section_properties(blade).GJ / (G * 2 * np.pi * (1.0 - 0.5 * t) ** 3 * t)
    assert gj == pytest.approx(1.0, abs=0.01)


@pytest.mark.slow
def test_beam_properties_show_bend_twist_coupling_and_offset_centres(cfrp):
    plain = beam_section_properties(_segment(cfrp))
    assert max(np.abs(plain.bend_twist_coupling)) < 5e-3
    # box spar between the webs: the shear centre lies aft of the quarter chord, inside the box
    assert 0.0 < plain.shear_centre[0] < 0.2 and abs(plain.shear_centre[1]) < 2e-3
    assert 0.0 < plain.tension_centre[0] < 0.2
    # off-axis cap fibres: opposite angles on the two sides couple flap bending and twist,
    # equal angles (mirrored by the opposite normals) couple extension and twist
    bend_twist = beam_section_properties(_segment(cfrp, cap_angles=(20, -20)))
    ext_twist = beam_section_properties(_segment(cfrp, cap_angles=(20, 20)))
    S = bend_twist.stiffness
    assert abs(bend_twist.bend_twist_coupling[0]) > 0.2
    assert abs(S[0, 3]) / np.sqrt(S[0, 0] * S[3, 3]) < 0.05
    S = ext_twist.stiffness
    assert abs(S[0, 3]) / np.sqrt(S[0, 0] * S[3, 3]) > 0.1 and abs(ext_twist.bend_twist_coupling[0]) < 0.05


def test_rigid_and_distributing_links(aluminium):
    lam = Laminate([Ply(aluminium, 2e-3)])
    R, L = 0.25, 3.0
    named = CylindricalPanelBuilder(R, L, 12, 16, 0, 360, element="quad8_curved").build_named(lam, FSDTModel())
    mesh = named.mesh
    bcs = BoundaryConditions().clamp(named.nodes("x0"))
    ref = add_reference_node(mesh, (L, 0.0, 0.0))
    distributing_link(mesh, bcs, ref, named.nodes("x1"))
    E = aluminium.elastic.E1
    sol = StructuralGlobalSolver().solve(mesh, bcs, LoadCase().add_nodal_load(ref, DOF.UZ, 100.0))
    # Euler-Bernoulli plus a small Timoshenko shear term for a thin tube
    I, A = np.pi * R**3 * 2e-3, 2 * np.pi * R * 2e-3
    G = E / (2 * (1 + aluminium.elastic.v12))
    w = 100.0 * L**3 / (3 * E * I) + 100.0 * L / (0.5 * G * A)
    assert sol.node_displacement(ref)[2] == pytest.approx(w, rel=0.02)
    # RBE2: a rigid end keeps the section plane and round
    bcs2 = BoundaryConditions().clamp(named.nodes("x0"))
    ref2 = add_reference_node(mesh, (L, 0.0, 0.0))
    rigid_link(mesh, bcs2, ref2, named.nodes("x1"))
    bcs2.fix([ref], range(6))  # the unused RBE3 node from above
    sol2 = StructuralGlobalSolver().solve(mesh, bcs2, LoadCase().add_nodal_load(ref2, DOF.RX, 50.0))
    twist = sol2.node_displacement(ref2)[3]
    assert twist == pytest.approx(50.0 * L / (G * 2 * np.pi * R**3 * 2e-3), rel=0.01)
    for n in named.nodes("x1"):
        x = mesh.node_coordinates(n) - mesh.node_coordinates(ref2)
        assert np.allclose(sol2.node_displacement(n)[:3], np.cross([twist, 0, 0], x), atol=1e-12)
    with pytest.raises(ValueError, match="collinear"):
        distributing_link(mesh, BoundaryConditions(), ref, named.nodes("x1")[:1] * 3)


def test_links_are_written_to_decks(aluminium, tmp_path):
    lam = Laminate([Ply(aluminium, 2e-3)])
    named = CylindricalPanelBuilder(0.25, 1.0, 4, 8, 0, 360).build_named(lam, FSDTModel())
    bcs = BoundaryConditions().clamp(named.nodes("x0"))
    ref = add_reference_node(named.mesh, (1.0, 0.0, 0.0))
    distributing_link(named.mesh, bcs, ref, named.nodes("x1"))
    deck = CalculiXDeckWriter().write(AnalysisModel(named.mesh, bcs, LoadCase().add_nodal_load(ref, 2, 1.0)),
                                      tmp_path, "job").path.read_text(encoding="utf-8")
    assert deck.count("*EQUATION") == 6
