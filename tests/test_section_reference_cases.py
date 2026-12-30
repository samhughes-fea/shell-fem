"""Reference cases for the section model (V12): R1, the short cantilever boxes."""

import numpy as np
import pytest

from shell_fem.pre_processing.load_library.blade_loads import add_sectional_torque
from shell_fem.pre_processing.load_library.load_case import LoadCase
from shell_fem.verification import section_reference_cases as rc


def test_box_blade_sets_and_outward_normals():
    blade = rc.box_blade("quad8", 2)
    counts = {name: len(blade.elements(name)) for name in ("right", "top", "left", "bottom")}
    assert counts == {"right": 24, "top": 48, "left": 24, "bottom": 48}      # 2 x 12 and 4 x 12
    assert len(blade.elements("skin")) == 144
    for name, outward in (("right", (1, 0, 0)), ("top", (0, 1, 0)), ("left", (-1, 0, 0)), ("bottom", (0, -1, 0))):
        normal = np.asarray(blade.mesh.element(blade.elements(name)[0]).frame)[2]
        assert np.allclose(normal, outward, atol=1e-12)
    z = np.array([blade.mesh.node_coordinates(k)[2] for k in blade.nodes("tip")])
    assert np.allclose(z, rc.BOX["length"])


def test_box_section_properties():
    s = rc.BoxSection(0.4, 0.2, 0.008)
    assert s.area == pytest.approx(0.0096)
    assert s.second_moment_x == pytest.approx(2 * 0.4 * 0.008 * 0.01 + 2 * 0.008 * 0.2 ** 3 / 12)
    assert s.shear_area_y == pytest.approx(0.0032)


def test_gravity_tends_to_the_timoshenko_beam_as_the_box_lengthens():
    """Shear lag in the wide flanges: 5% at L = 3b, gone at L = 12b."""
    short = rc.box_gravity("quad8", 2)
    assert short.ratio == pytest.approx(1.049, abs=0.003)
    assert rc.box_gravity("quad8", 2, length=4.8).ratio == pytest.approx(1.0, abs=0.002)


def test_centrifugal_matches_the_bar_without_poisson():
    assert rc.box_centrifugal("quad8", 2, poisson=0.0).ratio == pytest.approx(1.0, abs=1e-5)
    assert rc.box_centrifugal("quad8", 2).ratio == pytest.approx(0.9765, abs=0.002)


def test_box_pressure_is_at_its_converged_bulge():
    r = rc.box_pressure("quad8", 2)
    assert r.ratio == pytest.approx(1.0, abs=0.002)
    assert r.value > 0.0        # the wall bulges outward


def test_box_loads_are_in_equilibrium_with_the_root():
    blade = rc.box_blade("quad8", 2)
    gravity = rc._run(blade, LoadCase("gravity").add_body_load((0.0, -rc.GRAVITY, 0.0)))
    weight = rc.RHO * rc.BoxSection(0.4, 0.2, 0.008).area * rc.BOX["length"] * rc.GRAVITY
    assert gravity.root_load[1] == pytest.approx(weight, rel=1e-9)
    pressure = rc._run(blade, LoadCase("pressure").add_pressure(1.0e4))
    assert np.allclose(pressure.root_load[:3], 0.0, atol=1e-6)      # internal pressure is self-balanced


def test_tube_pressure_matches_the_membrane_closed_form():
    assert rc.tube_pressure("quad8_curved", 16, 20).ratio == pytest.approx(1.0, abs=2e-4)


def test_convergence_refuses_an_unknown_case():
    with pytest.raises(ValueError, match="case must be"):
        rc.box_convergence("tube_pressure")


# ------------------------------------------------------------------------------------- R2
@pytest.fixture(scope="module")
def straight_tube():
    pytest.importorskip("implicit_geometry_kernel")
    return rc.tube_response("straight", "aluminium", 0.3)


def test_straight_aluminium_tube_matches_beam_theory(straight_tube):
    """Timoshenko bending and the bar within 0.3%, Bredt torsion within 2% (the wall is t / b = 0.08 thick)."""
    beam = rc.tube_beam_theory()
    ratios = {name: straight_tube[name][k] / beam[name] for k, name in enumerate(rc.TUBE_LOADS)}
    assert ratios["fx"] == pytest.approx(1.0, abs=0.003)
    assert ratios["fy"] == pytest.approx(1.0, abs=0.003)
    assert ratios["fz"] == pytest.approx(1.0, abs=0.003)
    assert ratios["mz"] == pytest.approx(1.015, abs=0.005)


def test_straight_tube_has_no_coupling(straight_tube):
    for k, name in enumerate(rc.TUBE_LOADS):
        direct = abs(straight_tube[name][k])
        others = np.array([value for i, value in enumerate(straight_tube[name]) if i != k])
        assert np.all(np.abs(others) < 1e-4 * direct)


def test_bredt_torque_carries_the_torque_and_no_force():
    pytest.importorskip("implicit_geometry_kernel")
    blade = rc.tube_blade("pretwisted", "aluminium", 0.3)
    t, c = rc.TUBE["wall"], rc.TUBE["chord"]
    assert rc.enclosed_area(blade) == pytest.approx(np.pi * (c - t) * (c / 2 - t) / 4.0, rel=0.01)
    result = rc._run(blade, rc.add_bredt_torque(LoadCase("mz"), blade, 1000.0))
    assert result.applied_load[5] == pytest.approx(1000.0 * rc.TUBE["length"], rel=0.01)
    assert np.all(np.abs(result.applied_load[:3]) < 1.0)


def test_part_of_the_sectional_torque_pushes_on_an_elliptical_wall():
    """PR-004: ``add_sectional_torque`` is m/J e_z x r, so this ellipse takes 22% of it normal to the wall and ovalises."""
    pytest.importorskip("implicit_geometry_kernel")
    blade = rc.tube_blade("straight", "aluminium", 0.1)
    load = add_sectional_torque(LoadCase("r"), blade, lambda z: 1000.0)
    pushed = total = 0.0
    for part in load.tractions:
        for e in part.element_ids:
            element = blade.mesh.element(e)
            for xi, eta, w in element.load_rule():
                x, n = np.asarray(element.global_coordinates(xi, eta)), element.point_frame(xi, eta)[2]
                t, dA = np.asarray(part.traction(x)), element.jacobian(xi, eta)[1] * w
                along_normal = (t @ n) * n
                pushed += dA * (x[0] * along_normal[1] - x[1] * along_normal[0])
                total += dA * (x[0] * t[1] - x[1] * t[0])
    assert total == pytest.approx(1000.0 * rc.TUBE["length"], rel=1e-6)
    assert pushed / total == pytest.approx(0.224, abs=0.005)
    result, flow = rc._run(blade, load), rc._run(blade, rc.add_bredt_torque(LoadCase("mz"), blade, 1000.0))
    assert result.applied_load[5] == pytest.approx(flow.applied_load[5], rel=0.01)
    assert result.tip_twist / flow.tip_twist == pytest.approx(1.53, abs=0.03)


def test_pretwist_softens_the_elliptical_tube_in_torsion_and_couples_extension(straight_tube):
    """30 degrees of pretwist: 30% more twist under torque, and an axial force twists the tube."""
    twisted = rc.tube_response("pretwisted", "aluminium", 0.3)
    assert twisted["mz"][3] / straight_tube["mz"][3] == pytest.approx(1.298, abs=0.01)
    assert abs(twisted["fz"][3]) > 1e-6 and abs(straight_tube["fz"][3]) < 1e-10
    assert rc.tube_mesh_change(twisted, twisted) == 0.0


def test_off_axis_wall_couples_extension_and_twist():
    pytest.importorskip("implicit_geometry_kernel")
    r = rc.tube_response("straight", "off_axis", 0.3)
    assert abs(r["fz"][3]) > 10.0 * abs(r["fz"][2])          # twist (rad) against extension (m) under an axial force
    assert abs(r["mz"][2]) > 1e-5                             # extension under torque
    assert rc.tube_wall("off_axis").thickness == pytest.approx(rc.TUBE["wall"])
    assert rc.tube_wall("aluminium").thickness == pytest.approx(rc.TUBE["wall"])


# ------------------------------------------------------------------------------------- R3
def test_tapered_beam_theory_reduces_to_the_uniform_tube():
    uniform, same = rc.tube_beam_theory(), rc.tube_beam_theory(taper=1.0)
    assert uniform == same
    L, t = rc.TUBE["length"], rc.TUBE["wall"]
    a, b = (rc.TUBE["chord"] - t) / 2.0, (rc.TUBE["chord"] * rc.TUBE["thickness_ratio"] - t) / 2.0
    h = ((a - b) / (a + b)) ** 2
    perimeter = np.pi * (a + b) * (1.0 + 3.0 * h / (10.0 + np.sqrt(4.0 - 3.0 * h)))          # Ramanujan
    assert uniform["fz"] == pytest.approx(rc.TUBE_LOAD * L ** 2 / (2.0 * rc.E * perimeter * t), rel=1e-5)
    tapered = rc.tube_beam_theory(taper=0.5)
    assert all(tapered[name] > uniform[name] for name in rc.TUBE_LOADS)


def test_tapered_aluminium_tube_against_the_stationwise_beam():
    """Taper stiffens bending by 1 to 2% over a beam with each station's section; extension and torsion agree."""
    pytest.importorskip("implicit_geometry_kernel")
    r, beam = rc.tube_response("tapered", "aluminium", 0.3), rc.tube_beam_theory(taper=0.5)
    ratios = {name: r[name][k] / beam[name] for k, name in enumerate(rc.TUBE_LOADS)}
    assert ratios["fx"] == pytest.approx(0.984, abs=0.004)      # 0.988 on the example's fine mesh
    assert ratios["fy"] == pytest.approx(0.974, abs=0.004)      # 0.978
    assert ratios["fz"] == pytest.approx(0.997, abs=0.004)      # 0.999
    assert ratios["mz"] == pytest.approx(0.997, abs=0.004)      # 1.004


def test_bredt_torque_follows_the_taper():
    pytest.importorskip("implicit_geometry_kernel")
    blade = rc.tube_blade("tapered", "aluminium", 0.3)
    root, tip = rc.enclosed_area(blade, 0.0), rc.enclosed_area(blade, rc.TUBE["length"])
    assert tip < 0.3 * root
    result = rc._run(blade, rc.add_bredt_torque(LoadCase("mz"), blade, 1000.0))
    assert result.applied_load[5] == pytest.approx(1000.0 * rc.TUBE["length"], rel=0.01)


def test_sandwich_wall_is_the_tube_wall_thickness_and_softer_in_torsion():
    pytest.importorskip("implicit_geometry_kernel")
    wall = rc.tube_wall("sandwich")
    assert wall.thickness == pytest.approx(rc.TUBE["wall"])
    assert len(wall.plies) == 5
    sandwich, cross_ply = rc.tube_response("straight", "sandwich", 0.3), rc.tube_response("straight", "cross_ply", 0.3)
    assert sandwich["mz"][3] / cross_ply["mz"][3] == pytest.approx(3.84, abs=0.05)   # a quarter of the carbon


# ------------------------------------------------------------------------------------- R4
def test_free_strain_of_the_aluminium_wall_is_alpha_delta_t():
    eps = rc.tube_free_strain("aluminium", rc.TUBE_STATES["heated"])
    assert np.allclose(eps, [rc.ALPHA * 50.0, rc.ALPHA * 50.0, 0.0], rtol=1e-12, atol=1e-18)
    assert np.allclose(rc.tube_free_strain("aluminium", rc.TUBE_STATES["gradient"]), 0.0, atol=1e-15)
    theory = rc.tube_hygrothermal_theory("off_axis", rc.TUBE_STATES["heated"])
    assert theory["twist"] > 0.0 and theory["distortion"] == 0.0


def test_heated_aluminium_tube_takes_its_free_strain():
    """Extension 0.6% over alpha dT L (the clamp holds the root's hoop strain); the section grows without distorting."""
    pytest.importorskip("implicit_geometry_kernel")
    fe = rc.tube_hygrothermal("aluminium", "heated", 0.2)
    theory = rc.tube_hygrothermal_theory("aluminium", rc.TUBE_STATES["heated"])
    assert fe["extension"] / theory["extension"] == pytest.approx(1.0064, abs=0.002)
    assert fe["growth"] / theory["growth"] == pytest.approx(1.004, abs=0.003)
    assert abs(fe["distortion"]) < 0.03 * theory["growth"]
    assert abs(fe["twist"]) < 1e-9


def test_heated_aluminium_tube_keeps_its_shape_on_the_curved_mesh():
    """The case that found SO-002: the curved elements used to distort this section by 0.6 of its growth."""
    pytest.importorskip("implicit_geometry_kernel")
    fe = rc.tube_hygrothermal("aluminium", "heated", 0.2, flat=False)
    theory = rc.tube_hygrothermal_theory("aluminium", rc.TUBE_STATES["heated"])
    assert fe["growth"] / theory["growth"] == pytest.approx(1.004, abs=0.004)
    assert abs(fe["distortion"]) < 0.03 * theory["growth"]


def test_heated_off_axis_tube_twists_by_its_free_shear():
    """Tip twist 1.3% under gamma P L / (2 A): the clamp holds the root's warping. Moisture gives the same ratio."""
    pytest.importorskip("implicit_geometry_kernel")
    heated, moist = (rc.tube_hygrothermal("off_axis", state, 0.2) for state in ("heated", "moist"))
    theory = rc.tube_hygrothermal_theory("off_axis", rc.TUBE_STATES["heated"])
    wet = rc.tube_hygrothermal_theory("off_axis", rc.TUBE_STATES["moist"])
    assert heated["twist"] / theory["twist"] == pytest.approx(0.9874, abs=0.003)
    assert heated["extension"] / theory["extension"] == pytest.approx(1.0034, abs=0.002)
    assert moist["twist"] / wet["twist"] == pytest.approx(heated["twist"] / theory["twist"], rel=1e-3)


def test_gradient_through_the_wall_of_a_closed_tube_moves_little():
    pytest.importorskip("implicit_geometry_kernel")
    fe = rc.tube_hygrothermal("sandwich", "gradient", 0.2)
    free = rc.tube_hygrothermal_theory("sandwich", rc.TUBE_STATES["heated"])
    assert abs(fe["extension"]) < 0.005 * free["extension"]
    assert abs(fe["growth"]) < 0.005 * free["growth"]
    assert abs(fe["twist"]) < 1e-9


# ------------------------------------------------------------------------------------- R5
def test_wall_state_reads_the_beam_stress_away_from_the_ends():
    """Uniform pull: N_zz is F / P everywhere on a uniform box, on either side of an element line."""
    blade = rc.box_blade("quad8", 2)
    pull = LoadCase("pull").add_traction((0.0, 0.0, 1.0e5 / (1.2 * rc.TIP_REGION)), rc._tip_elements(blade, "skin"))
    result = rc._run(blade, pull)
    for side in (-1, 0, 1):
        assert rc.wall_state(blade, result, "top", 0.05, 0.6, side)["force"] == pytest.approx(1.0e5 / 1.2, rel=5e-3)
    with pytest.raises(ValueError):
        rc.wall_state(blade, result, "top", 0.5, 0.6)


def test_clamp_stress_shear_lag_and_restrained_warping():
    c = rc.box_clamp_stress(n=2)
    assert c["shear_centre_root"][0] == pytest.approx(0.836, abs=0.005)            # shear lag: the wall's middle lags
    assert c["shear_corner_root"][0] > 1.3                                        # and the corner leads (singular)
    assert np.allclose(c["shear_corner"][2:], [0.989, 0.999], atol=0.003)         # the beam's stress from 0.4 m out
    assert np.allclose(c["shear_centre"][2:], [1.008, 1.0005], atol=0.003)
    assert np.allclose(c["torque_corner"], [-0.212, -0.160, -0.104, -0.059], atol=0.004)   # warping held at the clamp
    assert np.all(np.diff(np.abs(c["torque_corner"])) < 0.0)                      # and dying away along the span


def test_ply_drop_bends_the_wall_and_carries_the_force_through():
    d = rc.box_ply_drop(n=2)
    assert np.allclose(d["force"], 1.0, atol=0.015)
    assert d["outer"][3] == pytest.approx(1.66, abs=0.02) and d["outer_thin_side"][0] == pytest.approx(0.606, abs=0.01)
    assert d["extension"][0] / d["bar"][0] == pytest.approx(1.028, abs=0.004)
    thick, thin = rc.ply_drop_walls()
    assert thick.z_interfaces[-1] == pytest.approx(thin.z_interfaces[-1])         # the outer face does not move


# ------------------------------------------------------------------------------------- R7
def test_general_card_in_the_fibre_axes_is_the_library_card():
    from laminate_constitutive_model import Laminate, Ply, integrate_abd
    from laminate_constitutive_model.laminate_materials import create_default_library

    card, general = create_default_library().get("T300/5208"), rc.general_card()
    for angles in ((0.0, 90.0, 90.0, 0.0), (30.0, -45.0, 60.0)):
        a = np.asarray(integrate_abd(Laminate([Ply(card, 1.0e-3, x) for x in angles])))
        b = np.asarray(integrate_abd(Laminate([Ply(general, 1.0e-3, x) for x in angles])))
        assert np.abs(a - b).max() < 1e-12 * np.abs(a).max()


def test_general_wall_is_the_off_axis_wall_given_as_a_material():
    from laminate_constitutive_model import integrate_abd

    a, b = (np.asarray(integrate_abd(rc.tube_wall(name))) for name in ("off_axis", "general"))
    assert np.abs(a - b).max() < 1e-12 * np.abs(a).max()
    assert abs(a[0, 2]) > 0.1 * a[0, 0]                      # the wall couples extension and shear


def test_tube_of_a_general_material_answers_as_the_off_axis_tube():
    pytest.importorskip("implicit_geometry_kernel")
    ply, material = rc.tube_response("straight", "off_axis", 0.3), rc.tube_response("straight", "general", 0.3)
    for name in rc.TUBE_LOADS:
        assert np.abs(ply[name] - material[name]).max() < 1e-8 * np.abs(ply[name]).max()
    assert abs(material["fz"][3]) > 10.0 * abs(material["fz"][2])      # extension-twist coupling is there to be matched
