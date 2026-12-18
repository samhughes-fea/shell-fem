"""Reference cases for the section model (V12): R1, the short cantilever boxes."""

import numpy as np
import pytest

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
