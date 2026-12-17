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
    assert rc.tube_pressure("quad8_curved", 16, 20).ratio == pytest.approx(1.0, abs=0.003)


def test_convergence_refuses_an_unknown_case():
    with pytest.raises(ValueError, match="case must be"):
        rc.box_convergence("tube_pressure")
