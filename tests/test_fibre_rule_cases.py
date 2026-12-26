"""Reference case R6: fibre angles from a ply book's rules, evaluated by the kernel, reach the elements."""

import pytest

structure = pytest.importorskip("implicit_geometry_kernel.structure")
if not hasattr(structure, "GeodesicFrom"):
    pytest.skip("needs kernel fibre rules (kernel decision 0051, v0.9.16)", allow_module_level=True)

import numpy as np  # noqa: E402

from shell_fem.verification import fibre_rule_cases as fc  # noqa: E402

H = 0.2  # coarse kernel mesh, flat Quad4: enough for the checks below


def test_the_bare_cylinder_matches_the_thin_tube():
    got = fc.tape_tube_case(1.0, H, tape=False, quadratic=False)
    closed = fc.bare_tube_closed_form()
    assert got.axial_extension == pytest.approx(closed["axial_extension"], rel=0.005)
    assert got.torque_twist == pytest.approx(closed["torque_twist"], rel=0.01)
    assert abs(got.axial_twist) < 1e-12 and abs(got.torque_extension) < 1e-12


@pytest.mark.slow
def test_on_a_cylinder_the_geodesic_rule_is_the_constant_angle():
    rule = fc.tape_tube_case(1.0, H, quadratic=False)
    const = fc.tape_tube_case(1.0, H, rule=False, quadratic=False)
    for q in ("axial_extension", "axial_twist", "torque_twist"):
        assert getattr(rule, q) == pytest.approx(getattr(const, q), rel=1e-8)
    assert abs(rule.axial_twist) > 1e-5  # the off-axis tape couples extension and twist


def test_on_a_cone_each_elements_angle_follows_clairaut():
    z, kernel, clairaut = fc.tape_angles(0.6, H)
    assert len(z) > 50
    # R6 (V12): the kernel interpolates its tows at the element's centroid
    assert np.abs(kernel - clairaut).max() < 0.05
    assert kernel.max() - kernel.min() > 3.0  # the angle varies element by element


def test_a_taped_element_carries_the_wall_and_the_tape():
    """SO-005: an element under a layer extent has the extents' layers alone, so the wall must be one."""
    blade, sm = fc.tape_tube(0.6, 0.3, quadratic=False)
    taped = [i for i, keys in enumerate(sm.layers) if "tape" in keys]
    assert taped and all(tuple(sm.layers[i]) == ("wall", "tape") for i in taped)
    laminates = [e.laminate for e in (blade.mesh.element(i) for i in blade.element_sets["all"])]
    total = fc.TUBE["wall"] + fc.TAPE["thickness"]
    thick = [lam for lam in laminates if lam.thickness == pytest.approx(total)]
    assert len(thick) == len(taped)
    # the outer surface is smooth: the stack hangs inwards from it
    assert all(lam.offset == pytest.approx(-0.5 * fc.TAPE["thickness"]) for lam in thick)
    assert all(lam.thickness == pytest.approx(fc.TUBE["wall"]) for lam in laminates if lam not in thick)


def test_the_stand_in_book_binds_like_plybook():
    lam = fc.ply_book()(("skin_suction_surface", "tape"), (0.004, 0.002), 1.0, angles=(np.nan, 0.5))
    assert [round(p.angle, 9) for p in lam.plies] == [0.0, 90.0, 90.0, 0.0, round(np.degrees(0.5), 9)]
    lam = fc.ply_book()(("tape",), (0.002,), 1.0)
    assert lam.plies[0].angle == fc.TAPE["angle"]
