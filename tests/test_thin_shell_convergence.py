"""The thin-shell convergence study (V11): graded meshes, ladders and the published values."""

import numpy as np
import pytest

from shell_fem.verification import thin_shell_convergence as tsc
from shell_fem.verification.shell_benchmarks import pinched_cylinder


def test_grading_one_is_the_uniform_mesh():
    uniform = pinched_cylinder("quad4_mitc4p", 8, thickness=0.3)
    assert pinched_cylinder("quad4_mitc4p", 8, thickness=0.3, grading=1.0).value == uniform.value


def test_grading_refuses_values_below_one_and_the_isogeometric_patches():
    with pytest.raises(ValueError, match="grading"):
        pinched_cylinder("quad4_mitc4p", 4, grading=0.5)
    with pytest.raises(ValueError, match="isogeometric"):
        pinched_cylinder("iga3", 4, grading=2.0)


@pytest.mark.parametrize("element, floor", [("quad4_mitc4p", 0.90), ("tri3_mitc3p", 0.88)])
def test_a_graded_mesh_resolves_the_thin_pinched_cylinder(element, floor):
    """At R/t = 1000 on 16 x 16 the uniform mesh is near 0.69; graded toward the load it is past 0.9."""
    uniform, graded = (tsc.convergence_ladder(element, (16,), grading=g)[0] for g in (1.0, 2.0))
    assert uniform.ratio < 0.72
    assert floor < graded.ratio < 1.0


def test_mitc4p_converges_on_the_thin_cylinder_rather_than_locking():
    rungs = tsc.convergence_ladder("quad4_mitc4p", (8, 16, 32))
    assert [r.ratio for r in rungs] == pytest.approx([0.366, 0.693, 0.893], abs=0.005)
    orders = tsc.observed_orders(rungs)
    assert orders[1] > orders[0] > 0.9


def test_observed_orders_of_a_quadratic_ladder():
    rungs = [tsc.Rung(n, 1.0 - 1.0 / n**2, 1.0 - 1.0 / n**2) for n in (4, 8, 16)]
    assert tsc.observed_orders(rungs) == pytest.approx([2.0, 2.0])
    assert np.isnan(tsc.observed_orders([tsc.Rung(4, 1.0, 1.0), tsc.Rung(8, 0.9, 0.9)])[0])


def test_ladder_needs_a_reference_off_the_thin_cylinder():
    with pytest.raises(ValueError, match="converged value"):
        tsc.convergence_ladder("quad4_mitc4p", (4,), thickness=3.0)


@pytest.mark.parametrize("problem, published, tolerance", [
    ("pinched_cylinder", "MITC4+", 0.01), ("pinched_cylinder", "MITC4", 0.01),
    ("scordelis_lo", "MITC4+", 0.01), ("scordelis_lo", "MITC4", 0.01),
    ("scordelis_lo", "MITC3+", 0.03), ("pinched_cylinder", "MITC3+", 0.07),
])
def test_counterparts_reproduce_the_published_values(problem, published, tolerance):
    """Ko et al. (2017), R/t = 100, N = 4 and 8. MITC3+ on the cylinder is the open gap of V11."""
    for _, ours, theirs in tsc.published_comparison(problem, published, (4, 8)):
        assert ours == pytest.approx(theirs, abs=tolerance)


def test_mitc4p_is_the_published_mitc4_on_flat_quads():
    """quad4_mitc4p is the membrane-locking tying alone: bilinear on the roof's flat quads."""
    (_, ours, mitc4), = tsc.published_comparison("scordelis_lo", "MITC4", (4,), element="quad4_mitc4p")
    assert ours == pytest.approx(mitc4, abs=0.005)
    (_, _, plus), = tsc.published_comparison("scordelis_lo", "MITC4+", (4,))
    assert plus - ours > 0.09
