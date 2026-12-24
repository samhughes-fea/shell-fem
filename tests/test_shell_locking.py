"""The locking test: curved shells at R/t = 10, 100 and 1000 against a fine curved Quad8.

The full table and figure are in examples/27_shell_obstacle_course (locking_sweep.png).
A textbook element keeps its ratio as the shell thins; these tests hold the ones that
do, and record the locking of the displacement-based Tri6 membrane that MITC6 removes.
"""

import warnings

import pytest

from shell_fem.verification.shell_benchmarks import SLENDERNESS, locking_sweep


def sweep(problem, element, n=8):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return locking_sweep(problem, element, n, reference_n=32)


@pytest.mark.parametrize("element", ["quad4", "quad4_curved", "quad8_curved"])
@pytest.mark.slow
def test_hemisphere_does_not_lock(element):
    points = sweep("pinched_hemisphere", element)
    assert [p.slenderness for p in points] == list(SLENDERNESS)
    assert all(p.ratio == pytest.approx(1.0, abs=0.05) for p in points)


@pytest.mark.slow
def test_curved_quad8_roof_does_not_lock():
    assert all(p.ratio == pytest.approx(1.0, abs=0.03) for p in sweep("scordelis_lo", "quad8_curved"))


def test_mitc6_tri6_does_not_lock_on_the_thin_hemisphere():
    # MITC6-type membrane tying: 0.987, 0.985 and 0.980 on 8 x 8
    assert all(p.ratio == pytest.approx(1.0, abs=0.03) for p in sweep("pinched_hemisphere", "tri6"))


def test_displacement_membrane_tri6_locks():
    # the earlier membrane, kept as membrane="standard": 0.05 at R/t = 1000 on 8 x 8
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        thick, _, thin = locking_sweep("pinched_hemisphere", "tri6", 8, reference_n=32, membrane="standard")
    assert thick.ratio > 0.95
    assert thin.ratio < 0.1
