"""Example 35's convergence ladder refines the shear webs, where the blade collapses, at its stated ratio.

The blade collapses by shear-web buckling, so the ladder's GCI is only meaningful if each
level puts 1.5 times as many elements through the web depth as the last. Example 30's
whole-blade ladder, which Example 35 used first, gave 2, 3 and 4 (bug log EX-001).
"""

import importlib
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("implicit_geometry_kernel.mesh")
pytest.importorskip("matplotlib")

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


@pytest.fixture(scope="module")
def example():
    for path in (EXAMPLES, EXAMPLES / "29_full_blade_loading", EXAMPLES / "35_blade_collapse"):
        sys.path.insert(0, str(path))
    try:
        yield importlib.import_module("blade_collapse")
    finally:
        for path in (EXAMPLES, EXAMPLES / "29_full_blade_loading", EXAMPLES / "35_blade_collapse"):
            sys.path.remove(str(path))


def web_elements_through_depth(example, mesh: str, z: float = 1.3) -> float:
    """Web elements per web in the span bay that holds ``z``, on the linear mesh of one ladder level."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        b = example.blade(**example.mesh_options(mesh, curved=False))
    stations = np.asarray(b.span_positions, float)
    k = int(np.searchsorted(stations, z))
    lo, hi = stations[k - 1], stations[k]
    count = 0
    for e in b.element_sets["webs"]:
        zc = np.mean([b.mesh.node_coordinates(n)[2] for n in b.mesh.element(e).node_ids])
        count += lo < zc < hi
    return count / 2  # two webs


@pytest.mark.slow
def test_ladder_refines_the_webs_at_its_ratio(example):
    depth = [web_elements_through_depth(example, m) for m in example.LADDER]
    assert np.allclose(np.diff(depth) / np.asarray(depth[:-1]), 0.5), depth


def test_convergence_caps_the_observed_order(example):
    order, extrapolated, gci = example.convergence(1.305, 1.281, 1.2797)
    assert order > 2.0
    assert extrapolated == pytest.approx(1.2797 - 0.0013 / 1.25, rel=1e-9)
    assert gci == pytest.approx(1.25 * 0.0013 / 1.25 / 1.2797, rel=1e-9)
