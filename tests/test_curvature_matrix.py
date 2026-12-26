"""The curvature validation matrix (V11): its problems, its claim logic and its saved results."""

import json
from pathlib import Path

import numpy as np
import pytest

from laminate_constitutive_model import CLPTModel
from shell_fem.verification import curvature_matrix as cm
from shell_fem.verification.shell_benchmarks import (LOCKING_PROBLEMS, hyperboloid, isotropic_laminate,
                                                   navier_plate_centre, simply_supported_plate)

RESULTS = Path(__file__).resolve().parents[1] / "examples" / "39_curvature_matrix" / "results.json"


@pytest.fixture(scope="module")
def saved():
    return json.loads(RESULTS.read_text(encoding="utf-8"))


def test_navier_fsdt_tends_to_kirchhoff_as_the_plate_thins():
    lam = isotropic_laminate(1.0e7, 0.3, 1e-3)
    thin = navier_plate_centre(lam, 1.0, 1.0, CLPTModel()) / navier_plate_centre(lam, 1.0, 1.0)
    assert thin == pytest.approx(1.0, abs=1e-5)
    D = 1.0e7 / (12 * (1 - 0.09))
    assert navier_plate_centre(isotropic_laminate(1.0e7, 0.3, 1.0), 1.0, 1.0, CLPTModel()) == pytest.approx(
        0.00406235 / D, rel=1e-5)  # Timoshenko's 0.00406 q a^4 / D


@pytest.mark.parametrize("element, n, options", [("quad4_mitc4p", 8, {}), ("quad9_mitc9", 4, {}), ("iga3", 8, {}),
                                                    ("iga3_rm", 8, {})])
@pytest.mark.parametrize("distortion", [0.0, 0.3])
def test_flat_plate_matches_navier_at_every_thickness(element, n, options, distortion):
    for t in (0.1, 0.001):
        r = simply_supported_plate(element, n, thickness=t, distortion=distortion, **options)
        assert r.ratio == pytest.approx(1.0, abs=0.01)


def test_untied_tri6_shear_locks_on_a_thin_plate():
    assert simply_supported_plate("tri6", 8, thickness=1e-3, tying="none").ratio < 0.5
    assert simply_supported_plate("tri6", 8, thickness=1e-3).ratio == pytest.approx(1.0, abs=0.02)


@pytest.mark.parametrize("key, problem, expected", [("dkq", "pinched_cylinder", 0.886), ("dkt", "scordelis_lo", 0.685)])
@pytest.mark.slow
def test_discrete_kirchhoff_rows_run_with_the_thin_plate_section(key, problem, expected):
    """The matrix gives DKT and DKQ ``CLPTModel``; the thin (R/t = 1000) medium cells of V11."""
    entry = cm.run_entry(cm.element(key), problem, 1000.0, "regular", "medium")
    assert entry.n == 16 and cm.element(key).theory == cm.KIRCHHOFF_LOVE
    assert entry.ratio == pytest.approx(expected, abs=0.005)


def test_isogeometric_hyperboloid_converges_on_regular_and_distorted_parametrisations():
    coarse = hyperboloid("iga3", 8, "free", thickness=1e-3).value
    fine = hyperboloid("iga3", 16, "free", thickness=1e-3).value
    distorted = hyperboloid("iga3", 16, "free", thickness=1e-3, distortion=0.3).value
    assert coarse == pytest.approx(fine, rel=0.01)
    assert distorted == pytest.approx(fine, rel=0.01)


def test_isogeometric_distortion_keeps_parameter_lines_normal_to_the_edges():
    """The patch's symmetry ties need the cross-edge parameter line normal to the edge (V11 limits)."""
    from shell_fem.verification.isogeometric_benchmarks import _distort_square

    f = _distort_square(lambda s, t: np.array([s, t, 0.0]), 0.1, 0.1)
    h = 1e-6
    for t in (0.2, 0.5, 0.7):
        assert np.allclose(f(0.0, t), [0.0, t, 0.0])
        assert abs((f(h, t) - f(0.0, t))[1]) < 1e-9  # no drift along the edge as s leaves it
    assert np.allclose(f(0.5, 0.5), [0.5, 0.5, 0.0])


def test_the_thick_pinched_cylinder_is_left_out_for_reissner_mindlin_only():
    assert _entry(problem="pinched_cylinder", curvature="single", slenderness=10.0).singular
    assert not _entry(element="iga3", problem="pinched_cylinder", curvature="single", slenderness=10.0).singular
    assert cm.covers([_entry(problem="pinched_cylinder", curvature="single", slenderness=10.0, value=0.5),
                      _entry(problem="scordelis_lo", curvature="single")], "mitc4p", "single")


def _entry(**changes):
    base = dict(element="mitc4p", problem="pinched_hemisphere", curvature="double", slenderness=100.0,
                mesh="regular", level="fine", n=16, n_dof=1, value=1.0, reference=1.0)
    base.update(changes)
    return cm.MatrixEntry(**base)


def test_claim_check_reports_both_directions():
    entries = [_entry(), _entry(problem="hyperboloid_free", value=0.9)]
    assert not cm.covers(entries, "mitc4p", "double")
    assert cm.check_claims(entries, {"mitc4p": ("double",)}) == [
        "mitc4p claims double curvature but hyperboloid_free at R/t = 100 (regular) reads 0.900"]
    assert cm.check_claims([_entry()], {"mitc4p": ()}) == ["mitc4p covers double curvature but CLAIMS does not say so"]
    assert cm.check_claims([_entry(level="coarse", value=0.5), _entry()], {"mitc4p": ("double",)}) == []


def test_saved_results_cover_the_whole_matrix_and_support_the_claims(saved):
    entries = [cm.MatrixEntry(**r) for r in saved["runs"]]
    expected = len(cm.ELEMENTS) * sum(map(len, cm.CURVATURES.values())) * len(cm.SLENDERNESS) * len(cm.MESHES) * len(cm.LEVELS)
    assert len(entries) == expected
    assert cm.check_claims(entries) == []
    assert all(v < 1e-12 for v in saved["opensg"].values())


@pytest.mark.parametrize("key, problem, mesh", [("mitc4p", "pinched_hemisphere", "distorted"),
                                                ("mitc3p", "hyperboloid_free", "regular"),
                                                ("iga3", "pinched_cylinder", "distorted")])
def test_a_saved_run_reproduces(saved, key, problem, mesh):
    item = cm.element(key)
    run = next(r for r in saved["runs"] if r["element"] == key and r["problem"] == problem and r["mesh"] == mesh
               and r["slenderness"] == 1000.0 and r["level"] == "coarse")
    build, radius = LOCKING_PROBLEMS[problem]
    value = build(item.element, item.meshes[0], thickness=radius / 1000.0, distortion=cm.MESHES[mesh],
                  **dict(item.options)).value
    assert value == pytest.approx(run["value"], rel=1e-8)
    assert np.isfinite(run["reference"])
