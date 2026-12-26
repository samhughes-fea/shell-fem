"""Arc-length path following: Crisfield's method, critical points and the thin hinged roof."""

import numpy as np
import pytest

from laminate_constitutive_model import FSDTModel
from shell_fem import DOF, ArcLengthRunner, BoundaryConditions, GeometricNonlinearRunner, LinearBucklingRunner, LoadCase
from shell_fem.pre_processing.mesh_library.builders import RectangularPlateBuilder
from shell_fem.processing.nonlinear import factor_tangent
from shell_fem.verification import nonlinear_benchmarks as nb
from shell_fem.verification.shell_benchmarks import isotropic_laminate


@pytest.fixture(scope="module")
def thin_roof():
    return nb.hinged_roof_arc_length("quad8_curved", 8)


def test_thin_roof_follows_sze_through_snap_through_and_snap_back(thin_roof):
    """Every point of Sze et al. Table 9d lies within 2% of the computed path (load and deflection scaled)."""
    assert thin_roof.distances().max() < 0.02
    deflection = thin_roof.path[:, 1]
    assert np.any(np.diff(deflection) < 0.0)  # the centre snaps back
    assert thin_roof.path[:, 0].min() < -350.0  # and the load reverses
    assert thin_roof.results.stop_reason.startswith("a translation passed")


def test_thin_roof_reports_its_limit_points(thin_roof):
    results = thin_roof.results
    limits = results.limit_points
    assert [c.maximum for c in limits[:2]] == [True, False]
    assert 1000.0 * results.first_limit_load_factor == pytest.approx(585.9, rel=0.01)
    assert 1000.0 * limits[1].load_factor == pytest.approx(-386.4, rel=0.02)
    assert not results.bifurcations
    assert results.peak_load_factor > 3.0


def test_thick_roof_limit_load_agrees_with_displacement_control():
    bench = nb.hinged_roof_arc_length("quad8_curved", 8, thickness=12.7, max_deflection=16.0,
                                      initial_load_factor=0.3)
    assert 1000.0 * bench.results.first_limit_load_factor == pytest.approx(0.7421 * 3000.0, rel=0.01)
    reference = np.array([(p * 3000.0, w) for p, w in nb.SZE_ROOF if w < 16.0])
    assert nb.path_distances(bench.path, reference, (2226.0, 16.0)).max() < 0.015


def _column():
    L, b, h, E = 1.0, 0.05, 0.005, 70.0e9
    named = RectangularPlateBuilder(b, L, 1, 8, element="quad8_curved").build_named(isotropic_laminate(E, 0.0, h),
                                                                                    FSDTModel())
    bcs = BoundaryConditions().clamp(named.nodes("bottom"))
    load = LoadCase("axial")
    for node in named.nodes("top"):
        load.add_nodal_load(node, DOF.UY, -1.0 / len(named.nodes("top")))
    return named.mesh, bcs, load


def test_perfect_column_reports_a_bifurcation_at_the_linear_buckling_load():
    mesh, bcs, load = _column()
    critical = LinearBucklingRunner(mesh, bcs, load).execute().get_results().critical_load_factor
    results = ArcLengthRunner(mesh, bcs, load.scaled(critical), initial_load_factor=0.3, max_load_factor=1.3,
                              max_arc=1.0).execute().get_results()
    assert results.stop_reason.startswith("load factor passed")
    assert [c.kind for c in results.critical_points] == ["bifurcation"]
    point = results.bifurcations[0]
    assert point.load_factor == pytest.approx(1.0, rel=0.01)
    assert point.bracket[0] < 1.0 < point.bracket[1]
    assert results.negative_pivots[0] == 0 and results.negative_pivots[-1] == 1
    assert results.determinant_signs[-1] == -1
    with pytest.raises(ValueError, match="no limit point"):
        results.first_limit_load_factor


def test_small_steps_match_load_control():
    mesh, bcs, load = _column()
    small = load.scaled(5.0)  # well below buckling
    arc = ArcLengthRunner(mesh, bcs, small, initial_load_factor=0.5, max_steps=2, max_arc=1.0).execute().get_results()
    assert arc.stop_reason.startswith("max_steps")
    newton = GeometricNonlinearRunner(mesh, bcs, small, load_factors=[arc.final.load_factor]).execute().get_results()
    assert np.allclose(arc.final.displacements, newton.final.displacements, rtol=0,
                       atol=1e-5 * np.abs(newton.final.displacements).max())
    assert arc.path_length.shape == (2,) and arc.diagnostics["first_arc"] > 0.0


def test_factor_tangent_gives_determinant_sign_and_inertia():
    from scipy import sparse

    rng = np.random.default_rng(1)
    Q, _ = np.linalg.qr(rng.normal(size=(6, 6)))
    K = Q @ np.diag([3.0, 2.0, 1.0, -0.5, 4.0, -2.0]) @ Q.T
    for matrix in (K, sparse.csr_matrix(K)):
        factor = factor_tangent(matrix)
        assert factor.determinant_sign == 1
        assert factor.negative_pivots in (2, None)
        r = rng.normal(size=6)
        assert np.allclose(factor.solve(r), np.linalg.solve(K, r))
    with pytest.raises(np.linalg.LinAlgError):
        factor_tangent(np.zeros((3, 3)))


def test_bad_options_raise():
    mesh, bcs, load = _column()
    with pytest.raises(ValueError, match="initial_load_factor"):
        ArcLengthRunner(mesh, bcs, load, initial_load_factor=0.0)
    with pytest.raises(ValueError, match="min_arc"):
        ArcLengthRunner(mesh, bcs, load, min_arc=2.0)
    with pytest.raises(RuntimeError, match="execute"):
        ArcLengthRunner(mesh, bcs, load).get_results()
