"""The isogeometric Reissner-Mindlin patch: spline displacement and rotation over an exact surface."""

import warnings

import numpy as np
import pytest

from conftest import navier_fsdt_centre
from laminate_constitutive_model import Laminate
from shell_fem.processing.isogeometric import KirchhoffLovePatch, ParametricSurface, ReissnerMindlinPatch
from shell_fem.verification.shell_benchmarks import (
    isotropic_laminate,
    locking_sweep,
    pinched_hemisphere,
    scordelis_lo,
    simply_supported_plate,
    twisted_beam,
)


def plate(a, b=None):
    b = a if b is None else b
    return ParametricSurface(lambda s, t: np.array([s * a, t * b, 0.0]))


def saddle(s, t):
    """A doubly curved quadratic surface: a degree 3 spline holds it, and x itself, exactly."""
    return np.array([s + 0.1 * t * t, t - 0.2 * s * t, 0.3 * s * s - 0.2 * t * t + 0.1 * s * t])


def control_values(patch, function):
    """Control-point values of a function of (s, t) the spline space contains (least squares)."""
    grid = np.linspace(0.0, 1.0, 3 * max(patch.shape))
    rows, values = [], []
    for t in grid:
        for s in grid:
            p = patch._evaluate(min(s, 1.0 - 1e-12), min(t, 1.0 - 1e-12), geometry=False)
            row = np.zeros(patch.n_control)
            row[p.ids] = p.N[0]
            rows.append(row)
            values.append(function(s, t))
    return np.linalg.lstsq(np.array(rows), np.array(values), rcond=None)[0]


def test_rigid_body_motions_carry_no_energy_on_a_doubly_curved_patch():
    patch = ReissnerMindlinPatch(ParametricSurface(saddle), isotropic_laminate(7.0e10, 0.3, 0.01), 3, 3)
    K = patch.stiffness_matrix()
    x = control_values(patch, saddle)
    assert np.allclose(patch._evaluate(0.3, 0.7, geometry=False).N[0] @ x[patch._evaluate(0.3, 0.7).ids],
                       saddle(0.3, 0.7), atol=1e-12)
    for k in range(3):
        translation, omega = np.zeros((patch.n_control, 6)), np.zeros(3)
        translation[:, k], omega[k] = 1.0, 1.0
        rotation = np.hstack([np.cross(omega, x), np.tile(omega, (patch.n_control, 1))])
        for u in (translation.ravel(), rotation.ravel()):
            assert np.linalg.norm(K @ u) < 1e-9 * np.linalg.norm(K) * np.linalg.norm(u)
    eigenvalues = np.linalg.eigvalsh(K)
    assert np.all(np.abs(eigenvalues[:6]) < 1e-11 * eigenvalues[-1])
    assert eigenvalues[6] > 1e-9 * eigenvalues[-1]  # the drilling penalty holds the seventh


def hard_supported(patch):
    for edge in ("s0", "s1", "t0", "t1"):
        patch.fix(edge, ("x", "y", "z", "rx" if edge in ("s0", "s1") else "ry"))
    return patch


def test_thick_cross_ply_plate_matches_the_fsdt_navier_series(cfrp):
    a, q = 0.2, 1.0e4
    lam = Laminate.from_angles(cfrp, [0, 90, 90, 0], 0.005)  # a/t = 10
    patch = hard_supported(ReissnerMindlinPatch(plate(a), lam, 8, 3))
    w = patch.add_pressure(q).solve().displacement(0.5, 0.5)[2]
    reference = navier_fsdt_centre(patch.section.C_ee[3:6, 3:6], patch.section.C_ss, a, a, q)
    assert w == pytest.approx(reference, rel=2e-4)


@pytest.mark.parametrize("a_over_t, tolerance", [(10.0, 1e-4), (100.0, 1e-4), (1000.0, 1e-3)])
def test_plate_matches_navier_at_every_slenderness(a_over_t, tolerance):
    assert simply_supported_plate("iga3_rm", 16, thickness=1.0 / a_over_t).ratio == pytest.approx(1.0, abs=tolerance)


def test_thin_unsymmetric_laminate_agrees_with_the_kirchhoff_love_patch(cfrp):
    # [0/90] at a/t = 200, all edge displacements held: the B coupling is kept, and the
    # transverse shear the Kirchhoff-Love patch leaves out is worth under 1% here
    a, q = 0.2, 1.0e4
    lam = Laminate.from_angles(cfrp, [0, 90], 0.0005)
    centre = []
    for cls in (KirchhoffLovePatch, ReissnerMindlinPatch):
        patch = cls(plate(a), lam, 16, 3)
        for edge in ("s0", "s1", "t0", "t1"):
            patch.fix(edge)
        centre.append(patch.add_pressure(q).solve().displacement(0.5, 0.5)[2])
    assert centre[1] == pytest.approx(centre[0], rel=1e-2)
    assert centre[1] > centre[0]


def test_cantilever_resultants_are_the_statics():
    # nu = 0, so the strip bends as a beam and the resultants are uniform across the width
    L, b, P = 1.0, 0.2, 10.0
    patch = ReissnerMindlinPatch(plate(L, b), isotropic_laminate(7.0e10, 0.0, 0.1), (8, 2), 3).clamp("s0")
    solution = patch.add_edge_load("s1", (0.0, 0.0, P)).solve()
    N, M, Q, frame = solution.resultants(0.5, 0.5)
    assert abs(M[0]) == pytest.approx(P * 0.5 * L / b, rel=1e-3)
    assert abs(Q[1]) == pytest.approx(P / b, rel=1e-2)  # [Qyz, Qxz]
    assert abs(Q[0]) < 1e-6 * P / b
    assert np.allclose(N, 0.0, atol=1e-6 * P / b)
    assert np.allclose(frame[2], (0.0, 0.0, 1.0))
    assert solution.rotation(1.0, 0.5)[1] < 0.0  # the tip rises: it turns about -y
    assert solution.external_work == pytest.approx(0.5 * P * solution.displacement(1.0, 0.5)[2], rel=1e-3)
    # Timoshenko: P L^3 / (3 E I) + P L / (k G A)
    E, t = 7.0e10, 0.1
    tip = P * L ** 3 / (3 * E * b * t ** 3 / 12) + P * L / (patch.section.C_ss[1, 1] * b)
    assert solution.displacement(1.0, 0.5)[2] == pytest.approx(tip, rel=1e-3)


def test_point_moment_twists_a_strip(aluminium):
    lam = Laminate.from_angles(aluminium, [0], 0.02)
    patch = ReissnerMindlinPatch(plate(1.0, 0.2), lam, (6, 2), 3).clamp("s0")
    rotation = patch.add_point_moment(1.0, 0.5, (1.0, 0.0, 0.0)).solve().rotation(1.0, 0.5)
    assert rotation[0] > 0.0 and abs(rotation[0]) > 10.0 * abs(rotation[1])


def test_obstacle_course():
    assert scordelis_lo("iga3_rm", 8).ratio == pytest.approx(0.996, abs=0.003)
    assert pinched_hemisphere("iga3_rm", 8).ratio == pytest.approx(0.993, abs=0.003)
    assert twisted_beam("iga3_rm", 12).ratio == pytest.approx(0.998, abs=0.003)
    assert twisted_beam("iga3_rm", 12, direction="out_of_plane").ratio == pytest.approx(1.000, abs=0.003)


def sweep(**options):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return [p.ratio for p in locking_sweep("pinched_hemisphere", "iga3_rm", n=8, **options)]


@pytest.mark.slow
def test_projected_strains_hold_the_thin_hemisphere():
    assert sweep() == pytest.approx([1.0, 1.0, 1.0], abs=0.015)  # R/t = 10, 100, 1000 on 8 x 8 spans


@pytest.mark.slow
def test_each_projection_is_needed_on_the_thin_hemisphere():
    assert sweep(shear="standard")[2] < 0.95
    assert sweep(membrane="standard")[2] < 0.80
    thick, _, thin = sweep(shear="standard", membrane="standard")
    assert thick == pytest.approx(1.0, abs=0.02)
    assert thin < 0.75


def test_projected_shear_holds_the_thin_plate_on_four_spans():
    assert simply_supported_plate("iga3_rm", 4, thickness=1.0e-3).ratio == pytest.approx(1.0, abs=1e-3)
    assert simply_supported_plate("iga3_rm", 4, thickness=1.0e-3, shear="standard").ratio < 0.9


@pytest.mark.parametrize("degree", [2, 3, 4])
@pytest.mark.parametrize("point", [saddle, lambda s, t: np.array([s, t, 0.0])], ids=["saddle", "flat"])
def test_projection_keeps_exactly_the_rigid_body_modes(degree, point):
    patch = ReissnerMindlinPatch(ParametricSurface(point), isotropic_laminate(7.0e10, 0.3, 0.01), 3, degree)
    eigenvalues = np.linalg.eigvalsh(patch.stiffness_matrix())
    assert np.all(np.abs(eigenvalues[:6]) < 1e-11 * eigenvalues[-1])
    assert eigenvalues[6] > 1e-10 * eigenvalues[-1]


def test_projected_shear_force_is_uniform_along_a_thin_cantilever():
    patch = ReissnerMindlinPatch(plate(1.0, 0.2), isotropic_laminate(7.0e10, 0.0, 0.02), (8, 2), 3).clamp("s0")
    solution = patch.add_edge_load("s1", (0.0, 0.0, 10.0)).solve()
    shear = [solution.resultants(s, 0.5)[2][1] for s in np.linspace(0.05, 0.95, 10)]
    assert np.allclose(np.abs(shear), 50.0, rtol=1e-6)
    assert patch.shear_strains(solution.u, 0.5, 0.5)[1] == pytest.approx(shear[5] / patch.section.C_ss[1, 1])


def test_input_checks(cfrp):
    from laminate_constitutive_model.laminate_kinematics import CLPTModel

    lam = Laminate.from_angles(cfrp, [0, 90, 90, 0], 0.0005)
    with pytest.raises(ValueError, match="degree >= 2"):
        ReissnerMindlinPatch(plate(1.0), lam, 4, 1)
    patch = ReissnerMindlinPatch(plate(1.0), lam, 2, 2, kinematics=CLPTModel())
    assert patch.n_dof == 6 * patch.n_control
    with pytest.raises(ValueError, match="shear must be"):
        ReissnerMindlinPatch(plate(1.0), lam, 4, 3, shear="reduced")
    with pytest.raises(ValueError, match="membrane must be"):
        ReissnerMindlinPatch(plate(1.0), lam, 4, 3, membrane="reduced")
    with pytest.raises(ValueError, match="edge must be one of"):
        patch.clamp("u0")
    patch.symmetry("s0", "x")
    held = sorted(d % 6 for d in patch._fixed)
    assert set(held) == {0, 4, 5}
