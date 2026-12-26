"""The isogeometric Kirchhoff-Love patch (Kiendl et al. 2009): spline displacement over an exact surface."""

import warnings

import numpy as np
import pytest

from conftest import navier_clpt_centre, navier_clpt_centre_moments
from laminate_constitutive_model import Laminate, integrate_abd
from shell_fem.processing.isogeometric import BSplineBasis, KernelPatchSurface, KirchhoffLovePatch, ParametricSurface
from shell_fem.verification.shell_benchmarks import (
    isotropic_laminate,
    locking_sweep,
    pinched_hemisphere,
    scordelis_lo,
    twisted_beam,
)


def plate(a):
    return ParametricSurface(lambda s, t: np.array([s * a, t * a, 0.0]))


@pytest.mark.parametrize("degree, spans", [(1, 2), (2, 3), (3, 5), (4, 2)])
def test_basis_is_a_partition_of_unity_with_exact_derivatives(degree, spans):
    basis = BSplineBasis(degree, spans)
    h = 1e-6
    for u in (0.0, 0.13, 0.5, 0.77, 1.0 - 2 * h):
        first, values = basis.evaluate(u)
        assert values[0].sum() == pytest.approx(1.0, abs=1e-14)
        assert values[1].sum() == pytest.approx(0.0, abs=1e-10)
        _, ahead = basis.evaluate(u + h)
        if basis.span(u + h) == basis.span(u):
            assert np.allclose((ahead[0] - values[0]) / h, values[1], atol=1e-4 * spans * degree)


def test_translations_carry_no_energy_on_a_curved_patch():
    R, theta0 = 10.0, np.radians(18.0)

    def point(s, t):
        phi, theta = 0.5 * np.pi * s, theta0 + (0.5 * np.pi - theta0) * t
        return R * np.array([np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)])

    K = KirchhoffLovePatch(ParametricSurface(point), isotropic_laminate(6.825e7, 0.3, 0.04), 4, 3).stiffness_matrix()
    for c in range(3):
        u = np.zeros(K.shape[0])
        u[c::3] = 1.0
        assert np.linalg.norm(K @ u) < 1e-10 * np.linalg.norm(K) * np.linalg.norm(u)


def test_simply_supported_plate_matches_navier(cfrp):
    a, q = 0.2, 1.0e4
    lam = Laminate.from_angles(cfrp, [0, 90, 90, 0], 0.0005)
    patch = KirchhoffLovePatch(plate(a), lam, 8, 3)
    for edge in ("s0", "s1", "t0", "t1"):
        patch.fix(edge)  # w = 0; the in-plane hold does not touch w for a symmetric lay-up
    w = patch.add_pressure(q).solve().displacement(0.5, 0.5)[2]  # along a_3 = +z
    assert w == pytest.approx(navier_clpt_centre(integrate_abd(lam)[3:, 3:], a, a, q), rel=2e-4)


def test_unsymmetric_laminate_keeps_its_coupling(cfrp):
    # [0/90] on a hinged plate, all edge displacements held: 2.1571e-3 from DKQ (CLPT) at 32 x 32
    a, q = 0.2, 1.0e4
    lam = Laminate.from_angles(cfrp, [0, 90], 0.001)
    patch = KirchhoffLovePatch(plate(a), lam, 8, 3)
    for edge in ("s0", "s1", "t0", "t1"):
        patch.fix(edge)
    assert patch.add_pressure(q).solve().displacement(0.5, 0.5)[2] == pytest.approx(2.1571e-3, rel=1e-3)


def test_obstacle_course():
    # Kirchhoff-Love converges to 0.3006 on the roof, 0.994 of the Reissner-Mindlin 0.3024
    assert scordelis_lo("iga3", 8).ratio == pytest.approx(0.994, abs=0.003)
    assert pinched_hemisphere("iga3", 8).ratio == pytest.approx(0.989, abs=0.003)
    assert twisted_beam("iga3", 12).ratio == pytest.approx(0.993, abs=0.003)
    assert twisted_beam("iga3", 12, direction="out_of_plane").ratio == pytest.approx(0.998, abs=0.003)


def sweep(element, **options):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return locking_sweep("pinched_hemisphere", element, 8, slenderness=(100.0, 1000.0), reference_n=32, **options)


@pytest.mark.slow
def test_projected_membrane_holds_the_thin_hemisphere():
    assert all(p.ratio == pytest.approx(1.0, abs=0.025) for p in sweep("iga3"))  # 0.993 and 0.980


def test_displacement_membrane_locks_on_the_thin_hemisphere():
    _, thin = sweep("iga3", membrane="standard")
    assert thin.ratio == pytest.approx(0.72, abs=0.02)


@pytest.mark.parametrize("degree", [2, 3])
def test_projection_keeps_exactly_the_rigid_body_modes_of_a_flat_patch(degree):
    # a projection of every component on degree p-1 leaves three spurious in-plane modes
    K = KirchhoffLovePatch(plate(1.0), isotropic_laminate(1e7, 0.3, 0.01), 4, degree).stiffness_matrix()
    eig = np.linalg.eigvalsh(K) / np.abs(np.linalg.eigvalsh(K)).max()
    assert np.sum(np.abs(eig) < 1e-10) == 6


def test_projected_resultants_vanish_in_pure_bending(cfrp):
    a, q = 0.2, 1.0e4
    lam = Laminate.from_angles(cfrp, [0, 90, 90, 0], 0.0005)
    patch = KirchhoffLovePatch(plate(a), lam, 8, 3)
    for edge in ("s0", "s1", "t0", "t1"):
        patch.fix(edge, ("z",))
    patch.fix_point(0.0, 0.0).fix_point(1.0, 0.0, ("y",))
    N, M, _ = patch.add_pressure(q).solve().resultants(0.5, 0.5)
    assert np.abs(N).max() < 1e-6 * np.abs(M).max()
    # w rises under a load along +z, so kappa = -w,xx and the moments are positive
    assert M[:2] == pytest.approx(navier_clpt_centre_moments(integrate_abd(lam)[3:, 3:], a, a, q), rel=0.01)


class _CylinderPatch:
    """Stands in for the kernel's PartitionPatch: x(t, z) on a cylinder of radius 2."""

    z = np.array([1.0, 3.0])

    def derivatives(self, t, z):
        phi = 0.5 * np.pi * t
        c, s, k = np.cos(phi), np.sin(phi), 0.5 * np.pi
        return {"x": np.array([2 * c, 2 * s, z]), "x_t": np.array([-2 * k * s, 2 * k * c, 0.0]),
                "x_z": np.array([0.0, 0.0, 1.0]), "x_tt": np.array([-2 * k * k * c, -2 * k * k * s, 0.0]),
                "x_tz": np.zeros(3), "x_zz": np.zeros(3)}


def test_kernel_patch_surface_maps_the_span_onto_the_unit_square():
    kernel = KernelPatchSurface(_CylinderPatch())
    reference = ParametricSurface(lambda s, t: _CylinderPatch().derivatives(s, 1.0 + 2.0 * t)["x"])
    got, want = kernel.derivatives(0.3, 0.6), reference.derivatives(0.3, 0.6)
    for key in want:
        assert np.allclose(got[key], want[key], atol=1e-5), key


def test_input_checks():
    with pytest.raises(ValueError, match="degree"):
        KirchhoffLovePatch(plate(1.0), isotropic_laminate(1e7, 0.3, 0.01), 4, 1)
    patch = KirchhoffLovePatch(plate(1.0), isotropic_laminate(1e7, 0.3, 0.01), 4, 2)
    with pytest.raises(ValueError, match="membrane"):
        KirchhoffLovePatch(plate(1.0), isotropic_laminate(1e7, 0.3, 0.01), 4, 2, membrane="reduced")
    with pytest.raises(ValueError, match="corner"):
        patch.fix_point(0.5, 0.0)
    with pytest.raises(ValueError, match="edge"):
        patch.fix("left")
