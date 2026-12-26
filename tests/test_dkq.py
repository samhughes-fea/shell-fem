"""The discrete Kirchhoff quadrilateral shell (quad4_dkq): Batoz and Ben Tahar (1982)."""

import warnings

import numpy as np
import pytest

from conftest import navier_clpt_centre, simply_supported
from laminate_constitutive_model import CLPTModel, FSDTModel, Laminate, integrate_abd
from shell_fem import DKQShellElement, LoadCase, StructuralGlobalSolver
from shell_fem.pre_processing.mesh_library.builders import RectangularPlateBuilder
from shell_fem.verification.buckling_benchmarks import plate_compression
from shell_fem.verification.shell_benchmarks import isotropic_laminate, locking_sweep, pinched_cylinder

DISTORTED = np.array([[0.0, 0.0, 0.0], [1.2, 0.1, 0.0], [1.0, 0.9, 0.0], [-0.1, 1.1, 0.0]])
WARPED = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.15], [1.0, 1.0, 0.0], [0.0, 1.0, 0.15]])


def element(X):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return DKQShellElement(1, (1, 2, 3, 4), X, isotropic_laminate(1e7, 0.3, 0.05), CLPTModel())


@pytest.mark.parametrize("X", [DISTORTED, WARPED])
def test_rigid_body_modes_are_exactly_six(X):
    K = element(X).stiffness_matrix()
    modes = [np.concatenate([np.r_[t, np.zeros(3)] for _ in X]) for t in np.eye(3)]
    modes += [np.concatenate([np.r_[np.cross(r, x), r] for x in X]) for r in np.eye(3)]
    assert max(np.linalg.norm(K @ m) / (np.linalg.norm(K) * np.linalg.norm(m)) for m in modes) < 1e-13
    eig = np.linalg.eigvalsh(K) / np.abs(np.linalg.eigvalsh(K)).max()
    assert np.sum(np.abs(eig) < 1e-10) == 6


def test_constant_curvature_patch_is_exact_on_a_distorted_quad():
    e = element(DISTORTED)
    a, b, c = 0.3, -0.2, 0.5
    u = []
    for x, y, _ in DISTORTED:
        u += [0.0, 0.0, 0.5 * (a * x * x + b * y * y + c * x * y), b * y + 0.5 * c * x, -(a * x + 0.5 * c * y), 0.0]
    for xi, eta in [(0.2, 0.3), (-0.6, 0.5), (0.9, -0.8)]:
        kappa = e.in_plane_operator(xi, eta)[3:6] @ (e.transformation @ np.array(u))
        assert np.allclose(kappa, [-a, -b, -c], atol=1e-12)


def test_refuses_shear_deformable_kinematics():
    with pytest.raises(ValueError, match="CLPTModel"):
        DKQShellElement(1, (1, 2, 3, 4), DISTORTED, isotropic_laminate(1e7, 0.3, 0.05), FSDTModel())


@pytest.mark.parametrize("a_over_h", [100, 10])
def test_simply_supported_plate_matches_the_clpt_navier_solution(cfrp, a_over_h):
    a, q = 0.2, 1.0e4
    lam = Laminate.from_angles(cfrp, [0, 90, 90, 0], a / a_over_h / 4)
    reference = navier_clpt_centre(integrate_abd(lam)[3:, 3:], a, a, q)
    ratios = []
    for n in (4, 8, 16):
        mesh = RectangularPlateBuilder(a, a, n, n, element="quad4_dkq").build(lam, CLPTModel())
        result = StructuralGlobalSolver().solve(mesh, simply_supported(mesh, a, a), LoadCase().add_pressure(q))
        ratios.append(result.node_displacement(mesh.closest_node((a / 2, a / 2)))[2] / reference)
    assert ratios == pytest.approx([1.0031, 1.0012, 1.0003], abs=2e-4)  # the same at any thickness


@pytest.mark.slow
def test_pinched_cylinder_and_thin_hemisphere():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert pinched_cylinder("quad4_dkq", 16, kinematics=CLPTModel()).ratio == pytest.approx(1.0, abs=0.025)
        thin = locking_sweep("pinched_hemisphere", "quad4_dkq", 8, slenderness=(100.0, 1000.0),
                             kinematics=CLPTModel(), reference_n=32)
    assert all(p.ratio == pytest.approx(1.0, abs=0.03) for p in thin)  # 1.000 and 1.019


def test_plate_buckling_matches_the_closed_form():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert plate_compression("quad4_dkq", 8, kinematics=CLPTModel()).ratio == pytest.approx(1.0, abs=0.03)
