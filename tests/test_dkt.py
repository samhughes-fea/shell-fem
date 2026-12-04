"""The discrete Kirchhoff triangle shell (tri3_dkt): Batoz, Bathe and Ho (1980)."""

import warnings

import numpy as np
import pytest

from conftest import navier_clpt_centre, simply_supported
from shell_fem import (
    DOF,
    BoundaryConditions,
    CLPTModel,
    DKTShellElement,
    ExactStressRecoverer,
    FSDTModel,
    HygrothermalEngine,
    HygrothermalState,
    Laminate,
    LoadCase,
    StructuralGlobalSolver,
    integrate_abd,
)
from shell_fem.pre_processing.mesh_library.builders import RectangularPlateBuilder
from shell_fem.verification.shell_benchmarks import isotropic_laminate, locking_sweep, pinched_hemisphere

TILTED = np.array([[0.0, 0.0, 0.0], [1.2, 0.1, 0.4], [0.3, 0.9, -0.2]])


def element(X=TILTED, lam=None):
    return DKTShellElement(1, (1, 2, 3), X, lam or isotropic_laminate(1e7, 0.3, 0.05), CLPTModel())


def test_rigid_body_modes_are_exactly_six():
    K = element().stiffness_matrix()
    modes = [np.concatenate([np.r_[t, np.zeros(3)] for _ in TILTED]) for t in np.eye(3)]
    modes += [np.concatenate([np.r_[np.cross(r, x), r] for x in TILTED]) for r in np.eye(3)]
    assert max(np.linalg.norm(K @ m) / (np.linalg.norm(K) * np.linalg.norm(m)) for m in modes) < 1e-13
    eig = np.linalg.eigvalsh(K) / np.abs(np.linalg.eigvalsh(K)).max()
    assert np.sum(np.abs(eig) < 1e-10) == 6


def test_constant_curvature_patch_is_exact():
    X = np.array([[0.0, 0.0, 0.0], [1.2, 0.1, 0.0], [0.3, 0.9, 0.0]])
    e = element(X)
    a, b, c = 0.3, -0.2, 0.5  # w = (a x^2 + b y^2 + c x y) / 2, rotations of a Kirchhoff plate
    u = []
    for x, y, _ in X:
        wx, wy = a * x + 0.5 * c * y, b * y + 0.5 * c * x
        u += [0.0, 0.0, 0.5 * (a * x * x + b * y * y + c * x * y), wy, -wx, 0.0]
    for xi, eta in [(0.2, 0.3), (0.6, 0.1), (0.1, 0.8)]:
        kappa = e.in_plane_operator(xi, eta)[3:6] @ (e.transformation @ np.array(u))
        assert np.allclose(kappa, [-a, -b, -c], atol=1e-12)


def test_refuses_shear_deformable_kinematics():
    with pytest.raises(ValueError, match="CLPTModel"):
        DKTShellElement(1, (1, 2, 3), TILTED, isotropic_laminate(1e7, 0.3, 0.05), FSDTModel())


def solve_plate(cfrp, a_over_h, n, a=0.2, q=1.0e4):
    lam = Laminate.from_angles(cfrp, [0, 90, 90, 0], a / a_over_h / 4)
    mesh = RectangularPlateBuilder(a, a, n, n, element="tri3_dkt").build(lam, CLPTModel())
    result = StructuralGlobalSolver().solve(mesh, simply_supported(mesh, a, a), LoadCase().add_pressure(q))
    w = result.node_displacement(mesh.closest_node((a / 2, a / 2)))[2]
    return w / navier_clpt_centre(integrate_abd(lam)[3:, 3:], a, a, q)


@pytest.mark.parametrize("a_over_h", [100, 10])
def test_simply_supported_plate_converges_to_the_clpt_navier_solution(cfrp, a_over_h):
    ratios = [solve_plate(cfrp, a_over_h, n) for n in (4, 8, 16)]
    assert ratios[-1] == pytest.approx(1.0, rel=0.002)  # 0.9986, the same at any thickness
    errors = [1.0 - r for r in ratios]
    assert errors[0] / errors[1] > 3.5 and errors[1] / errors[2] > 3.5  # second order


def test_free_thermal_warp_of_an_unsymmetric_laminate_matches_laminate_theory(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 90], 0.25e-3)
    a, state = 0.1, HygrothermalState(-100.0)
    mesh = RectangularPlateBuilder(a, a, 4, 4, element="tri3_dkt").build(lam, CLPTModel())
    c0, c1, c2 = mesh.closest_node((0, 0)), mesh.closest_node((a, 0)), mesh.closest_node((0, a))
    bcs = BoundaryConditions().fix([c0], [DOF.UX, DOF.UY, DOF.UZ]).fix([c1], [DOF.UY, DOF.UZ]).fix([c2], [DOF.UZ])
    result = StructuralGlobalSolver().solve(mesh, bcs, LoadCase().set_hygrothermal(state))
    expected = np.linalg.solve(integrate_abd(lam), HygrothermalEngine().resultant_vector(lam, state))
    for e in mesh.elements:
        eps0, kappa, gamma = e.generalized_strains(result.element_displacements(e.element_id), 0.3, 0.2)
        assert np.allclose(np.concatenate([eps0, kappa]), expected, rtol=1e-6, atol=1e-8 * np.abs(expected).max())
        assert np.allclose(gamma, 0.0)
    point = ExactStressRecoverer().recover(mesh.elements[0], result.element_displacements(1), 0.0, state=state)
    assert np.all(np.isfinite(point.stress_global))


def test_pinched_hemisphere_without_locking():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert pinched_hemisphere("tri3_dkt", 8, kinematics=CLPTModel()).ratio == pytest.approx(1.0, abs=0.01)
        thin = locking_sweep("pinched_hemisphere", "tri3_dkt", 8, slenderness=(100.0, 1000.0),
                             kinematics=CLPTModel(), reference_n=32)
    assert all(p.ratio == pytest.approx(1.0, abs=0.02) for p in thin)  # 0.987 and 1.004
