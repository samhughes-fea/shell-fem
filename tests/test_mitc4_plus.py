"""The MITC4+ shell (quad4_mitc4p): Ko, Lee and Bathe (2017) on the curved MITC4 base."""

import warnings

import numpy as np
import pytest

from laminate_constitutive_model import FSDTModel
from shell_fem import CurvedQuad4ShellElement, MITC4PlusShellElement
from shell_fem.verification.shell_benchmarks import hyperboloid, isotropic_laminate

WARPED = np.array([[0.0, 0.0, 0.0], [1.2, 0.1, 0.15], [0.9, 1.1, 0.0], [-0.1, 0.8, 0.2]])
DISTORTED = np.array([[0.0, 0.0, 0.0], [1.2, 0.1, 0.0], [1.0, 0.9, 0.0], [-0.1, 1.1, 0.0]])
ANGLES = (-0.2, 0.2, 0.2, -0.2)
ON_CYLINDER = np.array([[np.sin(a), y, np.cos(a)] for a, y in zip(ANGLES, (0.0, 0.0, 1.0, 1.0))])
CYLINDER_NORMALS = np.array([[np.sin(a), 0.0, np.cos(a)] for a in ANGLES])
LAMINATE = isotropic_laminate(1e7, 0.3, 0.05)


def element(X, directors=None, cls=MITC4PlusShellElement, **options):
    return cls(1, (1, 2, 3, 4), X, LAMINATE, FSDTModel(), directors=directors, **options)


@pytest.mark.parametrize("X, directors", [(WARPED, None), (DISTORTED, None), (ON_CYLINDER, CYLINDER_NORMALS)])
def test_rigid_body_modes_are_exactly_six(X, directors):
    K = element(X, directors).stiffness_matrix()
    modes = [np.concatenate([np.r_[t, np.zeros(3)] for _ in X]) for t in np.eye(3)]
    modes += [np.concatenate([np.r_[np.cross(r, x), r] for x in X]) for r in np.eye(3)]
    assert max(np.linalg.norm(K @ m) / (np.linalg.norm(K) * np.linalg.norm(m)) for m in modes) < 1e-13
    eig = np.linalg.eigvalsh(K) / np.abs(np.linalg.eigvalsh(K)).max()
    assert np.sum(np.abs(eig) < 1e-10) == 6


def test_constant_membrane_strain_patch_on_a_distorted_quad():
    e = element(DISTORTED)
    a, b, c = 1e-3, -2e-3, 5e-4
    u = np.concatenate([[a * x + c * y, b * y, 0.0, 0.0, 0.0, 0.0] for x, y, _ in DISTORTED])
    for xi, eta in [(0.2, 0.3), (-0.6, 0.5), (0.9, -0.8)]:
        assert np.allclose(e.in_plane_operator(xi, eta)[:6] @ u, [a, b, c, 0.0, 0.0, 0.0], atol=1e-15)


@pytest.mark.parametrize("X", [DISTORTED, ON_CYLINDER])
def test_on_a_flat_element_the_mitc4_plus_membrane_is_the_bilinear_one(X):
    """On a flat quad, distorted or not, the tied field is the bilinear one (as in OpenSG, V10)."""
    K = element(X).stiffness_matrix()
    K_std = element(X, cls=CurvedQuad4ShellElement, membrane="standard").stiffness_matrix()
    assert np.linalg.norm(K - K_std) <= 1e-12 * np.linalg.norm(K_std)


def test_a_warped_element_gets_its_own_membrane():
    assert np.max(np.abs(element(WARPED)._mitc4p_coefficients())) > 0.01
    K = element(WARPED).stiffness_matrix()
    K_std = element(WARPED, cls=CurvedQuad4ShellElement, membrane="standard").stiffness_matrix()
    assert np.linalg.norm(K - K_std) > 0.05 * np.linalg.norm(K_std)


def test_membrane_option_on_quad4_curved_is_the_same_element():
    a = element(WARPED, cls=CurvedQuad4ShellElement, membrane="mitc4+").stiffness_matrix()
    assert np.array_equal(a, element(WARPED).stiffness_matrix())
    with pytest.raises(ValueError):
        element(WARPED, membrane="mitc9")


def test_distorted_mesh_does_not_lock_the_free_hyperboloid():
    """Bending-dominated, doubly curved, R/t = 1000 on 8 x 8: distorting the mesh costs MITC4+
    under 2% of the strain energy and MITC4 (bilinear membrane) 15%, its membrane locking."""
    def energy(name, distortion, **options):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return hyperboloid(name, 8, "free", thickness=1e-3, distortion=distortion, **options).value

    plus = energy("quad4_mitc4p", 0.3) / energy("quad4_mitc4p", 0.0)
    mitc4 = energy("quad4_curved", 0.3, membrane="standard") / energy("quad4_curved", 0.0, membrane="standard")
    assert plus == pytest.approx(1.0, abs=0.02)
    assert mitc4 < 0.88
