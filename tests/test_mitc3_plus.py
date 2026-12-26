"""The MITC3+ shell (tri3_mitc3p): Lee, Lee and Bathe (2014) on the curved director base."""

import warnings

import numpy as np
import pytest

from laminate_constitutive_model import FSDTModel
from shell_fem import MITC3PlusShellElement
from shell_fem.verification.shell_benchmarks import isotropic_laminate, locking_sweep

FLAT = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.2, 0.9, 0.0]])
ANGLES = (-0.2, 0.2, 0.2)
ON_CYLINDER = np.array([[np.sin(a), y, np.cos(a)] for a, y in zip(ANGLES, (0.0, 0.0, 1.0))])
CYLINDER_NORMALS = np.array([[np.sin(a), 0.0, np.cos(a)] for a in ANGLES])
_S = np.array([[0.1, 0.0, 1.0], [0.0, 0.15, 1.0], [-0.1, -0.05, 1.0]])
ON_SPHERE = _S / np.linalg.norm(_S, axis=1, keepdims=True)
LAMINATE = isotropic_laminate(1e7, 0.3, 0.05)


def element(X, directors=None, **options):
    return MITC3PlusShellElement(1, (1, 2, 3), X, LAMINATE, FSDTModel(), directors=directors, **options)


@pytest.mark.parametrize("X, directors", [(FLAT, None), (ON_CYLINDER, CYLINDER_NORMALS), (ON_SPHERE, ON_SPHERE)])
def test_rigid_body_modes_are_exactly_six(X, directors):
    """The seventh eigenvalue is the in-plane twisting mode, O(d^2) small but not zero (Jeon et al. 2015)."""
    K = element(X, directors).stiffness_matrix()
    modes = [np.concatenate([np.r_[t, np.zeros(3)] for _ in X]) for t in np.eye(3)]
    modes += [np.concatenate([np.r_[np.cross(r, x), r] for x in X]) for r in np.eye(3)]
    assert max(np.linalg.norm(K @ m) / (np.linalg.norm(K) * np.linalg.norm(m)) for m in modes) < 1e-13
    eig = np.linalg.eigvalsh(K) / np.abs(np.linalg.eigvalsh(K)).max()
    assert np.sum(np.abs(eig) < 1e-10) == 6


def test_constant_membrane_strain_patch():
    e = element(FLAT)
    a, b, c = 1e-3, -2e-3, 5e-4
    u = np.concatenate([[a * x + c * y, b * y, 0.0, 0.0, 0.0, 0.0] for x, y, _ in FLAT])
    for xi, eta in [(0.2, 0.3), (0.6, 0.1)]:
        strains, shear = e.strain_state(u, xi, eta)
        assert np.allclose(strains, [a, b, c, 0.0, 0.0, 0.0], atol=1e-15)
        assert np.allclose(shear, 0.0, atol=1e-15)


def test_enriched_kinematics_are_refused(cfrp):
    from laminate_constitutive_model import Laminate, RefinedZigZagModel

    lam = Laminate.from_angles(cfrp, [0, 90, 0], 0.001)
    with pytest.raises(ValueError, match="classical"):
        MITC3PlusShellElement(1, (1, 2, 3), FLAT, lam, RefinedZigZagModel())


def test_the_bubble_relieves_shear_locking_of_the_thin_hemisphere():
    """Distorted 8 x 8 (two triangles per cell), R/t = 1000: MITC3+ within 5%, MITC3 locks."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        plus = locking_sweep("pinched_hemisphere", "tri3_mitc3p", n=8, slenderness=(1000.0,), reference_n=24,
                             distortion=0.3)[0].ratio
        mitc3 = locking_sweep("pinched_hemisphere", "tri3", n=8, slenderness=(1000.0,), reference_n=24,
                              distortion=0.3)[0].ratio
    assert plus == pytest.approx(1.0, abs=0.05)
    assert mitc3 < 0.1
