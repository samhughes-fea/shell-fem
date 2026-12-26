"""The curved MITC4 shell (quad4_curved): Dvorkin and Bathe (1984) on shared nodal directors."""

import warnings

import numpy as np
import pytest

from laminate_constitutive_model import FSDTModel
from shell_fem import CurvedQuad4ShellElement
from shell_fem.verification.shell_benchmarks import (
    isotropic_laminate,
    pinched_hemisphere,
    scordelis_lo,
    twisted_beam,
)

WARPED = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.15], [1.0, 1.0, 0.0], [0.0, 1.0, 0.15]])
DISTORTED = np.array([[0.0, 0.0, 0.0], [1.2, 0.1, 0.0], [1.0, 0.9, 0.0], [-0.1, 1.1, 0.0]])
ANGLES = (-0.2, 0.2, 0.2, -0.2)
ON_CYLINDER = np.array([[np.sin(a), y, np.cos(a)] for a, y in zip(ANGLES, (0.0, 0.0, 1.0, 1.0))])
CYLINDER_NORMALS = np.array([[np.sin(a), 0.0, np.cos(a)] for a in ANGLES])


def element(X, directors=None):
    return CurvedQuad4ShellElement(1, (1, 2, 3, 4), X, isotropic_laminate(1e7, 0.3, 0.05), FSDTModel(),
                                   directors=directors)


@pytest.mark.parametrize("X, directors", [(WARPED, None), (DISTORTED, None), (ON_CYLINDER, CYLINDER_NORMALS)])
def test_rigid_body_modes_are_exactly_six(X, directors):
    K = element(X, directors).stiffness_matrix()
    modes = [np.concatenate([np.r_[t, np.zeros(3)] for _ in X]) for t in np.eye(3)]
    modes += [np.concatenate([np.r_[np.cross(r, x), r] for x in X]) for r in np.eye(3)]
    assert max(np.linalg.norm(K @ m) / (np.linalg.norm(K) * np.linalg.norm(m)) for m in modes) < 1e-13
    eig = np.linalg.eigvalsh(K) / np.abs(np.linalg.eigvalsh(K)).max()
    assert np.sum(np.abs(eig) < 1e-10) == 6


def test_given_directors_carry_the_curvature_of_a_flat_facet():
    # Four points on a cylinder of radius 1 make a flat bilinear facet; the directors
    # of the true surface give it the hoop curvature 1/R that the facet lacks.
    flat = np.linalg.eigvalsh(element(ON_CYLINDER).curvature())
    curved = np.linalg.eigvalsh(element(ON_CYLINDER, CYLINDER_NORMALS).curvature())
    assert np.allclose(flat, 0.0, atol=1e-12)
    assert sorted(np.abs(curved)) == pytest.approx([0.0, 1.0], abs=0.03)


def test_constant_membrane_strain_patch_on_a_distorted_quad():
    e = element(DISTORTED)
    a, b, c = 1e-3, -2e-3, 5e-4
    u = np.concatenate([[a * x + c * y, b * y, 0.0, 0.0, 0.0, 0.0] for x, y, _ in DISTORTED])
    for xi, eta in [(0.2, 0.3), (-0.6, 0.5), (0.9, -0.8)]:
        assert np.allclose(e.in_plane_operator(xi, eta)[:6] @ u, [a, b, c, 0.0, 0.0, 0.0], atol=1e-15)


def test_obstacle_course():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert scordelis_lo("quad4_curved", 16).ratio == pytest.approx(1.006, abs=0.005)
        assert pinched_hemisphere("quad4_curved", 8).ratio == pytest.approx(0.996, abs=0.005)
        # the drilling stiffness of the global-rotation formulation keeps the twisted
        # beam right where the flat Quad4 is 27-31 % too flexible
        assert twisted_beam("quad4_curved", 12).ratio == pytest.approx(0.995, abs=0.005)
        assert twisted_beam("quad4_curved", 12, direction="out_of_plane").ratio == pytest.approx(0.987, abs=0.005)
