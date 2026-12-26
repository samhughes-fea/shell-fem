"""MITC9 on the curved 8- and 9-node quads (quad8_mitc9, quad9_mitc9) and the untied Tri6."""

import warnings

import numpy as np
import pytest

from laminate_constitutive_model import FSDTModel
from shell_fem import MITC9Quad8ShellElement, MITC9ShellElement, Tri6ShellElement
from shell_fem.verification.shell_benchmarks import isotropic_laminate, locking_sweep

LAMINATE = isotropic_laminate(1e7, 0.3, 0.05)
_NATURAL = [(-1, -1), (1, -1), (1, 1), (-1, 1), (0, -1), (1, 0), (0, 1), (-1, 0), (0, 0)]


def on_sphere(n):
    pts = np.array([[0.15 * a, 0.12 * b + 0.02 * a, 1.0] for a, b in _NATURAL[:n]])
    return pts / np.linalg.norm(pts, axis=1, keepdims=True)


def rigid_modes(X):
    modes = [np.concatenate([np.r_[t, np.zeros(3)] for _ in X]) for t in np.eye(3)]
    return modes + [np.concatenate([np.r_[np.cross(r, x), r] for x in X]) for r in np.eye(3)]


@pytest.mark.parametrize("cls, n", [(MITC9Quad8ShellElement, 8), (MITC9ShellElement, 9)])
def test_rigid_body_modes_are_exactly_six_on_a_doubly_curved_element(cls, n):
    X = on_sphere(n)
    K = cls(1, list(range(n)), X, LAMINATE, FSDTModel()).stiffness_matrix()
    assert max(np.linalg.norm(K @ m) / (np.linalg.norm(K) * np.linalg.norm(m)) for m in rigid_modes(X)) < 1e-13
    eig = np.linalg.eigvalsh(K) / np.abs(np.linalg.eigvalsh(K)).max()
    assert np.sum(np.abs(eig) < 1e-10) == 6


@pytest.mark.parametrize("cls, n", [(MITC9Quad8ShellElement, 8), (MITC9ShellElement, 9)])
def test_constant_membrane_strain_patch(cls, n):
    corners = np.array([[0.0, 0.0, 0.0], [1.2, 0.1, 0.0], [0.9, 1.1, 0.0], [-0.1, 0.8, 0.0]])
    X = np.vstack([corners] + [(corners[i] + corners[(i + 1) % 4]) / 2 for i in range(4)] + [corners.mean(0)])[:n]
    e = cls(1, list(range(n)), X, LAMINATE, FSDTModel())
    a, b, c = 1e-3, -2e-3, 5e-4
    u = np.concatenate([[a * x + c * y, b * y, 0.0, 0.0, 0.0, 0.0] for x, y, _ in X])
    for xi, eta in [(0.2, 0.3), (-0.6, 0.5)]:
        assert np.allclose(e.in_plane_operator(xi, eta)[:6] @ u, [a, b, c, 0.0, 0.0, 0.0], atol=1e-14)


def test_the_9_node_mitc9_does_not_lock_the_thin_free_hyperboloid():
    """Bending-dominated, doubly curved, R/t = 1000 on a regular 4 x 4: MITC9 within 3%,
    the selective curved Quad8 at about half."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        nine = locking_sweep("hyperboloid_free", "quad9_mitc9", n=4, slenderness=(1000.0,), reference_n=16)[0].ratio
        eight = locking_sweep("hyperboloid_free", "quad8_curved", n=4, slenderness=(1000.0,), reference_n=16)[0].ratio
    assert nine == pytest.approx(1.0, abs=0.03)
    assert eight < 0.7


def test_untied_tri6_options():
    X = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.2, 0.9, 0.0], [0.5, 0.0, 0.0], [0.6, 0.45, 0.0], [0.1, 0.45, 0.0]])
    e = Tri6ShellElement(1, list(range(6)), X, LAMINATE, FSDTModel(), tying="none")
    assert e.membrane == "standard" and e.shear_rule() == e.stiffness_rule() == e.membrane_rule()
    with pytest.raises(ValueError):
        Tri6ShellElement(1, list(range(6)), X, LAMINATE, FSDTModel(), tying="mitc9")
