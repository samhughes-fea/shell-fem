"""MITC6-type membrane tying of the curved Tri6 (covariant edge strains tied at edge Gauss points and means)."""

import numpy as np
import pytest

from laminate_constitutive_model import FSDTModel
from shell_fem import Tri6ShellElement
from shell_fem.verification.shell_benchmarks import isotropic_laminate

CURVED = np.array([[0.0, 0.0, 0.0], [1.2, 0.1, 0.05], [0.1, 1.0, 0.1],
                   [0.6, 0.0, 0.03], [0.65, 0.6, 0.1], [0.0, 0.5, 0.07]])
FLAT = np.array([[0.0, 0.0, 0.0], [1.2, 0.1, 0.0], [0.1, 1.0, 0.0],
                 [0.6, 0.05, 0.0], [0.65, 0.55, 0.0], [0.05, 0.5, 0.0]])  # straight-sided, distorted


def element(X, **options):
    return Tri6ShellElement(1, range(1, 7), X, isotropic_laminate(1e7, 0.3, 0.05), FSDTModel(), **options)


def test_rigid_body_modes_are_exactly_six():
    K = element(CURVED).stiffness_matrix()
    modes = [np.concatenate([np.r_[t, np.zeros(3)] for _ in CURVED]) for t in np.eye(3)]
    modes += [np.concatenate([np.r_[np.cross(r, x), r] for x in CURVED]) for r in np.eye(3)]
    assert max(np.linalg.norm(K @ m) / (np.linalg.norm(K) * np.linalg.norm(m)) for m in modes) < 1e-13
    eig = np.linalg.eigvalsh(K) / np.abs(np.linalg.eigvalsh(K)).max()
    assert np.sum(np.abs(eig) < 1e-10) == 6


def test_constant_membrane_strain_patch_on_a_distorted_element():
    # exact on straight-sided triangles of any shape; with curved in-plane edges the
    # covariant tying reproduces a constant strain only approximately (U7)
    e = element(FLAT)
    a, b, c = 1e-3, -2e-3, 5e-4
    u = np.concatenate([[a * x + c * y, b * y, 0.0, 0.0, 0.0, 0.0] for x, y, _ in FLAT])
    for xi, eta in [(0.2, 0.3), (0.6, 0.1), (0.05, 0.9)]:
        assert np.allclose(e.in_plane_operator(xi, eta)[:3] @ u, [a, b, c], atol=1e-15)


def test_tying_treats_the_three_edges_alike():
    # relabelling the corners (1, 2, 3) -> (2, 3, 1) permutes the stiffness and changes nothing else
    order = [1, 2, 0, 4, 5, 3]
    K = element(CURVED).stiffness_matrix()
    K_rotated = element(CURVED[order]).stiffness_matrix()
    dofs = np.concatenate([np.arange(6 * i, 6 * i + 6) for i in order])
    assert np.allclose(K_rotated, K[np.ix_(dofs, dofs)], rtol=0, atol=1e-9 * np.abs(K).max())


def test_standard_membrane_is_kept_as_an_option():
    with pytest.raises(ValueError, match="membrane"):
        element(CURVED, membrane="reduced")
    assert not np.allclose(element(CURVED, membrane="standard").stiffness_matrix(), element(CURVED).stiffness_matrix())
