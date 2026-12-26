"""MITC3+ against the published element (SO-001): eigenvalues, plates, and the pinched cylinder gap.

``tri3_mitc3p`` and the stand-alone 3D continuum MITC3+ of
:mod:`shell_fem.verification.mitc3_plus_continuum` share no code. Both reproduce the
single-element eigenvalues of Lee, Jeon, Lee and Bathe (2015) and agree with each
other; the continuum element reproduces the plate tables of Ko, Lee, Lee and Bathe
(2017), yet neither reaches their pinched cylinder column at N = 4.
"""

import numpy as np
import pytest

from laminate_constitutive_model import FSDTModel
from shell_fem import MITC3PlusShellElement
from shell_fem.verification import mitc3_plus_continuum as mc
from shell_fem.verification.shell_benchmarks import isotropic_laminate, pinched_cylinder
from shell_fem.verification.thin_shell_convergence import PUBLISHED

RIGHT_TRIANGLE = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
UP = np.tile([0.0, 0.0, 1.0], (3, 1))


def shell_fem_element(**options):
    lam = isotropic_laminate(1.7472e7, 0.3, 1.0e-4)
    return MITC3PlusShellElement(1, (1, 2, 3), RIGHT_TRIANGLE, lam, FSDTModel(shear_correction=1.0),
                                 drilling_factor=0.0, **options)


def nonzero(eigenvalues, count):
    return np.sort(eigenvalues)[-count:]


def test_shell_fem_element_has_the_published_single_element_eigenvalues():
    """Lee, Jeon, Lee and Bathe (2015, Table 2), before condensation: 6 rigid + 3 drilling zeros, then 11."""
    eig = np.linalg.eigvalsh(shell_fem_element().uncondensed_stiffness_matrix())
    assert np.all(np.abs(np.sort(eig)[:9]) < 1e-10)
    assert np.allclose(nonzero(eig, 11), mc.LEE2015_EIGENVALUES, rtol=1e-4, atol=0.0)


def test_continuum_element_has_the_published_single_element_eigenvalues():
    eig = np.linalg.eigvalsh(mc.ContinuumMITC3Plus(RIGHT_TRIANGLE, UP, 1.0e-4, 1.7472e7, 0.3).full_stiffness())
    assert np.all(np.abs(np.sort(eig)[:6]) < 1e-10)
    assert np.allclose(nonzero(eig, 11), mc.LEE2015_EIGENVALUES, rtol=1e-4, atol=0.0)


def test_condensed_stiffness_is_the_same_in_both_codes():
    ours = np.linalg.eigvalsh(shell_fem_element().stiffness_matrix())
    theirs = np.linalg.eigvalsh(mc.ContinuumMITC3Plus(RIGHT_TRIANGLE, UP, 1.0e-4, 1.7472e7, 0.3).stiffness())
    assert np.allclose(nonzero(ours, 9), nonzero(theirs, 9), rtol=1e-6, atol=0.0)


@pytest.mark.parametrize("support", ["clamped", "simply_supported"])
@pytest.mark.parametrize("n", [4, 8])
def test_continuum_element_reproduces_the_published_plate_tables(support, n):
    """Ko et al. (2017, Tables 2 and 4) at t/L = 1/100, on diagonals alternating row by row."""
    assert mc.continuum_square_plate(n, support) == pytest.approx(mc.KO2017_PLATE[support][n], rel=3e-3)


def test_the_published_cylinder_column_is_out_of_reach_of_the_published_element():
    """At N = 4 both codes read about 0.36 on any split of the cells; Ko et al. print 0.4074."""
    published = PUBLISHED[("pinched_cylinder", "MITC3+")][4]
    ours = pinched_cylinder("tri3_mitc3p", 4).ratio
    theirs = {d: mc.continuum_pinched_cylinder(4, d) for d in ("uniform", "flipped", "alternate")}
    assert ours == pytest.approx(theirs["uniform"], rel=0.015)
    assert max(theirs.values()) < 0.95 * published
