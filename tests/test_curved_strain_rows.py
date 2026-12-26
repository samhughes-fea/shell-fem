"""The curved elements' strain rows against the strains written out, and the values kept while they are used."""

from __future__ import annotations

import numpy as np
import pytest

from laminate_constitutive_model import FSDTModel, Laminate
from shell_fem import CurvedQuad8ShellElement
from shell_fem.pre_processing.element_library._vectors import cross3
from shell_fem.processing.isogeometric.basis import BSplineBasis


@pytest.fixture
def element(cfrp):
    # a patch of a doubly curved surface, off axis
    xy = CurvedQuad8ShellElement.NATURAL_NODES @ np.array([[0.05, 0.01], [-0.012, 0.06]])
    X = np.column_stack([xy, 2.0 * xy[:, 0] ** 2 - 3.0 * xy[:, 1] ** 2 + xy[:, 0] * xy[:, 1] + 0.3 * xy[:, 0]])
    return CurvedQuad8ShellElement(1, range(1, 9), X, Laminate.from_angles(cfrp, [0, 45, 90], 0.25e-3), FSDTModel())


def test_rows_give_the_strains_of_the_module_docstring(element):
    rng = np.random.default_rng(3)
    u, theta = rng.normal(size=(8, 3)), rng.normal(size=(8, 3))
    p = element._point(0.31, -0.47)
    e, d, dd = p["frame"][:2], p["d"], p["dd"]
    beta_i = np.cross(theta, element.directors)
    du, dbeta, beta = p["dNdx"] @ u, p["dNdx"] @ beta_i, p["N"] @ beta_i
    grad = du @ e.T  # grad[b, a] = e_a . u,b
    E = 0.5 * (grad + grad.T)
    w = du - E @ e
    kap = dbeta @ e.T + w @ dd.T  # kap[b, a] = e_a . beta,b + d,a . w,b
    gam = e @ beta + w @ d
    drilling = p["N"] @ theta @ p["frame"][2] - 0.5 * (e[1] @ du[0] - e[0] @ du[1])
    expected = [E[0, 0], E[1, 1], 2 * E[0, 1], kap[0, 0], kap[1, 1], kap[0, 1] + kap[1, 0], gam[1], gam[0], drilling]
    rows = element._standard_rows(0.31, -0.47)
    assert rows @ np.hstack([u, theta]).ravel() == pytest.approx(np.array(expected), rel=1e-12)


def test_rows_are_dropped_once_the_stiffness_is_formed(element):
    element.stiffness_matrix()
    assert element._points and not any("rows" in p for p in element._points.values())
    assert element._standard_rows(0.1, 0.2).flags.writeable


def test_cross3_is_numpys_cross():
    a, b = np.random.default_rng(1).normal(size=(2, 3))
    assert np.array_equal(cross3(a, b), np.cross(a, b))


def test_basis_keeps_its_values_read_only():
    basis = BSplineBasis(3, 5)
    first, values = basis.evaluate(0.37)
    again = basis.evaluate(0.37)
    assert again[0] == first and again[1] is values and not values.flags.writeable
    assert basis.evaluate(0.37, 0)[1].shape == (1, 4)
