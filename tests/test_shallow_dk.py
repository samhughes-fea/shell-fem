"""Shallow-shell (Marguerre) DKT and DKQ, plan v2 D2 (K4): the go/no-go experiment.

The variants keep the flat element's nodes and DOFs and read it as a shallow
shell rising z0 = q - sum N_i q_i off the facet (q = 1/2 x^T b x, zero at the
nodes). Three couplings were tried; the gate (halve flat DKQ's error on
Scordelis-Lo and the hemisphere at 8 x 8) fails for all of them, so these tests
record why.
"""

import warnings

import numpy as np
import pytest

from shell_fem import CLPTModel, DKQShellElement, DKTShellElement
from shell_fem.pre_processing.element_library.kirchhoff_shell import ShallowDKQShellElement, ShallowDKTShellElement
from shell_fem.verification.shell_benchmarks import isotropic_laminate, pinched_hemisphere, scordelis_lo

R = 10.0


def _sphere(theta, phi):
    return R * np.array([np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)])


QUAD = np.array([_sphere(t, p) for t, p in [(0.5, 0.0), (0.5, 0.25), (0.7, 0.25), (0.7, 0.0)]])
TRI = QUAD[:3]
LAM = isotropic_laminate(6.825e7, 0.3, 0.04)


def _element(cls, X, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return cls(1, tuple(range(1, len(X) + 1)), X, LAM, CLPTModel(), **kw)


def _rigid_residual(e):
    X = e.coordinates
    K = e.stiffness_matrix()
    modes = [np.concatenate([np.r_[t, np.zeros(3)] for _ in X]) for t in np.eye(3)]
    modes += [np.concatenate([np.r_[np.cross(r, x), r] for x in X]) for r in np.eye(3)]
    return max(np.linalg.norm(K @ m) / (np.linalg.norm(K) * np.linalg.norm(m)) for m in modes)


@pytest.mark.parametrize("cls,X", [(ShallowDKQShellElement, QUAD), (ShallowDKTShellElement, TRI)])
def test_directors_give_the_sphere_curvature(cls, X):
    e = _element(cls, X, directors=X / R)
    # signed against the element normal: the node order here makes e3 point inwards
    assert e.frame[2] @ X.mean(axis=0) < 0.0
    assert e.curvature_local == pytest.approx(np.eye(2) / R, abs=2e-3 / R)
    tensor = _element(cls, X, curvature=(np.eye(3) - np.outer(e.frame[2], e.frame[2])) / R)
    assert tensor.curvature_local == pytest.approx(np.eye(2) / R, abs=1e-12)
    assert [e.rise(*p) for p in e.NATURAL_NODES] == pytest.approx(np.zeros(len(X)), abs=1e-12)


@pytest.mark.parametrize("flat,cls,X", [(DKQShellElement, ShallowDKQShellElement, QUAD),
                                        (DKTShellElement, ShallowDKTShellElement, TRI)])
@pytest.mark.parametrize("rule", ["centroid", "full", "rise"])
def test_zero_curvature_is_the_flat_element(flat, cls, X, rule):
    a = _element(flat, X).stiffness_matrix()
    b = _element(cls, X, curvature=np.zeros((3, 3)), shallow_rule=rule).stiffness_matrix()
    assert b == pytest.approx(a, rel=1e-12, abs=1e-9 * np.abs(a).max())


@pytest.mark.parametrize("cls,X", [(ShallowDKQShellElement, QUAD), (ShallowDKTShellElement, TRI)])
def test_slope_coupling_strains_rigid_rotations_and_rise_coupling_does_not(cls, X):
    # z0 is zero at the nodes, so the linear in-plane field cannot carry the -theta z0
    # a rotating curved element needs: z0,a w,b strains a rigid rotation.
    assert _rigid_residual(_element(cls, X, directors=X / R, shallow_rule="centroid")) > 1e-5
    assert _rigid_residual(_element(cls, X, directors=X / R, shallow_rule="full")) > 1e-5
    # the rotation-free form eps += z0 kappa keeps the six rigid-body modes
    assert _rigid_residual(_element(cls, X, directors=X / R, shallow_rule="rise")) < 1e-13


def test_shallow_rule_is_checked():
    with pytest.raises(ValueError, match="shallow_rule"):
        _element(ShallowDKQShellElement, QUAD, directors=QUAD / R, shallow_rule="one")
    with pytest.raises(ValueError, match="curvature"):
        _element(ShallowDKQShellElement, QUAD)


GATE = {  # ratio to the course reference at 8 x 8 (486 DOF), CLPT
    ("scordelis_lo", "quad4_dkq", None): 1.0479,
    ("scordelis_lo", "quad4_dkq_shallow", "centroid"): 1.0479,
    ("scordelis_lo", "quad4_dkq_shallow", "full"): 0.7818,
    ("scordelis_lo", "quad4_dkq_shallow", "rise"): 1.0383,
    ("pinched_hemisphere", "quad4_dkq", None): 1.0079,
    ("pinched_hemisphere", "quad4_dkq_shallow", "centroid"): 0.9962,
    ("pinched_hemisphere", "quad4_dkq_shallow", "full"): 0.1548,
    ("pinched_hemisphere", "quad4_dkq_shallow", "rise"): 1.0155,
}


@pytest.mark.parametrize("key", list(GATE))
def test_gate_numbers(key):
    problem, element, rule = key
    build = {"scordelis_lo": scordelis_lo, "pinched_hemisphere": pinched_hemisphere}[problem]
    options = {} if rule is None else {"shallow_rule": rule}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ratio = build(element, 8, kinematics=CLPTModel(), **options).ratio
    assert ratio == pytest.approx(GATE[key], abs=1e-4)


def test_gate_fails():
    def error(problem, rule):
        return abs(GATE[(problem, "quad4_dkq_shallow" if rule else "quad4_dkq", rule)] - 1.0)

    for rule in ("centroid", "full", "rise"):
        halves = [error(p, rule) <= 0.5 * error(p, None) for p in ("scordelis_lo", "pinched_hemisphere")]
        assert not all(halves)
