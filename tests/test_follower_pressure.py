"""Follower pressure: force along the current normal, its load stiffness, and two closed forms."""

import warnings

import numpy as np
import pytest

from laminate_constitutive_model import CLPTModel, FSDTModel
from shell_fem import DOF, ArcLengthRunner, BoundaryConditions, GeometricNonlinearRunner, LinearBucklingRunner, LoadCase
from shell_fem.pre_processing.mesh_library.builders import CylindricalPanelBuilder
from shell_fem.processing.nonlinear import NonlinearState
from shell_fem.processing import AssembleFollowerPressure
from shell_fem.processing.nonlinear.operations import without_pressure
from shell_fem.processing.static.operations.assembly import AssembleLoadVector
from shell_fem.verification.shell_benchmarks import isotropic_laminate

ELEMENTS = ("quad4", "tri3", "quad8_curved", "tri6", "quad4_curved", "quad4_dkq", "tri3_dkt", "quad8")


def _panel(element):
    kinematics = CLPTModel() if "dk" in element else FSDTModel()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # flat Quad8 on a curved panel warns
        return CylindricalPanelBuilder(2.0, 1.0, 2, 3, 0.0, 60.0, element=element).build(
            isotropic_laminate(1.0e3, 0.3, 0.05), kinematics)


@pytest.mark.parametrize("element", ELEMENTS)
def test_load_stiffness_is_the_derivative_of_the_follower_force(element):
    mesh = _panel(element)
    follower = AssembleFollowerPressure(mesh, LoadCase().add_pressure(lambda x: 1.0 + 0.3 * x[0]))
    state = NonlinearState.undeformed(mesh)
    state.u = 0.1 * np.random.default_rng(0).normal(size=state.u.shape)
    _, K = follower.run(state)
    K = K.toarray()
    h = 1e-6
    for j in mesh.standard_dof_indices()[:, :3].ravel():
        e = np.zeros(mesh.n_dof)
        e[j] = h
        plus, minus = state.copy(), state.copy()
        plus.apply(e)
        minus.apply(-e)
        column = (follower.run(plus, False)[0] - follower.run(minus, False)[0]) / (2 * h)
        assert np.allclose(K[:, j], column, rtol=0, atol=1e-6 * np.abs(K).max())
    assert not np.allclose(K, K.T)  # unsymmetric element by element


@pytest.mark.parametrize("element", ELEMENTS[:-1])
def test_on_the_undeformed_mesh_the_follower_force_is_the_dead_pressure_load(element):
    """Flat Quad8 is left out: it integrates the dead pressure on its projected plane."""
    mesh = _panel(element)
    load = LoadCase().add_pressure(lambda x: 1.0 + 0.3 * x[0])
    f, _ = AssembleFollowerPressure(mesh, load).run(NonlinearState.undeformed(mesh), tangent=False)
    dead = AssembleLoadVector(mesh).run(load)
    translations = mesh.standard_dof_indices()[:, :3].ravel()
    assert np.allclose(f[translations], dead[translations], rtol=0, atol=1e-12 * np.abs(dead).max())
    assert not np.any(AssembleLoadVector(mesh).run(without_pressure(load)))


def _ring(element, n, R=1.0, h=0.01, E=1.0e6):
    """A thin ring as a short closed cylinder about x, held to plane, inextensible-free motion in y-z."""
    mesh = CylindricalPanelBuilder(R, 0.05, 1, n, 0.0, 360.0, element=element).build_named(
        isotropic_laminate(E, 0.0, h), FSDTModel()).mesh
    bcs = BoundaryConditions().fix(mesh.node_ids, [DOF.UX, DOF.RY, DOF.RZ])
    bcs.fix([mesh.closest_node((0.0, R, 0.0)), mesh.closest_node((0.0, -R, 0.0))], [DOF.UZ])
    bcs.fix([mesh.closest_node((0.0, 0.0, R))], [DOF.UY])
    return mesh, bcs


def test_ring_under_external_follower_pressure_buckles_at_three_EI_over_R_cubed():
    R, h, E = 1.0, 0.01, 1.0e6
    mesh, bcs = _ring("quad8_curved", 24, R, h, E)
    p_cr = 3.0 * E * h**3 / 12.0 / R**3  # per unit length, nu = 0
    load = LoadCase("external").add_pressure(-p_cr)  # normals point outward
    results = ArcLengthRunner(mesh, bcs, load, initial_load_factor=0.2, max_load_factor=1.6, max_arc=1.0,
                              pressure="follower").execute().get_results()
    first = results.bifurcations[0]
    assert first.load_factor == pytest.approx(1.0, rel=0.02)
    assert not results.limit_points
    # a dead (fixed-direction) pressure is stiffer, and matches linear buckling
    dead = ArcLengthRunner(mesh, bcs, load, initial_load_factor=0.2, max_load_factor=1.6,
                           max_arc=1.0).execute().get_results()
    linear = LinearBucklingRunner(mesh, bcs, load).execute().get_results().critical_load_factor
    assert dead.bifurcations[0].load_factor == pytest.approx(linear, rel=0.01)
    assert linear > 1.05


def test_dead_pressure_buckling_depends_on_how_the_ring_is_held():
    """4 EI / R^3 with symmetry on a quarter, 36/11 held at three points: a dead pressure works in a rotation."""
    R, h, E = 1.0, 0.01, 1.0e6
    load = LoadCase().add_pressure(-E * h**3 / 12.0 / R**3)
    whole = LinearBucklingRunner(*_ring("quad8_curved", 24, R, h, E), load).execute().get_results()
    assert whole.critical_load_factor == pytest.approx(36.0 / 11.0, rel=2e-3)
    quarter = CylindricalPanelBuilder(R, 0.05, 1, 6, 0.0, 90.0).build_named(isotropic_laminate(E, 0.0, h), FSDTModel())
    bcs = BoundaryConditions().fix(quarter.mesh.node_ids, [DOF.UX, DOF.RY, DOF.RZ])
    bcs.fix(quarter.nodes("phi0"), [DOF.UZ, DOF.RX]).fix(quarter.nodes("phi1"), [DOF.UY, DOF.RX])
    held = LinearBucklingRunner(quarter.mesh, bcs, load).execute().get_results()
    assert held.critical_load_factor == pytest.approx(4.0, rel=2e-3)


@pytest.mark.parametrize("element, n", [("quad8_curved", 16), ("quad4", 48)])
def test_pressurised_cylinder_matches_the_membrane_closed_form(element, n):
    """Hoop stretch s = r / R of a ring under internal pressure, x = p R / (E h), at 2% strain.

    Quad4 (linear corotational strain): follower s - 1 = x / (1 - x), dead s - 1 = x.
    Curved Quad8 (second-order membrane strains, a St Venant-Kirchhoff membrane):
    follower s^2 = 1 + 2 x, dead s (s^2 - 1) / 2 = x.
    """
    R, h, E = 1.0, 0.01, 1.0e6
    mesh, bcs = _ring(element, n, R, h, E)
    x = 0.02
    load = LoadCase("internal").add_pressure(x * E * h / R)
    if element == "quad4":
        expected = {"follower": x / (1.0 - x), "dead": x}
    else:
        dead_s = np.roots([0.5, 0.0, -0.5, -x])
        expected = {"follower": np.sqrt(1.0 + 2.0 * x) - 1.0, "dead": float(dead_s[np.isreal(dead_s)].real.max()) - 1.0}
    for mode, strain in expected.items():
        results = GeometricNonlinearRunner(mesh, bcs, load, n_steps=4, pressure=mode).execute().get_results()
        radius = np.linalg.norm(results.final.positions[:, 1:], axis=1)
        assert radius.mean() / R - 1.0 == pytest.approx(strain, rel=5e-3)
        assert radius.std() < 1e-4 * R
    assert expected["follower"] > expected["dead"]


def test_follower_reactions_vanish_where_nothing_holds_the_ring():
    """The pressure on a closed ring is self-equilibrated: only round-off reaches the free DOFs and supports."""
    mesh, bcs = _ring("quad4", 24)
    load = LoadCase().add_pressure(1.0e2)
    results = GeometricNonlinearRunner(mesh, bcs, load, n_steps=2, pressure="follower").execute().get_results()
    held = {mesh.dof_index(node, dof) for node, dof in bcs.numeric_prescribed()}
    in_plane = [mesh.dof_index(node, dof) for node in mesh.node_ids for dof in (DOF.UY, DOF.UZ)]
    free = [i for i in in_plane if i not in held]
    scale = 1.0e2 * 2.0 * np.pi * 0.05 / len(mesh.node_ids)  # nodal share of the pressure force
    assert np.abs(results.final.reactions[free]).max() < 1e-5 * scale
    supports = [i for i in in_plane if i in held]
    assert np.abs(results.final.reactions[supports]).max() < 1e-5 * scale
