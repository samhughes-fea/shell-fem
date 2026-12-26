"""Geometrically nonlinear statics: corotational shells and Newton equilibrium.

The corotational force and tangent are checked against finite differences for every
shell element, the solver against linear statics and linear buckling at small load,
and against closed forms and Sze, Liu and Lo (2004) at large deflection.
"""

import numpy as np
import pytest

from conftest import simply_supported
from laminate_constitutive_model import FSDTModel, Laminate
from shell_fem import (
    DOF, BoundaryConditions, FEAMesh, GeometricNonlinearityNotImplemented, GeometricNonlinearRunner,
    LinearBucklingRunner, LinearStaticRunner, LoadCase, NonlinearConvergenceError)
from shell_fem.pre_processing.mesh_library.builders import CylindricalPanelBuilder, RectangularPlateBuilder
from shell_fem.processing.nonlinear import CorotationalShell, NonlinearState
from shell_fem.processing import AssembleTangentSystem
from shell_fem.processing.nonlinear.rotations import (
    batch_rotation_vector,
    batch_spin_to_rotvec,
    rotation_matrix,
    rotation_vector,
    spin_to_rotvec,
    spin_to_rotvec_derivative,
)
from shell_fem.verification import nonlinear_benchmarks as nb
from shell_fem.verification.shell_benchmarks import isotropic_laminate

ELEMENTS = ("quad4", "tri3", "quad8", "quad8_curved", "tri6")


# ------------------------------------------------------------------ rotations
@pytest.mark.parametrize("scale", [1e-7, 1e-3, 0.4, 2.5, 3.1])
def test_rotation_vector_inverts_the_exponential(scale):
    theta = scale * np.array([0.3, -0.8, 0.52]) / np.linalg.norm([0.3, -0.8, 0.52])
    R = rotation_matrix(theta)
    assert np.allclose(R @ R.T, np.eye(3), atol=1e-14) and np.linalg.det(R) == pytest.approx(1.0)
    assert np.allclose(rotation_vector(R), theta, atol=1e-12)
    assert np.allclose(batch_rotation_vector(R[None])[0], theta, atol=1e-12)


@pytest.mark.parametrize("scale", [1e-6, 0.3, 2.0])
def test_spin_map_and_its_derivative_match_differences(scale):
    rng = np.random.default_rng(3)
    theta, spin, m = rng.normal(size=3), rng.normal(size=3), rng.normal(size=3)
    theta *= scale / np.linalg.norm(theta)
    h = 1e-6
    fd = (rotation_vector(rotation_matrix(h * spin) @ rotation_matrix(theta))
          - rotation_vector(rotation_matrix(-h * spin) @ rotation_matrix(theta))) / (2 * h)
    assert np.allclose(spin_to_rotvec(theta) @ spin, fd, atol=1e-7)
    assert np.allclose(batch_spin_to_rotvec(theta[None])[0], spin_to_rotvec(theta), atol=1e-14)
    L = spin_to_rotvec_derivative(theta, m)
    for j in range(3):
        probe = theta.astype(complex)
        probe[j] += 1e-30j
        assert np.allclose(L[:, j], (spin_to_rotvec(probe).T @ m).imag / 1e-30, atol=1e-12)


# --------------------------------------------------------- corotational element
def _curved_element(element):
    lam = isotropic_laminate(1.0e3, 0.3, 0.05)
    with pytest.warns(UserWarning) if element == "quad8" else _nothing():
        mesh = CylindricalPanelBuilder(2.0, 1.0, 1, 1, 0.0, 40.0, element=element).build(lam, FSDTModel())
    return mesh.elements[0]


class _nothing:
    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


def _perturbed(x, R, j, h):
    a, k = divmod(j, 6)
    x, R = x.copy(), R.copy()  # x: node translations
    if k < 3:
        x[a, k] += h
    else:
        v = np.zeros(3)
        v[k - 3] = h
        R[a] = rotation_matrix(v) @ R[a]
    return x, R


@pytest.mark.parametrize("second_order", [False, True])
@pytest.mark.parametrize("element", ELEMENTS)
def test_corotational_tangent_is_the_derivative_of_the_force(element, second_order):
    e = _curved_element(element)
    shell = CorotationalShell.from_element(e, second_order=second_order)
    rng = np.random.default_rng(7)
    Q = rotation_matrix([0.7, -1.2, 0.4])
    X, n = e.coordinates, e.N_NODES
    x = X @ Q.T + 0.03 * rng.normal(size=X.shape) + [0.3, 0.1, -0.2] - X
    R = np.array([rotation_matrix(0.05 * rng.normal(size=3)) @ Q for _ in range(n)])
    _, K = shell.force_and_tangent(x, R)
    h = 1e-6
    K_fd = np.column_stack([
        (shell.internal_force(*_perturbed(x, R, j, h)) - shell.internal_force(*_perturbed(x, R, j, -h))) / (2 * h)
        for j in range(6 * n)])
    assert np.abs(K - K_fd).max() <= 1e-7 * np.abs(K_fd).max()


@pytest.mark.parametrize("element", ELEMENTS)
def test_rigid_motion_has_no_internal_force_and_small_motion_is_linear(element):
    e = _curved_element(element)
    shell = CorotationalShell.from_element(e)
    X, n = e.coordinates, e.N_NODES
    Q = rotation_matrix([2.0, -0.5, 1.1])
    f_rigid = shell.internal_force(X @ Q.T + [1.0, -2.0, 3.0] - X, np.array([Q] * n))
    K = e.stiffness_matrix()
    assert np.abs(f_rigid).max() <= 1e-10 * np.abs(K).max()
    rng = np.random.default_rng(0)
    u = 1e-7 * rng.normal(size=6 * n)
    R = np.array([rotation_matrix(t) for t in u.reshape(n, 6)[:, 3:]])
    assert np.allclose(shell.internal_force(u.reshape(n, 6)[:, :3], R), K @ u, rtol=0, atol=1e-5 * np.abs(K @ u).max())


def test_assembled_tangent_is_the_derivative_of_the_assembled_force():
    bench = nb.cantilever_end_moment("quad8_curved", 2, steps=4)
    mesh, step = bench.results.mesh, bench.results.steps[1]
    state = NonlinearState.undeformed(mesh)
    state.u, state.R = step.positions - state.X, step.rotations.copy()
    system = AssembleTangentSystem(mesh)
    _, K = system.run(state)
    K = K.toarray()
    h = 1e-6
    for j in range(0, mesh.n_dof, 5):
        e = np.zeros(mesh.n_dof)
        e[j] = h
        plus, minus = state.copy(), state.copy()
        plus.apply(e)
        minus.apply(-e)
        column = (system.run(plus, False)[0] - system.run(minus, False)[0]) / (2 * h)
        assert np.allclose(K[:, j], column, atol=1e-7 * np.abs(K).max())


# ------------------------------------------------------------- against linear
@pytest.mark.parametrize("element", ["quad4", "quad8_curved"])
def test_small_load_matches_linear_statics(aluminium, element):
    a = 0.2
    named = RectangularPlateBuilder(a, a, 4, 4, element=element).build_named(
        Laminate.from_angles(aluminium, [0.0], 0.002), FSDTModel())
    bcs = simply_supported(named.mesh, a, a)
    load = LoadCase().add_pressure(1.0)  # deflection ~1e-4 of the thickness
    linear = LinearStaticRunner(named.mesh, bcs, load).execute().get_results()[load.name]
    nonlinear = GeometricNonlinearRunner(named.mesh, bcs, load, n_steps=1).execute().get_results()
    U, U_lin = nonlinear.final.displacements, linear.displacements
    assert np.allclose(U, U_lin, rtol=0, atol=1e-5 * np.abs(U_lin).max())
    assert nonlinear.final.iterations <= 3


def test_starting_tangent_reproduces_linear_buckling():
    """Along the straight path of a column, K_T(lambda) = K + lambda K_g: the same critical load."""
    L, b, h, E = 1.0, 0.05, 0.005, 70.0e9
    lam = isotropic_laminate(E, 0.0, h)
    named = RectangularPlateBuilder(b, L, 1, 8, element="quad8_curved").build_named(lam, FSDTModel())
    mesh = named.mesh
    bcs = BoundaryConditions().clamp(named.nodes("bottom"))
    load = LoadCase("axial")
    for node in named.nodes("top"):
        load.add_nodal_load(node, DOF.UY, -1.0 / len(named.nodes("top")))
    linear = LinearBucklingRunner(mesh, bcs, load).execute().get_results().critical_load_factor
    factor = 0.2 * linear
    run = GeometricNonlinearRunner(mesh, bcs, load.scaled(factor), n_steps=1).execute().get_results()
    from shell_fem.processing.static.operations.constraints import ConstraintEliminator

    T, _ = ConstraintEliminator().build(mesh, bcs)
    system = AssembleTangentSystem(mesh, bcs)
    K0 = (T.T @ system.run(NonlinearState.undeformed(mesh))[1] @ T).toarray()
    state = NonlinearState.undeformed(mesh)
    state.u, state.R = run.final.positions - state.X, run.final.rotations
    K1 = (T.T @ system.run(state)[1] @ T).toarray()
    Kg = (K1 - K0) / factor
    mu = np.linalg.eigvals(np.linalg.solve(K0, -Kg)).real
    critical = 1.0 / mu.max()
    assert critical == pytest.approx(linear, rel=0.01)


# --------------------------------------------------------------- benchmarks
@pytest.mark.parametrize("element, n", [("quad4", 16), ("quad8_curved", 8)])
def test_end_moment_rolls_the_cantilever_into_a_ring(element, n):
    bench = nb.cantilever_end_moment(element, n)
    u, w, rotation = bench.values[-1]
    assert u == pytest.approx(12.0, abs=1e-6) and w == pytest.approx(0.0, abs=1e-6)
    assert rotation == pytest.approx(2.0 * np.pi, rel=1e-6)
    for err in bench.errors().values():
        assert np.all(np.abs(err) < 4e-3)
    assert bench.results.total_iterations <= 8 * len(bench.results)


def test_end_shear_matches_the_elastica_and_sze():
    bench = nb.cantilever_end_shear("quad4", 16)
    for err in bench.errors().values():
        assert np.all(np.abs(err) < 4e-3)
    u_ref, w_ref = nb.elastica_tip(4.0)
    assert bench.values[-1] / 10.0 == pytest.approx([u_ref, w_ref], rel=2e-3)


def test_elastica_reference_is_linear_at_small_load():
    u, w = nb.elastica_tip(1e-4)
    assert w == pytest.approx(1e-4 / 3.0, rel=1e-4)
    assert u < 1e-8


def test_hinged_roof_snap_through_under_displacement_control():
    bench = nb.hinged_roof("quad8_curved", 8)
    for deflection, (load,) in bench.reference.items():
        assert nb.roof_load_at(bench, deflection) == pytest.approx(load, rel=0.015)
    peak = bench.values[: np.searchsorted(bench.load, 15.0), 0].max()
    assert peak == pytest.approx(0.7421 * 3000.0, rel=0.01)


def test_an_increment_that_cannot_converge_raises():
    with pytest.raises(NonlinearConvergenceError, match="did not converge"):
        nb.cantilever_end_shear("quad4", 4, steps=1, max_iterations=1, min_increment=0.4)


def test_pinched_hemisphere_follows_sze():
    bench = nb.pinched_hemisphere("quad8_curved", 8, steps=10)
    errors = bench.errors()
    assert np.all(np.abs(errors[20.0]) < 0.01)
    assert np.all(np.abs(errors[400.0]) < 0.06)


def test_slit_annular_plate_follows_sze():
    bench = nb.slit_annular_plate("quad8_curved", 3, 15, steps=16)
    for err in bench.errors().values():
        assert np.all(np.abs(err) < 0.03)


# -------------------------------------------------------- controls and scope
def test_prescribed_values_scale_with_the_load_factor():
    bench = nb.hinged_roof("quad8_curved", 2, w_max=1.0, steps=4)
    assert np.allclose(bench.load, [0.0, 0.25, 0.5, 0.75, 1.0])
    lam, reaction = bench.results.reaction_path(bench.results.mesh.closest_node((0.0, 0.0, 0.0)), DOF.UZ)
    assert np.all(np.diff(reaction) < 0.0)  # pushing down takes a growing downward force


def test_runner_lands_on_every_requested_load_factor():
    bench = nb.cantilever_end_shear("quad4", 4, steps=3)
    results = bench.results
    for target in (1 / 3, 2 / 3, 1.0):
        assert results.at(target).load_factor == pytest.approx(target)
    with pytest.raises(KeyError):
        results.at(0.123)
    with pytest.raises(ValueError):
        GeometricNonlinearRunner(results.mesh, BoundaryConditions(), LoadCase(), load_factors=[0.5, 0.2])


def test_unsupported_models_raise(aluminium, cfrp):
    from laminate_constitutive_model import HygrothermalState
    from laminate_constitutive_model import LayerwiseModel

    mesh = FEAMesh.rectangular_plate(0.1, 0.1, 2, 2, Laminate.from_angles(aluminium, [0.0], 0.002), FSDTModel())
    bcs = BoundaryConditions().clamp(mesh.nodes_on_line(0, 0.0))
    hot = LoadCase().set_hygrothermal(HygrothermalState(delta_temperature=10.0))
    with pytest.raises(GeometricNonlinearityNotImplemented, match="hygrothermal"):
        GeometricNonlinearRunner(mesh, bcs, hot).execute()
    spun = LoadCase().add_centrifugal(10.0)
    with pytest.raises(GeometricNonlinearityNotImplemented, match="centrifugal"):
        GeometricNonlinearRunner(mesh, bcs, spun).execute()
    enriched = FEAMesh.rectangular_plate(0.1, 0.1, 2, 2, Laminate.from_angles(cfrp, [0.0, 90.0], 0.002),
                                         LayerwiseModel())
    with pytest.raises(GeometricNonlinearityNotImplemented, match="enrichment"):
        AssembleTangentSystem(enriched)
