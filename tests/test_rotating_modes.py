"""Prestressed and spinning structures: rotating-frame modes against closed forms (R12, V9; roadmap R8)."""

import warnings

import numpy as np
import pytest

import shell_fem.processing.vibration.rotating as rotating
from shell_fem import (DOF, BoundaryConditions, CylindricalPanelBuilder, FSDTModel, HygrothermalState, LoadCase,
                       RectangularPlateBuilder, StructuralGlobalSolver, campbell_diagram, linear_buckling, rotating_modes, solid_block,
                       vibration_modes)
from shell_fem.processing.eigenpairs import negative_eigenvalues
from shell_fem.processing.nonlinear import NewtonEquilibrium, NonlinearConvergenceError
from shell_fem.processing.nonlinear.rotations import rotation_matrix
from shell_fem.processing.static.operations.linear_solvers import SingularStiffnessError
from shell_fem.processing.vibration import gyroscopic_eigenpairs, rigid_body_displacements
from shell_fem.verification import rotating_benchmarks as rb
from shell_fem.verification.shell_benchmarks import isotropic_laminate

WALL = isotropic_laminate(70e9, 0.3, 0.01, density=2700.0)


def _strip(element="quad8", n=4, laminate=WALL):
    named = RectangularPlateBuilder(1.0, 0.1, n, 1, origin=(0.0, -0.05, 0.0), element=element).build_named(
        laminate, FSDTModel())
    return named, BoundaryConditions().clamp(named.nodes("left"))


@pytest.mark.parametrize("element", ["quad8", "quad8_curved", "quad4", "quad4_curved", "tri6"])
def test_coriolis_and_softening_of_rigid_motion(element):
    """G is skew and gives 2 rho a x v; a turn about the axis meets no net stiffness in centrifugal prestress."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        named = CylindricalPanelBuilder(0.5, 0.2, 2, 16, 0.0, 360.0, element=element).build_named(WALL, FSDTModel())
    mesh, axis = named.mesh, (1.0, 0.0, 0.0)
    held = BoundaryConditions().clamp(named.nodes("x0"))
    centrifugal = StructuralGlobalSolver().solve(mesh, held, LoadCase().add_centrifugal(1.0, axis=axis))
    system = rotating.AssembleRotatingSystem(mesh, axis).run(0.0, 0.0, centrifugal)
    G, S = system.gyroscopic.toarray(), system.spin_softening.toarray()
    r = rigid_body_displacements(mesh)
    mass = mesh.elements[0].laminate.areal_density() * sum(e.area for e in mesh.elements)
    assert np.allclose(G, -G.T, atol=1e-12 * np.abs(G).max())
    assert r[:, 2] @ G @ r[:, 1] == pytest.approx(2.0 * mass, rel=1e-9)  # x cross y is z
    assert np.diag(r[:, :3].T @ S @ r[:, :3]) == pytest.approx([0.0, mass, mass], rel=1e-9, abs=1e-9)
    # K_sigma1 less S on the turn is the clamp's reaction working through the radial field
    turn, dofs, xyz = r[:, 3], mesh.standard_dof_indices(), mesh.coordinates_array()
    radial = np.zeros(mesh.n_dof)
    radial[dofs[:, 1]], radial[dofs[:, 2]] = xyz[:, 1], xyz[:, 2]
    net = turn @ (system.centrifugal_stiffness @ turn) - turn @ S @ turn
    assert net == pytest.approx(radial @ centrifugal.reactions, abs=0.02 * (turn @ S @ turn))


@pytest.mark.parametrize("omega", [0.0, 100.0, 400.0])
def test_spinning_ring_splits_as_bryan_says(omega):
    computed, reference = rb.spinning_ring(omega)
    assert computed == pytest.approx(reference, rel=3e-3)
    assert reference[0] == pytest.approx(rb.bryan_frequencies(2, omega), rel=3e-3)
    if omega:
        assert np.all(computed[:, 0] < computed[:, 1])  # forward waves are the slower ones seen from the ring


def test_ring_whirl_is_that_of_its_waves():
    """A bending wave with n waves has whirl +-2n / (n^2 + 1); a free ring turns freely about its axis."""
    named, free, steady = rb.ring_model()
    modes = rotating_modes(named.mesh, free, 100.0, axis=(1, 0, 0), n_modes=6, static_bcs=steady, shift=150.0)
    assert modes.whirl[[1, 4]] == pytest.approx([0.8, -0.8], abs=2e-3)
    assert modes.angular_frequencies_rad_s[[0, 2, 3]] == pytest.approx([0.0, 100.0, 100.0], abs=1e-2)
    assert modes.stable
    with pytest.raises(SingularStiffnessError, match="shift"):
        gyroscopic_eigenpairs(np.diag([0.0, 1.0, 2.0]), np.eye(3), np.zeros((3, 3)), 1)


def test_beam_reference_gives_the_published_values():
    first = [rb.rotating_beam_parameters(s)[0] for s in (0, 1, 2, 12)]
    assert first == pytest.approx([3.5160, 3.6816, 4.1373, 13.1702], abs=1e-4)  # Wright et al. 1982
    # lag is flap less the spin squared
    assert rb.rotating_beam_parameters(6.0, "lag") ** 2 == pytest.approx(rb.rotating_beam_parameters(6.0) ** 2 - 36.0)
    # a dead load at the Euler load takes the frequency to zero
    assert rb.rotating_beam_parameters(tension=-np.pi ** 2 / 4.0 * (1.0 - 1e-9))[0] < 1e-2


@pytest.mark.parametrize("plane", ["flap", "lag"])
def test_rotating_strip_follows_the_rotating_beam(plane):
    computed, reference = rb.rotating_strip(6.0, plane)
    assert computed == pytest.approx(reference, rel=1e-3)


def test_tension_and_spin_add_up_on_the_strip():
    computed, reference = rb.rotating_strip(3.0, tension=5.0)
    assert computed == pytest.approx(reference, rel=1e-3)


def test_vibration_about_a_prestress_vanishes_at_the_buckling_load():
    named, bcs = _strip()
    push = LoadCase("push").add_line_load(named.nodes("right"), (-1000.0, 0.0, 0.0))
    factor = linear_buckling(named.mesh, bcs, push).load_factors[0]
    solve = StructuralGlobalSolver().solve
    rest = vibration_modes(named.mesh, bcs, 1).angular_frequencies_rad_s[0]
    near = vibration_modes(named.mesh, bcs, 1, prestress=solve(named.mesh, bcs, push.scaled(0.9999 * factor)))
    assert near.angular_frequencies_rad_s[0] < 0.02 * rest
    for past in (1.05, 30.0):  # also far past it, where the unstable mode is not the one nearest zero
        with pytest.raises(ValueError, match="buckling"):
            vibration_modes(named.mesh, bcs, 1, prestress=solve(named.mesh, bcs, push.scaled(past * factor)))
    with pytest.raises(ValueError, match="this mesh"):
        other, held = _strip(n=2)
        vibration_modes(named.mesh, bcs, 1, prestress=solve(other.mesh, held, LoadCase()))


def test_spinning_box_whirls_diverges_and_is_held_by_coriolis():
    first, second = rb.spinning_box([0.0], n=1)[0].angular_frequencies_rad_s[:2]
    diagram = rb.spinning_box([0.3 * first, 0.5 * (first + second), 1.3 * second], n=1)
    slow, between, fast = diagram
    expected = [rb.whirl_frequencies(first, second, w) for w in diagram.spin_rates]
    assert slow.angular_frequencies_rad_s[:2] == pytest.approx(expected[0].real, rel=2e-3)
    assert slow.whirl[0] > 0.3 and slow.whirl[1] < -0.3
    assert slow.stable and slow.negative_stiffness == 0
    assert not between.stable and between.negative_stiffness == 1 and between.angular_frequencies_rad_s[0] == 0.0
    assert between.growth_rates[0] == pytest.approx(abs(expected[1][0].imag), rel=0.05)
    assert fast.stable and fast.negative_stiffness == 2
    assert fast.angular_frequencies_rad_s[:2] == pytest.approx(expected[2].real, rel=0.03)


def test_dense_and_sparse_solves_agree(monkeypatch):
    named, bcs = _strip(n=3)
    axis = (0.3, 0.5, 0.8)
    dense = rotating_modes(named.mesh, bcs, 60.0, axis=axis, n_modes=4)
    shifted = rotating_modes(named.mesh, bcs, 60.0, axis=axis, n_modes=4, shift=1.0)
    monkeypatch.setattr(rotating, "DENSE_LIMIT", 10)
    sparse = rotating_modes(named.mesh, bcs, 60.0, axis=axis, n_modes=4)
    for other in (shifted, sparse):
        assert other.angular_frequencies_rad_s == pytest.approx(dense.angular_frequencies_rad_s, rel=1e-7)
        assert other.whirl == pytest.approx(dense.whirl, abs=1e-6)


def test_modes_satisfy_the_quadratic_problem_and_are_mass_normalised():
    rng = np.random.default_rng(1)
    A, B, C = (rng.standard_normal((8, 8)) for _ in range(3))
    K, M, G = A @ A.T + np.eye(8), B @ B.T + np.eye(8), C - C.T
    omega, growth, phi = gyroscopic_eigenpairs(K, M, G, 4)
    assert np.all(growth == 0.0)
    for w, p in zip(omega, phi.T):
        assert np.allclose(K @ p + 1j * w * (G @ p) - w ** 2 * (M @ p), 0.0, atol=1e-8)
        assert np.vdot(p, M @ p) == pytest.approx(1.0)
    assert negative_eigenvalues(np.diag([-1.0, 2.0, -3.0])) == 2


def test_without_spin_the_modes_are_those_at_rest():
    named, bcs = _strip()
    rest = vibration_modes(named.mesh, bcs, 3).angular_frequencies_rad_s
    diagram = campbell_diagram(named.mesh, bcs, [0.0, 50.0], axis=(0, 0, 1), n_modes=3)
    assert diagram[0].angular_frequencies_rad_s == pytest.approx(rest, rel=1e-9)
    assert diagram.frequencies_hz.shape == diagram.whirl.shape == diagram.growth_rates.shape == (2, 3)
    assert diagram.frequencies_hz[1, 0] > diagram.frequencies_hz[0, 0]
    real = rotating_modes(named.mesh, bcs, 50.0, axis=(0, 0, 1), n_modes=3, coriolis=False)
    assert np.all(real.modes.imag == 0.0) and np.all(np.abs(real.whirl) < 1e-9)


def test_an_offset_wall_turns_the_same_in_every_attitude():
    """Coriolis with a laminate offset, on curved elements as on flat ones."""
    from shell_fem.pre_processing.mesh_library.builders import _structured

    wall = WALL.with_offset(0.03)

    def frequencies(element, point, axis):
        named = _structured(4, 2, point, wall, FSDTModel(), element, ("root", "tip", "a", "b"), {})
        return rotating_modes(named.mesh, BoundaryConditions().clamp(named.nodes("root")), 80.0, axis=axis,
                              n_modes=4).angular_frequencies_rad_s

    flat = frequencies("quad8", lambda s, t: np.array([s, 0.3 * t, 0.0]), (0.0, 0.6, 0.8))
    curved = frequencies("quad8_curved", lambda s, t: np.array([s, 0.3 * t, 0.0]), (0.0, 0.6, 0.8))
    on_edge = frequencies("quad8_curved", lambda s, t: np.array([s, 0.0, 0.3 * t]), (0.0, -0.8, 0.6))
    assert on_edge == pytest.approx(curved, rel=1e-6)
    assert curved == pytest.approx(flat, rel=1e-3)


def test_solids_are_refused():
    from shell_fem import FEAMesh

    mesh = FEAMesh()
    solid_block(mesh, WALL, 0.1, 0.1, 1, 1)
    with pytest.raises(NotImplementedError, match="solid"):
        rotating_modes(mesh, BoundaryConditions(), 1.0)


def test_inputs_that_cannot_be_run_are_refused():
    named, bcs = _strip(n=2)
    with pytest.raises(ValueError, match="already gives it"):
        rotating_modes(named.mesh, bcs, 1.0, load_case=LoadCase().add_centrifugal(1.0))
    with pytest.raises(ValueError, match="at least one"):
        campbell_diagram(named.mesh, bcs, [])
    with pytest.raises(ValueError, match="coriolis"):
        rotating_modes(named.mesh, bcs, 1.0, coriolis=False, shift=1.0)
    with pytest.raises(ValueError, match="plane"):
        rb.rotating_beam_parameters(1.0, "edge")


# ---------------------------------------------------------------- about the deformed shape
@pytest.mark.parametrize("element, n", [("quad8_curved", 6), ("quad4", 24), ("tri6", 24), ("quad8", 24)])
def test_coned_strip_straightens_as_the_inextensible_beam_does(element, n):
    """30 degrees out of the plane of rotation, the tip moves 0.41 L: frequencies and deflection of the beam."""
    expected, tip = rb.coned_beam_parameters(8.0, 30.0)
    computed, moved = rb.coned_strip(8.0, element=element, n=n)
    assert computed == pytest.approx(expected, rel=2.5e-3)
    assert moved == pytest.approx(tip, rel=1e-3)
    assert tip == pytest.approx(-0.4061, abs=1e-4)
    linear, _ = rb.coned_strip(8.0, steady_state="linear")
    assert linear[0] < 0.8 * expected[0]


def test_coned_beam_reduces_to_the_flat_rotating_beam():
    for speed in (0.0, 4.0):
        expected = rb.rotating_beam_parameters(speed, "flap", count=2)
        assert rb.coned_beam_parameters(speed, 0.0)[0] == pytest.approx(expected, rel=1e-6)


def test_thin_plate_untwists_as_in_calculix():
    """A 5 mm plate at 45 degrees; CalculiX 2.21 NLGEOM on the same nodes (Example 46). It is 1.3% high at rest too."""
    diagram = rb.rotating_plate([4.0, 2.0, 2.0], 45.0, thickness=0.005, steady_state="nonlinear")
    computed = diagram.angular_frequencies_rad_s * rb.plate_time_scale(0.005)
    assert computed[0] == pytest.approx([4.792, 15.821, 22.535, 31.538, 39.341], rel=0.015)
    assert computed[1] == pytest.approx([3.915, 10.347, 22.543, 27.674, 32.966], rel=0.015)
    assert np.array_equal(diagram[1].frequencies_hz, diagram[2].frequencies_hz)
    assert diagram.spin_rates[0] == 2.0 * diagram.spin_rates[1]


@pytest.mark.parametrize("omega", [0.0, 400.0])
def test_a_free_ring_is_the_same_about_its_grown_shape(omega):
    named, free, steady = rb.ring_model()
    options = dict(axis=(1.0, 0.0, 0.0), n_modes=8, static_bcs=steady, shift=300.0)
    linear = rotating_modes(named.mesh, free, omega, **options)
    grown = rotating_modes(named.mesh, free, omega, steady_state="nonlinear", **options)
    assert grown.angular_frequencies_rad_s == pytest.approx(linear.angular_frequencies_rad_s, rel=2e-3, abs=0.5)
    assert grown.growth_rates == pytest.approx(0.0, abs=1e-9)
    assert grown.steady_displacements == pytest.approx(linear.steady_displacements, abs=1e-6)


@pytest.mark.parametrize("element", ["quad8_curved", "quad4", "tri6"])
@pytest.mark.parametrize("mass", ["consistent", "lumped"])
def test_matrices_turn_with_the_structure(element, mass):
    """A model turned as a rigid body has the matrices of one built in the turned position, laminate offset included."""
    offset = isotropic_laminate(70e9, 0.3, 0.02, density=2700.0).with_offset(0.03)
    named, bcs = _strip(element, 2, offset)
    Q = rotation_matrix(np.array([0.7, -1.1, 0.4]))
    axis, origin = np.array([0.0, 0.6, 0.8]), (0.0, 0.0, 0.0)
    model = rotating.DeformedRotatingSystem(named.mesh, bcs, axis, origin, mass=mass)
    model.state.u[:] = model.state.X @ Q.T - model.state.X
    model.state.R[:] = Q
    turned = model.system()
    there = rotating.DeformedRotatingSystem(named.mesh, bcs, Q.T @ axis, origin, mass=mass).system()
    n = named.mesh.n_dof // 3
    L = np.kron(np.eye(n), Q)
    for name in ("stiffness", "mass", "gyroscopic", "spin_softening"):
        expected = L @ getattr(there, name).toarray() @ L.T
        assert np.allclose(getattr(turned, name).toarray(), expected, atol=1e-7 * np.abs(expected).max()), name


def test_steady_loads_and_the_order_of_speeds():
    named, bcs = _strip()
    pull = LoadCase("pull").add_line_load(named.nodes("right"), (5.0e4, 0.0, 0.0))
    linear, moved = (campbell_diagram(named.mesh, bcs, [60.0, 0.0], axis=(0.0, 0.0, 1.0), n_modes=3, load_case=pull,
                                      steady_state=state) for state in ("linear", "nonlinear"))
    assert moved.angular_frequencies_rad_s == pytest.approx(linear.angular_frequencies_rad_s, rel=2e-3)
    for a, b in zip(linear, moved):
        assert b.steady_displacements == pytest.approx(a.steady_displacements, rel=1e-2, abs=1e-8)
    assert moved[0].steady_displacements.max() > moved[1].steady_displacements.max() > 0.0


def test_deformed_steady_state_says_what_it_cannot_do():
    named, bcs = _strip()
    with pytest.raises(ValueError, match="steady_state"):
        rotating_modes(named.mesh, bcs, 1.0, steady_state="exact")
    with pytest.raises(NotImplementedError, match="hygrothermal"):
        rotating_modes(named.mesh, bcs, 1.0, load_case=LoadCase().set_hygrothermal(HygrothermalState(10.0)),
                       steady_state="nonlinear")
    pushed = BoundaryConditions().clamp(named.nodes("left")).fix(named.nodes("right"), [DOF.UX], 1e-3)
    with pytest.raises(ValueError, match="homogeneous"):
        rotating_modes(named.mesh, pushed, 1.0, steady_state="nonlinear")
    model = rotating.DeformedRotatingSystem(named.mesh, bcs, (0.0, 0.7, 0.7), (0.0, 0.0, 0.0),
                                            newton=NewtonEquilibrium(max_iterations=1), min_increment=0.2)
    with pytest.raises(NonlinearConvergenceError, match="steady state"):
        model.advance(100.0)
