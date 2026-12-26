"""A temperature, moisture or eigenstrain of its own in each ply (``ThroughThicknessProfile``)."""

import numpy as np
import pytest
from laminate_constitutive_model import (
    CLPTModel,
    FSDTModel,
    HygrothermalState,
    Laminate,
    LayerwiseModel,
    MaximumStressCriterion,
    PlyProfile,
    RefinedZigZagModel,
    TemperatureDependentMaterial,
    ThroughThicknessProfile,
    ply_stress_strain,
    solve_strains,
)

from shell_fem import (
    DOF,
    AnalysisModel,
    BoundaryConditions,
    EquilibriumStressRecoverer,
    ExactStressRecoverer,
    FEAMesh,
    LinearBucklingRunner,
    LoadCase,
    StructuralGlobalSolver,
    apply_operating_temperature,
    outer_ply_stress_strain,
)
from shell_fem.processing.static import ply_failure_field
from shell_fem.simulation_runner.backends.base import UnsupportedFeatureError
from shell_fem.simulation_runner.backends.decks import element_temperature_field, equivalent_thermal_load

A = 0.1


def solve(laminate, state, kinematics=None, n=2):
    """A free square plate: held against rigid motion only."""
    mesh = FEAMesh.rectangular_plate(A, A, n, n, laminate, kinematics or FSDTModel())
    c0, c1, c2 = (mesh.closest_node(p) for p in ((0, 0), (A, 0), (0, A)))
    bcs = BoundaryConditions().fix([c0], [DOF.UX, DOF.UY, DOF.UZ]).fix([c1], [DOF.UY, DOF.UZ]).fix([c2], [DOF.UZ])
    return StructuralGlobalSolver().solve(mesh, bcs, LoadCase().set_hygrothermal(state))


def recover(result, state, recoverer=None, points=3):
    element = result.mesh.elements[0]
    u = result.element_displacements(element.element_id)
    return (recoverer or ExactStressRecoverer()).through_thickness_profile(element, u, state=state,
                                                                           points_per_ply=points)


def test_two_layers_of_one_metal_with_the_top_one_heated(aluminium):
    """By hand: kappa = 3 a T / (2 h), and stresses of E a T / (1 - nu) times -1/4, 1/2 | -1/2, 1/4."""
    lam = Laminate.from_angles(aluminium, [0, 0], 1e-3)
    T, alpha, E, nu = 40.0, 23.6e-6, 68.9e9, 0.33
    state = ThroughThicknessProfile.per_ply(temperature=[0.0, T])
    result = solve(lam, state)
    element = result.mesh.elements[0]
    _, kappa, _ = element.generalized_strains(result.element_displacements(element.element_id))
    assert np.allclose(kappa, [1.5 * alpha * T / lam.thickness] * 2 + [0.0], rtol=1e-6, atol=1e-9)
    stress = np.array([p.stress_global for p in recover(result, state, points=2)])
    expected = E * alpha * T / (1.0 - nu) * np.array([-0.25, 0.5, -0.5, 0.25])
    assert np.allclose(stress[:, 0], expected, rtol=1e-6)
    assert np.allclose(stress[:, 1], expected, rtol=1e-6)


@pytest.mark.parametrize("offset", [0.0, 0.6e-3])
def test_a_general_profile_matches_laminate_theory(cfrp, offset):
    """Curved temperatures, moisture and cure shrinkage on an unsymmetric laminate."""
    lam = Laminate.from_angles(cfrp, [0, 45, -30, 90], 0.25e-3, offset=offset)
    shrink = [-1e-4, -3e-3, -3e-3, 0.0, 0.0, 2e-4]
    state = ThroughThicknessProfile.per_ply(temperature=[-100.0, [-80.0, 5.0], [-60.0, 5.0, 10.0], 20.0],
                                            moisture=[0.0, 0.001, 0.002, [0.003, 0.001]],
                                            eigenstrain=[shrink, shrink, np.zeros(6), shrink])
    eps0, kappa = solve_strains(lam, state=state)
    points = recover(solve(lam, state), state)
    heights = np.array([p.z for p in points])
    reference = ply_stress_strain(lam, eps0, kappa, state=state)
    assert np.allclose(heights, reference.z)
    ours = np.array([p.stress_material for p in points])
    theirs = reference.stress_material
    assert np.abs(theirs).max() > 1e6
    assert np.allclose(ours, theirs, atol=1e-5 * np.abs(theirs).max())


@pytest.mark.parametrize("kinematics", [CLPTModel, FSDTModel, RefinedZigZagModel, LayerwiseModel])
def test_a_linear_state_written_ply_by_ply_changes_nothing(cfrp, kinematics):
    lam = Laminate.from_angles(cfrp, [0, 90, 45], 0.25e-3, offset=0.2e-3)
    linear = HygrothermalState(-50.0, 0.002, temperature_gradient=2e4, moisture_gradient=1.0)
    profile = ThroughThicknessProfile.from_state(linear, lam)
    a, b = (solve(lam, s, kinematics()) for s in (linear, profile))
    assert np.allclose(a.displacements, b.displacements, rtol=1e-8, atol=1e-10 * np.abs(a.displacements).max())
    for make in (lambda r: ExactStressRecoverer(), EquilibriumStressRecoverer):
        pa, pb = recover(a, linear, make(a)), recover(b, profile, make(b))
        sa, sb = (np.array([p.stress_material for p in ps]) for ps in (pa, pb))
        assert np.allclose(sa, sb, atol=1e-6 * np.abs(sa).max())


def test_outer_plies_and_ply_failure_read_each_plys_own_temperature(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 90, 0], 0.25e-3)
    state = ThroughThicknessProfile.per_ply(temperature=[-100.0, 0.0, [30.0, 10.0]])
    result = solve(lam, state)
    points = recover(result, state)
    outer = outer_ply_stress_strain(result)
    assert np.allclose(outer.stress_global[:2], [points[0].stress_global, points[-1].stress_global], rtol=1e-6)
    field = ply_failure_field(result, MaximumStressCriterion())
    for k, ply in enumerate(lam.plies):
        worst = max(MaximumStressCriterion().evaluate(p.material_stress_3d(), ply.material.strength).index
                    for p in points if p.ply_index == k)
        assert field.index[0, k] == pytest.approx(worst, rel=1e-5)


def test_a_layered_solid_takes_a_profile(cfrp):
    """The linear state ply by ply, and an eigenstrain equal to the thermal strain."""
    lam = Laminate.from_angles(cfrp, [30, -45], 1e-3)
    mesh = FEAMesh()
    corners = [(0, 0, 0), (0.01, 0, 0), (0.01, 0.01, 0), (0, 0.01, 0)]
    for i, (x, y, z) in enumerate(corners + [(x, y, lam.thickness) for x, y, _ in corners], start=1):
        mesh.add_node(i, (x, y, z))
    mesh.add_solid(1, list(range(1, 9)), lam, "hex8")
    solid = mesh.element(1)
    linear = HygrothermalState(-50.0, 0.002, temperature_gradient=2e4)
    profile = ThroughThicknessProfile.from_state(linear, lam)
    alpha = cfrp.hygrothermal.alpha_vector()
    warm = ThroughThicknessProfile.per_ply(temperature=[-50.0, 20.0])
    strain = ThroughThicknessProfile.per_ply(eigenstrain=[-50.0 * alpha, 20.0 * alpha])
    u = np.zeros(solid.n_dof)
    for one, two in ((linear, profile), (warm, strain)):
        F = solid.hygrothermal_load_vector(one)
        assert np.allclose(solid.hygrothermal_load_vector(two), F, atol=1e-9 * np.abs(F).max())
        for zeta in (-0.7, 0.4):
            s1, s2 = (solid.stress_at(u, 0.1, -0.2, zeta, s).stress_material for s in (one, two))
            assert np.allclose(s1, s2, atol=1e-9 * np.abs(s1).max())


def test_load_cases_combine_profiles():
    hot, cold = (ThroughThicknessProfile.per_ply(temperature=t) for t in ([0.0, 10.0], [4.0, 0.0]))
    dead = LoadCase("dead").add_pressure(5.0)
    a, b = LoadCase("a").set_hygrothermal(hot), LoadCase("b").set_hygrothermal(cold, [3])
    both = LoadCase.combine([(dead, 1.0), (a, 2.0), (b, 0.5)])
    assert both.state_for(1) == hot.scaled(2.0)
    assert [both.state_for(3).ply_polynomials(_Two, k)[0][0] for k in (0, 1)] == [2.0, 20.0]
    linear = LoadCase("c").set_hygrothermal(HygrothermalState(5.0))
    with pytest.raises(ValueError, match="from_state"):
        LoadCase.combine([(a, 1.0), (linear, 1.0)])


class _Two:
    n_plies = 2


def test_the_wrong_number_of_plies_is_refused(cfrp):
    with pytest.raises(ValueError, match="plies"):
        solve(Laminate.from_angles(cfrp, [0, 90, 0], 1e-3), ThroughThicknessProfile.per_ply(temperature=[1.0, 2.0]))


def test_solver_decks_refuse_a_profile(cfrp):
    mesh = FEAMesh.rectangular_plate(A, A, 1, 1, Laminate.from_angles(cfrp, [0, 90], 1e-3), CLPTModel())
    loads = LoadCase().set_hygrothermal(ThroughThicknessProfile.per_ply(temperature=[1.0, 2.0]))
    for write in (equivalent_thermal_load, element_temperature_field):
        with pytest.raises(UnsupportedFeatureError, match="per ply"):
            write(loads, mesh)
    loads.set_hygrothermal(ThroughThicknessProfile((PlyProfile(), PlyProfile())))
    assert equivalent_thermal_load(loads, mesh) == (0.0, None)
    assert element_temperature_field(loads, mesh) is None


def test_the_operating_temperature_is_the_mean_through_the_thickness(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 90], 1e-3)
    mesh = FEAMesh.rectangular_plate(A, A, 1, 1, lam, CLPTModel())
    loads = LoadCase().set_hygrothermal(ThroughThicknessProfile.per_ply(temperature=[[10.0, 7.0, 30.0], 40.0]))
    table = TemperatureDependentMaterial({0.0: cfrp, 100.0: cfrp})
    apply_operating_temperature(mesh, loads, {cfrp.name: table}, reference_temperature=0.0)
    assert "30" in mesh.elements[0].laminate.plies[0].material.name  # (10 + 30 / 3 + 40) / 2


def test_the_native_backend_takes_a_profile(cfrp):
    from shell_fem.simulation_runner.backends.native import NativePythonKernelAdapter

    lam = Laminate.from_angles(cfrp, [0, 90], 1e-3)
    state = ThroughThicknessProfile.per_ply(temperature=[0.0, 50.0])
    mesh = FEAMesh.rectangular_plate(A, A, 1, 1, lam, FSDTModel())
    bcs = BoundaryConditions().fix(mesh.node_ids, [DOF.UX, DOF.UY, DOF.UZ])
    loads = LoadCase().set_hygrothermal(state)
    result = NativePythonKernelAdapter().run(AnalysisModel(mesh, bcs, loads, monitor_elements=(1,)))
    assert not result.message
    u = StructuralGlobalSolver().solve(mesh, bcs, loads).element_displacements(1)
    direct = ExactStressRecoverer().ply_midplane_states(mesh.element(1), u, state=state)
    values = result.stress_profiles[1]["material_midply"].values
    assert np.abs(values).max() > 1e6
    assert np.allclose(values[:, :3], [p.stress_material for p in direct])


def test_heated_plate_buckling_reads_the_profile(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 90, 90, 0], 0.25e-3)
    linear = HygrothermalState(1.0)
    factors = []
    for state in (linear, ThroughThicknessProfile.from_state(linear, lam)):
        mesh = FEAMesh.rectangular_plate(A, A, 4, 4, lam, FSDTModel())
        edge = [n for n in mesh.node_ids if np.isin(mesh.node_coordinates(n)[:2], (0.0, A)).any()]
        bcs = BoundaryConditions().fix(edge, [DOF.UX, DOF.UY, DOF.UZ])
        run = LinearBucklingRunner(mesh, bcs, LoadCase().set_hygrothermal(state), n_modes=1)
        factors.append(run.execute().get_results().load_factors[0])
    assert factors[0] > 0.0 and factors[1] == pytest.approx(factors[0], rel=1e-8)
