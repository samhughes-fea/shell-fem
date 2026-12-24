"""Hygrothermal loads in the finite elements: free warping, free expansion, restrained cooldown.

The expansion coefficients and resultants themselves are tested in laminate-constitutive-model.
"""

import numpy as np
import pytest

from shell_fem import (
    DOF,
    BoundaryConditions,
    ExactStressRecoverer,
    FEAMesh,
    FSDTModel,
    HygrothermalEngine,
    HygrothermalState,
    Laminate,
    LoadCase,
    StructuralGlobalSolver,
    integrate_abd,
)


def free_plate(laminate, n=4, a=0.1):
    mesh = FEAMesh.rectangular_plate(a, a, n, n, laminate, FSDTModel())
    c0, c1, c2 = mesh.closest_node((0, 0)), mesh.closest_node((a, 0)), mesh.closest_node((0, a))
    bcs = BoundaryConditions().fix([c0], [DOF.UX, DOF.UY, DOF.UZ]).fix([c1], [DOF.UY, DOF.UZ]).fix([c2], [DOF.UZ])
    return mesh, bcs


@pytest.mark.parametrize("stack", [[0, 90], [0, 45, -30, 90]])
def test_free_thermal_deformation_matches_laminate_theory(cfrp, stack):
    lam = Laminate.from_angles(cfrp, stack, 0.25e-3)
    state = HygrothermalState(-100.0, 0.002)
    mesh, bcs = free_plate(lam)
    result = StructuralGlobalSolver().solve(mesh, bcs, LoadCase().set_hygrothermal(state))
    expected = np.linalg.solve(integrate_abd(lam), HygrothermalEngine().resultant_vector(lam, state))
    recoverer = ExactStressRecoverer()
    for element in mesh.elements:
        u = result.element_displacements(element.element_id)
        eps0, kappa, gamma = element.generalized_strains(u, 0.3, -0.2)
        assert np.allclose(np.concatenate([eps0, kappa]), expected, rtol=1e-6, atol=1e-8 * np.abs(expected).max())
        assert np.allclose(gamma, 0.0, atol=1e-10)
        # Free expansion: mechanical stresses are self-equilibrated through the thickness.
        N, M = np.zeros(3), np.zeros(3)
        for zb, zt in lam.ply_bounds():
            mid, half = 0.5 * (zb + zt), 0.5 * (zt - zb)
            for g in (-1 / np.sqrt(3), 1 / np.sqrt(3)):
                z = mid + half * g
                sigma = recoverer.recover(element, u, z, state=state).stress_global
                N += sigma * half
                M += sigma * z * half
        scale = np.max(np.abs(lam.plies[0].Q_bar)) * 1e-3 * lam.thickness
        assert np.allclose(N, 0.0, atol=1e-6 * scale) and np.allclose(M, 0.0, atol=1e-6 * scale * lam.thickness)


def test_isotropic_free_expansion_is_stress_free(aluminium):
    lam = Laminate.from_angles(aluminium, [0, 0], 1e-3)
    state = HygrothermalState(150.0)
    mesh, bcs = free_plate(lam)
    result = StructuralGlobalSolver().solve(mesh, bcs, LoadCase().set_hygrothermal(state))
    element = mesh.elements[5]
    for point in ExactStressRecoverer().through_thickness_profile(element, result.element_displacements(element.element_id), state=state):
        assert np.allclose(point.stress_global, 0.0, atol=1e-3)
        assert np.allclose(point.strain_total, point.strain_hygrothermal, rtol=1e-8)


def test_fully_restrained_cooldown_stress(aluminium):
    lam = Laminate.from_angles(aluminium, [0], 1e-3)
    mesh = FEAMesh.rectangular_plate(0.1, 0.1, 2, 2, lam, FSDTModel())
    bcs = BoundaryConditions().fix(mesh.node_ids, [DOF.UX, DOF.UY, DOF.UZ])
    state = HygrothermalState(-50.0)
    result = StructuralGlobalSolver().solve(mesh, bcs, LoadCase().set_hygrothermal(state))
    point = ExactStressRecoverer().recover(mesh.elements[0], result.element_displacements(1), 0.0, state=state)
    E, nu, alpha = 68.9e9, 0.33, 23.6e-6
    expected = -E * alpha * (-50.0) / (1 - nu)
    assert np.allclose(point.stress_global[:2], expected, rtol=1e-9)


# ------------------------------------------------- free expansion of a curved shell (SO-002, #155)
ELLIPSE_A, ELLIPSE_B, ELLIPSE_L = 0.2, 0.1, 2.0


def heated_ellipse(element, n_around=16, n_span=4, alpha=23e-6):
    """A free straight elliptical tube (2 to 1), aluminium-like wall 8 mm, as in reference case R4."""
    from shell_fem.pre_processing.mesh_library.builders import _structured
    from shell_fem.verification.shell_benchmarks import isotropic_laminate

    lam = isotropic_laminate(70e9, 0.33, 0.008, alpha=alpha)

    def point(s, z):
        a = 2.0 * np.pi * s
        return np.array([ELLIPSE_A * np.cos(a), ELLIPSE_B * np.sin(a), ELLIPSE_L * z])

    return _structured(n_around, n_span, point, lam, FSDTModel(), element, ("", "", "root", "tip"), {},
                       periodic_u=True).mesh


CURVED = ["quad8_curved", "quad4_curved", "quad4_mitc4p", "tri3_mitc3p", "tri6", "quad9_mitc9"]


@pytest.mark.parametrize("element", CURVED)
def test_a_uniform_dilation_does_not_bend_or_shear_a_curved_element(element):
    """The director terms see only the rotation part of the displacement gradient."""
    mesh = heated_ellipse(element)
    eps = 1.15e-3
    for e in mesh.elements[:20]:
        d = e.dofs_per_node
        u = np.zeros(e.n_dof)
        for i in range(e.N_NODES):
            u[d * i : d * i + 3] = eps * e.coordinates[i]
        for xi, eta, _ in e.stiffness_rule():
            strains, shear = e.strain_state(u, xi, eta)
            assert np.allclose(strains[3:6], 0.0, atol=1e-12 * eps / ELLIPSE_B)
            assert np.allclose(shear[:2], 0.0, atol=1e-12 * eps)


@pytest.mark.parametrize("element", ["quad8_curved", "quad4_curved", "quad4_mitc4p", "tri3_mitc3p"])
def test_a_free_heated_elliptical_tube_grows_without_changing_shape(element):
    """SO-002: curved Quad8 grew 0.88 and 1.49 alpha dT along the two axes; now every node moves by alpha dT x."""
    alpha, dT = 23e-6, 50.0
    mesh = heated_ellipse(element, alpha=alpha)
    anchor = mesh.closest_node((ELLIPSE_A, 0.0, 0.0))
    bcs = BoundaryConditions().fix([anchor], [DOF.UX, DOF.UY, DOF.UZ, DOF.RX, DOF.RY, DOF.RZ])
    result = StructuralGlobalSolver().solve(mesh, bcs, LoadCase().set_hygrothermal(HygrothermalState(dT)))
    x0 = np.asarray(mesh.node_coordinates(anchor))
    scale = alpha * dT * ELLIPSE_A
    for node in mesh.node_ids:
        u = result.node_displacement(node)
        expected = alpha * dT * (np.asarray(mesh.node_coordinates(node)) - x0)
        assert np.allclose(u[:3], expected, atol=1e-4 * scale)
        assert np.allclose(u[3:6], 0.0, atol=1e-4 * alpha * dT)
    element_ = mesh.elements[3]
    for point in ExactStressRecoverer().through_thickness_profile(
            element_, result.element_displacements(element_.element_id), state=HygrothermalState(dT)):
        assert np.allclose(point.stress_global, 0.0, atol=1e-4 * 70e9 * alpha * dT)
