"""Geometric imperfections seeded from linear buckling modes (``ModalImperfection``)."""

import numpy as np
import pytest

from laminate_constitutive_model import FSDTModel
from shell_fem import (
    DOF, BoundaryConditions, GeometricNonlinearRunner, LinearBucklingRunner, LoadCase, ModalImperfection)
from shell_fem.pre_processing.mesh_library.builders import CylindricalPanelBuilder, RectangularPlateBuilder
from shell_fem.processing.nonlinear import perturbed_mesh
from shell_fem.processing.nonlinear.rotations import rotation_matrix
from shell_fem.verification.nonlinear_benchmarks import _edge_weights
from shell_fem.verification.shell_benchmarks import isotropic_laminate

A, H, E = 1.0, 0.01, 70.0e9


def _compressed_plate(element, n):
    """Simply supported square plate under uniform uniaxial compression N_x = 1 per unit length."""
    named = RectangularPlateBuilder(A, A, n, n, element=element).build_named(isotropic_laminate(E, 0.3, H),
                                                                             FSDTModel())
    mesh = named.mesh
    bcs = BoundaryConditions()
    for axis in (0, 1):
        for x in (0.0, A):
            bcs.fix(mesh.nodes_on_line(axis, x), [DOF.UZ])
    bcs.fix([mesh.closest_node((0.0, 0.0))], [DOF.UX, DOF.UY])
    bcs.fix([mesh.closest_node((A, 0.0))], [DOF.UY])
    load = LoadCase("compression")
    for x, sign in ((0.0, 1.0), (A, -1.0)):
        for node, share in _edge_weights(named, mesh.nodes_on_line(0, x), 1).items():
            load.add_nodal_load(node, DOF.UX, sign * share * A)
    return mesh, bcs, load


@pytest.fixture(scope="module")
def plate():
    mesh, bcs, load = _compressed_plate("quad8_curved", 8)
    buckling = LinearBucklingRunner(mesh, bcs, load, n_modes=3).execute().get_results()
    return mesh, bcs, load, buckling


@pytest.mark.parametrize("element, n", [("quad8_curved", 8), ("quad4", 12)])
def test_first_mode_imperfection_amplifies_as_one_over_one_minus_load_ratio(element, n):
    """w / w0 = 1 / (1 - P / Pcr) for a first-mode imperfection (small, so membrane stretching stays out)."""
    mesh, bcs, load = _compressed_plate(element, n)
    buckling = LinearBucklingRunner(mesh, bcs, load).execute().get_results()
    P_cr = buckling.critical_load_factor
    D = E * H**3 / (12.0 * (1.0 - 0.3**2))
    assert P_cr == pytest.approx(4.0 * np.pi**2 * D / A**2, rel=0.02)
    imperfection = ModalImperfection(buckling.modes[:1], amplitude=0.01)
    ratios = [0.2, 0.4, 0.6, 0.8]
    results = GeometricNonlinearRunner(mesh, bcs, load.scaled(P_cr), load_factors=ratios,
                                       imperfection=imperfection).execute().get_results()
    centre = mesh.closest_node((0.5 * A, 0.5 * A))
    w0 = results.imperfection.offsets[mesh.node_ids.index(centre), 2]
    assert abs(w0) == pytest.approx(0.01 * H, rel=1e-9)
    for ratio in ratios:
        w = w0 + results.at(ratio).displacements[mesh.dof_index(centre, DOF.UZ)]
        assert w / w0 == pytest.approx(1.0 / (1.0 - ratio), rel=0.02)


def test_imperfection_is_scaled_to_a_fraction_of_the_thickness(plate):
    mesh, _, _, buckling = plate
    record = ModalImperfection(buckling.modes[:2], amplitude=0.5, weights=[1.0, -0.4]).run(mesh)
    size = np.linalg.norm(record.offsets, axis=1)
    assert size.max() == pytest.approx(0.5 * H, rel=1e-12)
    assert record.thickness == H and record.peak == pytest.approx(0.5 * H)
    assert record.modes == (1, 2) and record.weights == (1.0, -0.4)
    assert record.load_factors == pytest.approx(tuple(m.load_factor for m in buckling.modes[:2]))
    expected = 1.0 * buckling.modes[0].displacement_array() - 0.4 * buckling.modes[1].displacement_array()
    assert np.allclose(record.offsets, record.scale * expected[:, :3], atol=1e-15)
    explicit = ModalImperfection(buckling.modes[:1], amplitude=0.5, thickness=2.0).run(mesh)
    assert np.linalg.norm(explicit.offsets, axis=1).max() == pytest.approx(1.0)


def test_seeded_weights_are_reproducible_and_listed(plate):
    mesh, _, _, buckling = plate
    first = ModalImperfection(buckling.modes, amplitude=0.1, seed=42).run(mesh)
    again = ModalImperfection(buckling.modes, amplitude=0.1, seed=42).run(mesh)
    other = ModalImperfection(buckling.modes, amplitude=0.1, seed=7).run(mesh)
    assert first.weights == again.weights and np.array_equal(first.offsets, again.offsets)
    assert first.weights != other.weights
    summary = first.summary()
    assert summary["seed"] == 42 and summary["modes"] == [1, 2, 3] and len(summary["weights"]) == 3


def test_perturbed_mesh_is_rebuilt_and_the_original_kept(plate):
    mesh, bcs, load, buckling = plate
    before = mesh.coordinates_array().copy()
    perturbed, record = ModalImperfection(buckling.modes[:1], amplitude=1.0).apply(mesh)
    assert np.array_equal(mesh.coordinates_array(), before)
    assert np.allclose(perturbed.coordinates_array(), before + record.offsets, atol=1e-15)
    assert perturbed.node_ids == mesh.node_ids and perturbed.element_ids == mesh.element_ids
    for old, new in zip(mesh.elements, perturbed.elements):
        assert type(new) is type(old) and new.laminate is old.laminate
        moved = np.array([perturbed.node_coordinates(n) for n in new.node_ids])
        assert np.allclose(new.coordinates, moved)
    results = GeometricNonlinearRunner(mesh, bcs, load.scaled(0.1 * buckling.critical_load_factor), n_steps=1,
                                       imperfection=ModalImperfection(buckling.modes[:1], amplitude=1.0)
                                       ).execute().get_results()
    assert results.mesh is not mesh and results.imperfection is not None
    assert results.diagnostics["imperfection_peak"] == pytest.approx(H)


def test_nodal_directors_turn_with_the_mode_rotations():
    lam = isotropic_laminate(1.0e3, 0.3, 0.05)
    mesh = CylindricalPanelBuilder(2.0, 1.0, 2, 2, 0.0, 40.0, element="quad4_curved").build(lam, FSDTModel())
    rotations = np.zeros((mesh.n_nodes, 3))
    rotations[:, 0] = 0.01
    moved = perturbed_mesh(mesh, np.zeros((mesh.n_nodes, 3)), rotations)
    for old, new in zip(mesh.elements, moved.elements):
        d_old, d_new = old._given_directors, new._given_directors
        assert d_old is not None and d_new is not None
        assert np.allclose(d_new, d_old @ rotation_matrix([0.01, 0.0, 0.0]).T, atol=1e-14)


def test_bad_inputs_raise(plate):
    mesh, _, _, buckling = plate
    with pytest.raises(ValueError, match="at least one"):
        ModalImperfection([])
    with pytest.raises(ValueError, match="weights for"):
        ModalImperfection(buckling.modes[:2], weights=[1.0])
    with pytest.raises(ValueError, match="all be zero"):
        ModalImperfection(buckling.modes[:1], weights=[0.0])
    with pytest.raises(ValueError, match="negative"):
        ModalImperfection(buckling.modes[:1], amplitude=-0.1)
    other, _, _ = _compressed_plate("quad4", 3)
    with pytest.raises(ValueError, match="does not belong"):
        ModalImperfection(buckling.modes[:1]).run(other)
    with pytest.raises(ValueError, match="offsets must be"):
        perturbed_mesh(mesh, np.zeros((2, 3)))
