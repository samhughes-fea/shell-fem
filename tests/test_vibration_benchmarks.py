"""Free vibration: HRZ lumped mass and the Leissa / Navier / Sanders benchmarks.

Tolerances are the accuracy each element reaches on the given mesh; the convergence
tables and figures are in examples/38_free_vibration.
"""

import warnings

import numpy as np
import pytest

from shell_fem import BoundaryConditions, FSDTModel, RectangularPlateBuilder, vibration_modes
from shell_fem.processing.vibration import AssembleMassMatrix, hrz_lumped, lumped_mass_matrix
from shell_fem.verification.shell_benchmarks import isotropic_laminate
from shell_fem.verification.vibration_benchmarks import (
    LEISSA_CANTILEVER, cross_ply_plate, cylinder, cylinder_references, plate_cantilever, plate_clamped,
    plate_frequency, plate_simply_supported, sanders_cylinder_frequency, simply_supported_parameters,
)

PLATE = isotropic_laminate(70e9, 0.3, 0.005, density=2700.0)


def _plate(element, n=2):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return RectangularPlateBuilder(0.4, 0.3, n, n, element=element).build_named(PLATE, FSDTModel())


def _dense(matrix):
    return matrix.toarray() if hasattr(matrix, "toarray") else np.asarray(matrix)


@pytest.mark.parametrize("element", ["quad4", "tri3", "quad8", "tri6", "quad8_curved"])
def test_hrz_lumped_mass_is_diagonal_positive_and_keeps_the_mass(element):
    named = _plate(element)
    shell = named.mesh.elements[0]
    lumped = hrz_lumped(shell.local_mass_matrix(), shell.dofs_per_node)
    assert np.count_nonzero(lumped - np.diag(np.diag(lumped))) == 0
    assert np.all(np.diag(lumped)[:3] > 0.0)  # the corner node, also on quadratic elements
    M = _dense(AssembleMassMatrix(named.mesh).run())
    M_l = _dense(AssembleMassMatrix(named.mesh, matrix="lumped").run())
    ux = np.zeros(named.mesh.n_dof)
    ux[named.mesh.standard_dof_indices()[:, 0]] = 1.0
    mass = 0.4 * 0.3 * 0.005 * 2700.0
    assert ux @ M @ ux == pytest.approx(mass, rel=1e-10)
    assert ux @ M_l @ ux == pytest.approx(mass, rel=1e-10)
    assert np.all(np.diag(M_l)[named.mesh.standard_dof_indices()[:, :3].ravel()] > 0.0)


def test_lumped_mass_matrix_of_a_flat_element_has_no_coupling_between_nodes():
    shell = _plate("quad8").mesh.elements[0]
    M = lumped_mass_matrix(shell)
    d = shell.dofs_per_node
    for i in range(shell.N_NODES):
        for j in range(shell.N_NODES):
            if i != j:
                assert np.allclose(M[i * d:(i + 1) * d, j * d:(j + 1) * d], 0.0)


def test_vibration_modes_rejects_an_unknown_mass_matrix():
    named = _plate("quad4")
    bcs = BoundaryConditions().clamp(named.nodes("left"))
    with pytest.raises(ValueError, match="mass matrix"):
        vibration_modes(named.mesh, bcs, 2, mass="diagonal")


def test_simply_supported_parameters_are_pi_squared_times_m2_plus_n2():
    assert simply_supported_parameters() == pytest.approx(np.pi ** 2 * np.array([2, 5, 5, 8, 10, 10]))


def test_sanders_cylinder_tends_to_the_simply_supported_plate_as_the_radius_grows():
    R, L, t = 1.0e4, 0.5, 0.005
    n = round(np.pi * R / 0.5)  # circumferential half-wave 0.5 m: a 0.5 x 0.5 plate
    D = 70e9 * t ** 3 / (12.0 * (1.0 - 0.09))
    plate = np.pi ** 2 * (1.0 / L ** 2 + (n / (np.pi * R)) ** 2) * np.sqrt(D / (2700.0 * t))
    assert sanders_cylinder_frequency(1, n, R, L, t) == pytest.approx(plate, rel=1e-6)


def test_cylinder_references_ascend_and_start_at_the_n_equals_5_mode():
    ref = cylinder_references()
    assert np.all(np.diff(ref) >= 0.0)
    assert ref[0] == pytest.approx(sanders_cylinder_frequency(1, 5, 0.5, 1.0, 0.005))


def test_leissa_cantilever_constant_gives_the_plate_frequency():
    assert plate_frequency(LEISSA_CANTILEVER)[0] / (2 * np.pi) == pytest.approx(17.125, rel=1e-3)


@pytest.mark.parametrize("problem, tolerance", [
    (plate_simply_supported, 0.003), (plate_clamped, 0.03), (plate_cantilever, 0.009),
    (cross_ply_plate, 0.011), (cylinder, 0.003),
])
def test_quad8_matches_the_reference_frequencies_on_an_8_x_8_mesh(problem, tolerance):
    assert problem("quad8", 8).worst_error < tolerance


@pytest.mark.parametrize("element", ["tri6", "quad8_curved"])
def test_quadratic_elements_are_within_one_percent_of_leissa_on_the_clamped_plate_at_16(element):
    assert plate_clamped(element, 16).worst_error < 0.01


def test_lumped_mass_converges_from_below_on_the_kirchhoff_elements():
    consistent = plate_simply_supported("quad4_dkq", 8)
    lumped = plate_simply_supported("quad4_dkq", 8, mass="lumped")
    assert np.all(consistent.ratios > 1.0)
    assert np.all(lumped.ratios < 1.0)
    assert lumped.worst_error < consistent.worst_error


def test_kirchhoff_elements_run_with_clpt_by_default_on_the_cylinder():
    result = cylinder("quad4_dkq", 8)
    assert result.worst_error < 0.08
    assert result.values.shape == (6,)
