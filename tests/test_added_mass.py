"""Labelled strip-heave added mass on shells (Newman 1977 / Theodorsen 1935).

Default vibration is unchanged. The hook attaches only when a StripHeaveAddedMass
is passed; it takes the mass per area, or (deprecated) the plate formula's density and chord.
SectionAddedMass puts a flow solution's matrices on the heave and pitch of whole sections.
"""

import warnings

import numpy as np
import pytest

from conftest import simply_supported
from laminate_constitutive_model import FSDTModel, Laminate
from shell_fem import (
    BoundaryConditions, DOF, FEAMesh, RectangularPlateBuilder, SectionAddedMass, StripHeaveAddedMass, solid_block, vibration_modes)
from shell_fem.pre_processing import (
    STRIP_HEAVE_FORMULA, STRIP_HEAVE_SOURCE, element_added_mass_matrix, section_motion_rows,
    strip_heave_added_mass_per_length, strip_heave_areal_density)
from shell_fem.processing import AssembleAddedMassMatrix, add_section_added_mass
from shell_fem.processing.eigenpairs import solvers
from shell_fem.processing.static import scipy_sparse
from shell_fem.processing.vibration import AssembleMassMatrix, rigid_body_displacements
from shell_fem.verification.rotating_benchmarks import BOX_LENGTH, r8_box
from shell_fem.verification.section_reference_cases import BOX, RHO, BoxSection


def _dense(matrix):
    return matrix.toarray() if hasattr(matrix, "toarray") else np.asarray(matrix)


def test_strip_heave_formula_is_newman_theodorsen():
    rho, chord = 1025.0, 0.8
    ma = strip_heave_added_mass_per_length(rho, chord)
    assert ma == pytest.approx(rho * np.pi * (chord / 2.0) ** 2)
    assert strip_heave_areal_density(rho, chord) == pytest.approx(ma / chord)
    assert STRIP_HEAVE_FORMULA == "rho_fluid * pi * (chord/2)**2"
    assert "Newman" in STRIP_HEAVE_SOURCE and "Theodorsen" in STRIP_HEAVE_SOURCE
    labelled = StripHeaveAddedMass(rho_fluid=rho, chord=chord)
    assert labelled.model == "strip_heave"
    assert labelled.mass_per_length == pytest.approx(ma)
    assert labelled.areal_density == pytest.approx(rho * np.pi * chord / 4.0)
    with pytest.raises(ValueError, match="strip_heave"):
        StripHeaveAddedMass(rho, chord, model="panel_3d")
    with pytest.raises(ValueError, match="rho_fluid"):
        StripHeaveAddedMass(-1.0, chord)
    with pytest.raises(ValueError, match="chord"):
        strip_heave_added_mass_per_length(rho, -0.1)


def test_element_added_mass_of_a_unit_normal_is_the_strip_mass(aluminium):
    chord, span, h = 0.5, 1.2, 0.005
    mesh = FEAMesh.rectangular_plate(
        chord, span, 1, 1, Laminate.from_angles(aluminium, [0.0], h), FSDTModel()
    )
    element = mesh.elements[0]
    model = StripHeaveAddedMass(rho_fluid=1000.0, chord=chord)
    Ma = element_added_mass_matrix(element, model)
    assert np.allclose(Ma, Ma.T, atol=1e-12 * np.abs(Ma).max())
    u = np.zeros(element.n_dof)
    u[2::element.dofs_per_node] = 1.0
    expected = strip_heave_added_mass_per_length(1000.0, chord) * span
    assert float(u @ Ma @ u) == pytest.approx(expected, rel=1e-10)
    in_plane = np.zeros(element.n_dof)
    in_plane[0::element.dofs_per_node] = 1.0
    assert abs(float(in_plane @ Ma @ in_plane)) < 1e-12 * expected


def test_default_vibration_is_unchanged_and_labelled_mass_lowers_heave(aluminium):
    a, h = 0.2, 0.002
    mesh = FEAMesh.rectangular_plate(a, a, 4, 4, Laminate.from_angles(aluminium, [0.0], h), FSDTModel())
    bcs = simply_supported(mesh, a, a)
    air = vibration_modes(mesh, bcs, n_modes=2)
    also = vibration_modes(mesh, bcs, n_modes=2, added_mass=None)
    assert np.array_equal(air.angular_frequencies_rad_s, also.angular_frequencies_rad_s)
    wet = vibration_modes(mesh, bcs, n_modes=2, added_mass=StripHeaveAddedMass(1000.0, a))
    assert np.all(wet.angular_frequencies_rad_s <= air.angular_frequencies_rad_s + 1e-12)
    assert np.any(wet.angular_frequencies_rad_s < air.angular_frequencies_rad_s)


def test_added_mass_skips_layered_solids(aluminium):
    L, b, h = 0.04, 0.01, 0.008
    lam = Laminate.from_angles(aluminium, [0.0], h)
    named = solid_block(FEAMesh(), lam, L, b, 1, 1, element="hex8", layers="laminate")
    Ma = _dense(AssembleAddedMassMatrix(named.mesh, StripHeaveAddedMass(1000.0, b)).run())
    assert Ma.shape == (named.mesh.n_dof, named.mesh.n_dof)
    assert np.allclose(Ma, 0.0)
    M = _dense(AssembleMassMatrix(named.mesh).run())
    assert float(np.linalg.norm(M)) > 0.0


def test_given_areal_density_matches_the_deprecated_plate_input(aluminium):
    """Both inputs give the same element matrix to the last bit; only the old one warns."""
    chord, h = 0.5, 0.005
    element = FEAMesh.rectangular_plate(
        chord, 1.2, 1, 1, Laminate.from_angles(aluminium, [0.0], h), FSDTModel()).elements[0]
    with pytest.warns(DeprecationWarning, match="removed in 0.4.0"):
        old = StripHeaveAddedMass(rho_fluid=1025.0, chord=chord)
    with warnings.catch_warnings():
        warnings.simplefilter("error", DeprecationWarning)
        new = StripHeaveAddedMass(areal_density=1025.0 * np.pi * (chord / 2.0) ** 2 / chord)
        given = element_added_mass_matrix(element, new)
    assert np.abs(given).max() > 0.0
    assert np.array_equal(given, element_added_mass_matrix(element, old))
    assert new.mass_per_length is None


@pytest.mark.parametrize("given, match", [
    ({}, "needs areal_density"),
    ({"areal_density": 1.0, "rho_fluid": 1000.0, "chord": 0.2}, "not both"),
    ({"rho_fluid": 1000.0}, "go together"),
    ({"areal_density": -1.0}, "finite and >= 0"),
])
def test_mixed_or_missing_coefficients_are_refused(given, match):
    with pytest.raises(ValueError, match=match):
        StripHeaveAddedMass(**given)


def test_strip_in_water_bends_as_a_beam_and_twists_with_the_uniform_density(aluminium):
    """A slender strip's bending frequencies all fall by sqrt(m / (m + m_a)); so does its twist."""
    length, chord, h = 1.0, 0.1, 0.004
    named = RectangularPlateBuilder(length, chord, 10, 2, element="quad8").build_named(
        Laminate.from_angles(aluminium, [0.0], h), FSDTModel())
    bcs = BoundaryConditions().fix(named.mesh.node_ids, [DOF.UX, DOF.UY, DOF.RZ]).clamp(named.nodes("left"))
    plate = named.mesh.elements[0].laminate.areal_density()
    water = 1000.0 * np.pi * chord / 4.0
    dry = vibration_modes(named.mesh, bcs, n_modes=4)
    wet = vibration_modes(named.mesh, bcs, n_modes=4, added_mass=StripHeaveAddedMass(areal_density=water))
    assert wet.frequencies_hz / dry.frequencies_hz == pytest.approx(np.sqrt(plate / (plate + water)), rel=1e-3)


def test_both_skins_of_a_closed_box_carry_the_added_mass():
    """Rigid flap of a box meets the density on both skins, and rigid edge motion on both side walls."""
    blade, _ = r8_box("quad8", 2)
    mesh, density = blade.mesh, 50.0
    Ma = AssembleAddedMassMatrix(mesh, StripHeaveAddedMass(areal_density=density)).run()
    dofs = mesh.standard_dof_indices()
    for axis, wall in ((1, BOX["width"]), (0, BOX["height"])):
        u = np.zeros(mesh.n_dof)
        u[dofs[:, axis]] = 1.0
        assert float(u @ (Ma @ u)) == pytest.approx(2.0 * density * wall * BOX_LENGTH, rel=1e-9)


# ---------------------------------------------------------------- on whole sections
def _box_sections(heave, pitch=None, edgewise=None, n=9, offset=(0.0, 0.0), turn=0.0):
    """Points along the box's span, off its axis by ``offset``, with the chord turned by ``turn`` from x."""
    z = np.linspace(0.1, BOX_LENGTH - 0.1, n)
    points = np.column_stack([np.full(n, offset[0]), np.full(n, offset[1]), z])
    return SectionAddedMass(points, (-np.sin(turn), np.cos(turn), 0.0), heave, pitch, edgewise)


@pytest.mark.parametrize("element", ["quad4", "quad8", "quad8_curved", "tri3", "tri6"])
def test_a_rigid_motion_of_a_closed_section_is_read_exactly(element):
    """Any walls, element or chord line: w and v are the motion of the mid-chord point, q the rotation."""
    mesh = r8_box(element, 2)[0].mesh
    offset, turn = (0.03, -0.02), 0.3
    heave, pitch, edge = section_motion_rows(mesh, _box_sections(np.eye(9), offset=offset, turn=turn))
    rigid = rigid_body_displacements(mesh)
    moves, spin = np.array([0.2, 0.7, 0.4]), 0.01
    u = rigid[:, :3] @ moves + rigid[:, 5] * spin        # spin about z, through the origin
    normal = np.array([-np.sin(turn), np.cos(turn)])
    at_point = moves[:2] + spin * np.array([-offset[1], offset[0]])
    assert heave @ u == pytest.approx(np.full(9, at_point @ normal), rel=1e-9)
    assert pitch @ u == pytest.approx(np.full(9, spin), rel=1e-9)
    assert edge @ u == pytest.approx(np.full(9, at_point @ [np.cos(turn), np.sin(turn)]), rel=1e-9)


def test_a_closed_section_carries_the_water_once_and_none_edgewise():
    """The matrices act once on the box in heave and pitch; its side walls add nothing along the chord."""
    mesh = r8_box("quad8", 2)[0].mesh
    heave, pitch = np.diag(np.arange(1.0, 10.0)), 0.01 * np.eye(9)
    base = scipy_sparse.csr_matrix((mesh.n_dof, mesh.n_dof))
    water = add_section_added_mass(mesh, base, _box_sections(heave, pitch))
    energy = np.einsum("ij,ij->j", rigid_body_displacements(mesh), water @ rigid_body_displacements(mesh))
    assert energy[1] == pytest.approx(heave.sum(), rel=1e-9)
    assert energy[5] == pytest.approx(pitch.sum(), rel=1e-9)
    assert abs(energy[0]) + abs(energy[2]) < 1e-12 * heave.sum()


def test_the_edgewise_input_adds_its_mass_along_the_chord_only():
    """A tapering value is integrated along the span; heave and spanwise motion do not feel it, and it is off by default."""
    mesh = r8_box("quad8", 2)[0].mesh
    base = scipy_sparse.csr_matrix((mesh.n_dof, mesh.n_dof))
    per_metre = np.linspace(40.0, 10.0, 9)
    rigid = rigid_body_displacements(mesh)

    def energy(edgewise):
        water = add_section_added_mass(mesh, base, _box_sections(np.eye(9), edgewise=edgewise))
        return np.einsum("ij,ij->j", rigid, water @ rigid)

    without, given = energy(None), energy(per_metre)
    assert given[0] - without[0] == pytest.approx(25.0 * (BOX_LENGTH - 0.2), rel=1e-9)
    assert abs(without[0]) < 1e-12
    assert given[1:3] == pytest.approx(without[1:3], abs=1e-9)
    assert energy(25.0)[0] == pytest.approx(given[0], rel=1e-9)


def test_the_edge_mode_of_a_closed_box_falls_as_a_beams_does():
    """An even edgewise value lowers the edge frequency by sqrt(m / (m + m_e)) and leaves flap alone."""
    blade, bcs = r8_box("quad8", 2)
    m = RHO * BoxSection(BOX["width"], BOX["height"], BOX["thickness"]).area
    z = 0.5 * BOX_LENGTH * (1.0 - np.cos(np.pi * (np.arange(24) + 0.5) / 24))
    points = np.column_stack([np.zeros((24, 2)), z])
    found = [vibration_modes(blade.mesh, bcs, 2, added_mass=SectionAddedMass(
        points, (0.0, 1.0, 0.0), np.zeros((24, 24)), edgewise_kg_m=edgewise)).frequencies_hz for edgewise in (None, m)]
    assert found[0] == pytest.approx(vibration_modes(blade.mesh, bcs, 2).frequencies_hz, rel=1e-9)
    assert found[1][0] == pytest.approx(found[0][0], rel=1e-6)                       # flap
    assert found[1][1] == pytest.approx(found[0][1] / np.sqrt(2.0), rel=5e-3)        # edge


def test_normals_may_follow_a_twist_past_a_right_angle():
    """Only neighbours are compared, so a normal far along the blade may oppose the first (PR-003)."""
    turn = np.linspace(0.0, 2.5, 6)
    normal = np.column_stack([np.cos(turn), np.sin(turn), 0.0 * turn])
    points = np.column_stack([np.zeros((6, 2)), np.arange(6.0)])
    assert SectionAddedMass(points, normal, np.eye(6)).normal == pytest.approx(normal)


def test_strip_theory_as_matrices_matches_the_strip_model_and_leaves_the_edge_mode(aluminium):
    """Diagonal matrices of the strip coefficient bend a slender strip as StripHeaveAddedMass does; dense and sparse agree."""
    length, chord, h, n = 1.0, 0.1, 0.004, 40
    named = RectangularPlateBuilder(length, chord, 10, 2, element="quad8").build_named(
        Laminate.from_angles(aluminium, [0.0], h), FSDTModel())
    bcs = BoundaryConditions().fix(named.mesh.node_ids, [DOF.UX, DOF.UY, DOF.RZ]).clamp(named.nodes("left"))
    water = 1000.0 * np.pi * chord ** 2 / 4.0
    x = (np.arange(n) + 0.5) * length / n
    points = np.column_stack([x, np.full(n, chord / 2.0), np.zeros(n)])
    model = SectionAddedMass(points, (0.0, 0.0, 1.0), np.eye(n) * water * length / n,
                             np.eye(n) * water * chord ** 2 / 12.0 * length / n)
    strip = vibration_modes(named.mesh, bcs, n_modes=4, added_mass=StripHeaveAddedMass(areal_density=water / chord))
    whole = vibration_modes(named.mesh, bcs, n_modes=4, added_mass=model)
    assert whole.frequencies_hz == pytest.approx(strip.frequencies_hz, rel=5e-3)
    assert whole.generalised_mass == pytest.approx(np.ones(4), rel=1e-9)


def test_the_sparse_and_the_dense_solve_agree_with_section_added_mass(monkeypatch):
    blade, bcs = r8_box("quad4", 1)
    model = _box_sections(200.0 * np.eye(9), 2.0 * np.eye(9))
    found = []
    for limit in (0, 10 ** 6):
        monkeypatch.setattr(solvers, "DENSE_LIMIT", limit)
        found.append(vibration_modes(blade.mesh, bcs, n_modes=4, added_mass=model).frequencies_hz)
    assert found[0] == pytest.approx(found[1], rel=1e-8)
    air = vibration_modes(blade.mesh, bcs, n_modes=4).frequencies_hz
    assert np.any(found[0] < 0.9 * air)


@pytest.mark.parametrize("change, match", [
    ({"midchord": np.zeros((2, 3))}, "advance along the span"),
    ({"midchord": np.zeros(3)}, "two finite points"),
    ({"normal": (0.0, 0.0, 2.0)}, "along the span"),
    ({"normal": (0.0, 1.0)}, "one direction"),
    ({"normal": [(0.0, 1.0, 0.0), (0.0, -1.0, 0.0)]}, "opposite sides"),
    ({"heave_kg": np.eye(3)}, "one row and column"),
    ({"heave_kg": np.array([[1.0, 0.5], [0.0, 1.0]])}, "symmetric"),
    ({"pitch_kg_m2": -np.eye(2)}, "negative kinetic energy"),
    ({"edgewise_kg_m": -1.0}, "edgewise_kg_m must be finite"),
    ({"edgewise_kg_m": np.ones(3)}, "one per midchord point"),
])
def test_unusable_section_added_mass_is_refused(change, match):
    good = {"midchord": np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]]), "normal": (0.0, 1.0, 0.0), "heave_kg": np.eye(2)}
    SectionAddedMass(**good)
    with pytest.raises(ValueError, match=match):
        SectionAddedMass(**{**good, **change})


def test_a_point_off_the_mesh_is_refused():
    mesh = r8_box("quad4", 1)[0].mesh
    model = SectionAddedMass([[0.0, 0.0, 1.0], [0.0, 0.0, BOX_LENGTH + 1.0]], (0.0, 1.0, 0.0), np.eye(2))
    with pytest.raises(ValueError, match="no shell crosses the section at midchord point 1"):
        section_motion_rows(mesh, model)
