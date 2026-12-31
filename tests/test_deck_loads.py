"""The decks carry the model's loads and supports, or refuse them (bug log SO-013 to SO-017)."""

import shutil
import warnings

import numpy as np
import pytest

from laminate_constitutive_model import FSDTModel, HygrothermalState, Laminate
from shell_fem import (
    AnalysisModel, BoundaryConditions, CalculiXDeckWriter, CalculiXKernelAdapter, DOF, LoadCase, NastranDeckWriter,
    NativePythonKernelAdapter, RectangularPlateBuilder, UnsupportedFeatureError, add_reference_node,
    distributing_link, rigid_link)

needs_ccx = pytest.mark.skipif(shutil.which("ccx") is None, reason="CalculiX (ccx) is not installed")


@pytest.fixture
def plate(cfrp):
    """A 1 m by 0.4 m cantilever, its supports and its tip nodes."""
    named = RectangularPlateBuilder(1.0, 0.4, 8, 4, element="quad8").build_named(
        Laminate.from_angles(cfrp, [0, 90, 90, 0], 2.5e-3), FSDTModel())
    return named.mesh, BoundaryConditions().clamp(named.nodes("left")), named.nodes("right")


def deck(mesh, bcs, loads, path, writer=CalculiXDeckWriter):
    return writer().write(AnalysisModel(mesh, bcs, loads, "deck"), path, "job").path.read_text(encoding="utf-8")


def both(mesh, bcs, loads, path):
    """Node translations from ccx and from the native solver."""
    model = AnalysisModel(mesh, bcs, loads, "deck")
    ccx, native = CalculiXKernelAdapter(work_dir=path).run(model), NativePythonKernelAdapter().run(model)
    assert ccx.ok, ccx.message
    return tuple(np.array([r.displacements[n][:3] for n in mesh.node_ids]) for r in (ccx, native))


def test_a_temperature_on_part_of_the_mesh_does_not_reach_the_rest(plate, tmp_path):
    mesh, bcs, _ = plate
    some = LoadCase().set_hygrothermal(HygrothermalState(50.0), element_ids=[1, 2])
    rest = LoadCase().set_hygrothermal(HygrothermalState(50.0)).set_hygrothermal(HygrothermalState(), [1, 2])
    damp = LoadCase().set_hygrothermal(HygrothermalState(0.0, 0.001), element_ids=[1, 2])
    for loads, heated in ((some, 2), (rest, mesh.n_elements - 2)):
        with pytest.raises(UnsupportedFeatureError, match="single uniform"):
            deck(mesh, bcs, loads, tmp_path)
        cards = [line.split() for line in deck(mesh, bcs, loads, tmp_path, NastranDeckWriter).splitlines()]
        assert ["TEMPD", "3", "0."] in cards
        assert sum(card[:1] == ["TEMPP1"] for card in cards) == heated
    with pytest.raises(UnsupportedFeatureError):
        deck(mesh, bcs, damp, tmp_path)
    with pytest.raises(UnsupportedFeatureError):
        deck(mesh, bcs, damp, tmp_path, NastranDeckWriter)
    assert "*TEMPERATURE" not in deck(mesh, bcs, LoadCase().set_hygrothermal(HygrothermalState()), tmp_path)


def test_a_negative_centrifugal_factor_is_refused(plate, tmp_path):
    mesh, bcs, _ = plate
    spin = LoadCase("spin").add_centrifugal(20.0, axis=(0.0, 0.0, 1.0))
    assert "CENTRIF, 600, " in deck(mesh, bcs, spin.scaled(1.5), tmp_path)
    with pytest.raises(UnsupportedFeatureError, match="negative factor"):
        deck(mesh, bcs, LoadCase.combine([(spin, -1.0)]), tmp_path)


def test_the_rotations_of_a_reference_node_have_their_own_deck_node(plate, tmp_path):
    mesh, bcs, tip = plate
    ref = add_reference_node(mesh, (1.2, 0.2, 0.0))
    distributing_link(mesh, bcs, ref, tip + mesh.nodes_on_line(0, 0.875))
    text = deck(mesh, bcs, LoadCase().add_nodal_load(ref, DOF.RY, -7.0), tmp_path)
    twin = ref + 1
    assert f"*NODE, NSET=NROT\n{twin}, 1.2, 0.2, 0\n" in text and f"*CLOAD\n{twin}, 2, -7\n" in text
    equations = text.split("*EQUATION\n")[1:]
    assert len(equations) == 6
    for equation in equations:
        count, *rows = equation.split("*")[0].strip().splitlines()
        assert max(len(row.split(",")) for row in rows) <= 12  # ccx reads 16 entries a line
        assert sum(len(row.split(",")) for row in rows) == 3 * int(count)


def test_a_link_to_the_rotations_of_shell_nodes_is_refused(plate, tmp_path):
    mesh, bcs, tip = plate
    ref = add_reference_node(mesh, (1.2, 0.2, 0.0))
    with pytest.raises(UnsupportedFeatureError, match="rotations of shell nodes"):
        deck(mesh, rigid_link(mesh, BoundaryConditions(), ref, tip), LoadCase(), tmp_path)
    deck(mesh, rigid_link(mesh, bcs, ref, tip, rotations=False), LoadCase(), tmp_path)


def test_a_moment_about_the_wall_normal_warns(plate, tmp_path):
    mesh, bcs, tip = plate
    with pytest.warns(UserWarning, match="100% of the nodal moments act about the wall normal"):
        deck(mesh, bcs, LoadCase().add_line_load(tip, (0, 0, 0, 0, 0, 50.0)), tmp_path)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        deck(mesh, bcs, LoadCase().add_line_load(tip, (0, 0, 0, 20.0, 50.0, 0)), tmp_path)


@pytest.mark.external
@needs_ccx
@pytest.mark.parametrize("dof, value", [(DOF.UY, 1.0e3), (DOF.UZ, 10.0), (DOF.RY, -10.0), (DOF.RZ, 1.0e3)])
def test_loads_on_a_reference_node_agree_with_the_native_solver(plate, tmp_path, dof, value):
    mesh, bcs, tip = plate
    ref = add_reference_node(mesh, (1.2, 0.2, 0.0))
    distributing_link(mesh, bcs, ref, tip + mesh.nodes_on_line(0, 0.875))
    ccx, native = both(mesh, bcs, LoadCase().add_nodal_load(ref, dof, value), tmp_path)
    assert np.abs(ccx - native).max() < 0.01 * np.abs(native).max()


@pytest.mark.external
@needs_ccx
def test_springs_agree_with_the_native_solver(plate, tmp_path):
    mesh, bcs, tip = plate
    loads = LoadCase().add_pressure(100.0)
    free, _ = both(mesh, bcs, loads, tmp_path / "free")
    bcs.add_spring(tip, [DOF.UZ], 1000)
    ccx, native = both(mesh, bcs, loads, tmp_path / "held")
    assert np.abs(ccx - native).max() < 0.01 * np.abs(native).max()
    assert np.abs(native).max() < 0.8 * np.abs(free).max()


@pytest.mark.external
@needs_ccx
def test_ccx_drops_a_moment_about_the_wall_normal(plate, tmp_path):
    """The known limit (SO-017): the native solver carries it as in-plane bending."""
    mesh, bcs, tip = plate
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ccx, native = both(mesh, bcs, LoadCase().add_line_load(tip, (0, 0, 0, 0, 0, 1.0e4)), tmp_path)
    assert np.abs(ccx).max() == 0.0 and np.abs(native[:, 1]).max() > 1.0e-6
