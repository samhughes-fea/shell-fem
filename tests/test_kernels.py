import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from _kernel_labels import by_label

from conftest import simply_supported
from shell_fem import (
    DOF,
    AnalysisModel,
    CalculiXDeckWriter,
    CalculiXKernelAdapter,
    CalculiXResultReader,
    FEAMesh,
    FSDTModel,
    HygrothermalState,
    KernelStatus,
    Laminate,
    LoadCase,
    NastranDeckWriter,
    NastranF06Reader,
    NastranFieldFormatter,
    NastranKernelAdapter,
    NativePythonKernelAdapter,
    ProcessRunner,
    StressDistributionVerifier,
    UnsupportedFeatureError,
    create_kernel,
)

A = 0.2


@pytest.fixture
def model(cfrp):
    lam = Laminate.from_angles(cfrp, [0, 45, -45, 90], 0.5e-3)
    mesh = FEAMesh.rectangular_plate(A, A, 6, 6, lam, FSDTModel())
    bcs = simply_supported(mesh, A, A, hard=False)
    loads = LoadCase().add_pressure(1.0e3).set_hygrothermal(HygrothermalState(-30.0, 0.001))
    loads.add_nodal_load(mesh.closest_node((A / 2, A / 2)), DOF.UZ, 5.0)
    return AnalysisModel(mesh, bcs, loads, "unit_model", monitor_elements=(15, 22))


# ----------------------------------------------------------------- Nastran
@pytest.mark.parametrize("value", [1.81e11, 0.28, -100.0, 2.25e-05, 1e-3, 123456789.0, -1.2345678e-7, 7.17e9, 3.0, -0.5])
def test_nastran_real_fields_fit_and_round_trip(value):
    text = NastranFieldFormatter.real(value)
    assert len(text) <= 8
    assert NastranFieldFormatter.parse_real(text) == pytest.approx(value, rel=5e-4)
    assert "." in text


def test_nastran_field_types():
    assert NastranFieldFormatter.field(12) == "12      "
    assert NastranFieldFormatter.field(None) == " " * 8
    assert NastranFieldFormatter.real(0.0) == "0."
    with pytest.raises(ValueError):
        NastranFieldFormatter.field("TOO-LONG-FIELD")
    lines = NastranFieldFormatter.card("SPC1", [1, 123] + list(range(1, 12)))
    assert len(lines) == 2 and lines[1].startswith("+       ")


def test_nastran_deck_structure(model, tmp_path):
    deck = NastranDeckWriter().write(model, tmp_path, "job")
    text = deck.path.read_text(encoding="utf-8").splitlines()
    bulk = text[text.index("BEGIN BULK") + 1 :]
    assert all(len(line) <= 72 for line in bulk if not line.startswith("$"))
    assert sum(line.startswith("GRID") for line in bulk) == model.mesh.n_nodes
    assert sum(line.startswith("CQUAD4") for line in bulk) == model.mesh.n_elements
    assert sum(line.startswith("PCOMP") for line in bulk) == 1
    assert sum(line.startswith("MAT8") for line in bulk) == 1
    assert sum(line.startswith("PLOAD2") for line in bulk) == model.mesh.n_elements
    assert any(line.startswith("TEMPD") for line in bulk)
    assert "TEMPERATURE(LOAD) = 3" in "\n".join(text)
    pcomp = bulk.index(next(line for line in bulk if line.startswith("PCOMP")))
    ply_lines = bulk[pcomp + 1 : pcomp + 3]
    angles = [NastranFieldFormatter.parse_real(line[8 * k : 8 * k + 8]) for line in ply_lines for k in (3, 7)]
    assert angles == [0.0, 45.0, -45.0, 90.0]
    cquad = next(line for line in bulk if line.startswith("CQUAD4"))
    assert cquad[56:64].strip() == "0"  # MCID 0: basic x axis projected onto each element


def test_nastran_equivalent_moisture_expansion(model, cfrp, tmp_path):
    text = NastranDeckWriter().write(model, tmp_path, "job").path.read_text(encoding="utf-8").splitlines()
    mat8 = text.index(next(line for line in text if line.startswith("MAT8")))
    a1 = NastranFieldFormatter.parse_real(text[mat8 + 1][8:16])
    a2 = NastranFieldFormatter.parse_real(text[mat8 + 1][16:24])
    h = cfrp.hygrothermal
    assert a1 == pytest.approx(h.alpha1 + h.beta1 * 0.001 / -30.0, rel=1e-3, abs=1e-12)
    assert a2 == pytest.approx(h.alpha2 + h.beta2 * 0.001 / -30.0, rel=1e-3)


F06_FIXTURE = """1    UNIT_MODEL                                                         OCTOBER  21, 2026  MSC Nastran  2/21/26   PAGE     9
                                                                                                            SUBCASE 1
0                                             D I S P L A C E M E N T   V E C T O R

      POINT ID.   TYPE          T1             T2             T3             R1             R2             R3
             1      G      0.0            0.0            0.0            0.0            1.234500E-03   0.0
             2      G      1.000000E-06  -2.000000E-06   3.500000E-04   1.000000E-03  -2.000000E-03   0.0
1    UNIT_MODEL                                                         OCTOBER  21, 2026  MSC Nastran  2/21/26   PAGE    10
0                                             D I S P L A C E M E N T   V E C T O R

      POINT ID.   TYPE          T1             T2             T3             R1             R2             R3
             3      G      4.000000E-06   5.000000E-06   6.000000E-04   0.0            0.0            0.0
1    UNIT_MODEL                                                         OCTOBER  21, 2026  MSC Nastran  2/21/26   PAGE    11
                   S T R E S S E S   I N   L A Y E R E D   C O M P O S I T E   E L E M E N T S   ( Q U A D 4 )
   ELEMENT      PLY  STRESSES IN FIBER AND MATRIX DIRECTIONS    INTER-LAMINAR  STRESSES  PRINCIPAL STRESSES (ZERO SHEAR)      MAX
     ID          ID    NORMAL-1     NORMAL-2     SHEAR-12     SHEAR XZ-MAT  SHEAR YZ-MAT  ANGLE    MAJOR        MINOR        SHEAR
        15        1  -4.66E+06    -1.30E+06     2.69E+05      1.0E+03      2.0E+03    4.2   -1.29E+06    -4.68E+06     1.69E+06
        15        2  -2.77E+06    -5.48E+05    -6.90E+05      3.0E+03      4.0E+03  -16.3   -3.49E+05    -2.97E+06     1.31E+06
"""


def test_f06_reader(tmp_path):
    path = tmp_path / "unit.f06"
    path.write_text(F06_FIXTURE, encoding="utf-8")
    disp, plies, fatal = NastranF06Reader().read(path)
    assert sorted(disp) == [1, 2, 3]
    assert disp[1][4] == pytest.approx(1.2345e-3)
    assert disp[3][2] == pytest.approx(6e-4)
    assert np.allclose(plies[15][2], [-2.77e6, -5.48e5, -6.90e5, 4.0e3, 3.0e3])
    assert fatal == []
    profile = NastranF06Reader.thickness_profile(15, plies[15], np.array([-0.75e-3, -0.25e-3, 0.25e-3, 0.75e-3]))
    assert profile.frame == "material" and profile.values.shape == (2, 5)


class FakeNastranRunner(ProcessRunner):
    """Stands in for the nastran executable by writing a canned .f06."""

    def __init__(self, f06_text):
        self.f06_text = f06_text
        self.calls = []

    def run(self, args, cwd, timeout):
        self.calls.append(list(args))
        stem = Path(args[1]).stem
        (Path(cwd) / f"{stem}.f06").write_text(self.f06_text, encoding="utf-8")
        return subprocess.CompletedProcess(args, 0, "", "")


def test_nastran_adapter_flow_with_stub_runner(model, tmp_path, monkeypatch):
    n = model.mesh.n_nodes
    rows = "\n".join(
        f"        {i:6d}      G      1.0E-06        2.0E-06        {i * 1.0e-6:.6E}   0.0            0.0            0.0"
        for i in range(1, n + 1)
    )
    f06 = "0                                             D I S P L A C E M E N T   V E C T O R\n\n" + rows + "\n"
    runner = FakeNastranRunner(f06)
    adapter = NastranKernelAdapter(work_dir=tmp_path, runner=runner)
    monkeypatch.setattr(adapter, "executable_path", lambda: "/opt/fake/nastran")
    result = adapter.run(model)
    assert result.status is KernelStatus.SUCCESS, result.message
    assert runner.calls[0][1] == "unit_model.bdf"
    assert result.max_abs_displacement(2) == pytest.approx(n * 1e-6)


def test_nastran_fatal_is_reported(model, tmp_path, monkeypatch):
    runner = FakeNastranRunner("*** USER FATAL MESSAGE 2101 (GP1):  bad grid\n")
    adapter = NastranKernelAdapter(work_dir=tmp_path, runner=runner)
    monkeypatch.setattr(adapter, "executable_path", lambda: "/opt/fake/nastran")
    result = adapter.run(model)
    assert result.status is KernelStatus.FAILED and "FATAL" in result.message


# ----------------------------------------------------------------- CalculiX
def test_calculix_deck_promotes_to_s8r(model, tmp_path):
    deck = CalculiXDeckWriter().write(model, tmp_path, "job")
    text = deck.path.read_text(encoding="utf-8")
    n, e = 6, 6
    assert len(deck.midside_nodes) == n * (e + 1) * 2
    assert "*ELEMENT, TYPE=S8R, ELSET=EALL" in text
    assert "*SHELL SECTION, ELSET=SEC1, COMPOSITE, OFFSET=0" in text
    assert "1, 0, 0, 0, 1, 0" in text  # flat mesh: material axes are global x, y
    assert text.count("*ORIENTATION") == 4
    assert "*EXPANSION, TYPE=ORTHO, ZERO=0." in text and "*TEMPERATURE" in text
    # Mid-side nodes between two simply supported edge nodes are supported too.
    corner_a, corner_b = 1, 2
    m = deck.midside_nodes[(corner_a, corner_b)]
    assert f"\n{m}, 3, 3, 0" in text
    assert len(deck.layer_heights[15]) == 8


def _clamped_blade_with_gravity(cfrp):
    """A tapered, twisted box-spar blade on the kernel's mesh: its capped skins are offset."""
    import implicit_geometry_kernel.mesh as kernel_mesh
    from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
    from shell_fem import BladeBuilder, BoundaryConditions

    af = Airfoil.naca4("0018")
    skin = Laminate.from_angles(cfrp, [45, -45, 0, 0, -45, 45], 1.0e-3)
    cap = Laminate.from_angles(cfrp, [0] * 4, 1.0e-3)
    stations = [Station(0.0, 1.0, af, pitch_axis=0.3), Station(4.0, 0.8, af, twist=-4.0, pitch_axis=0.3)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", skin.thickness, spar_cap_thickness=cap.thickness,
                        shear_web_thickness=skin.thickness, web_positions=(0.2, 0.5), pitch_axis=0.3, trailing_edge="pinch")
    mesh = kernel_mesh.shell_mesh(geo, h=0.12, zs=list(np.linspace(0.0, 4.0, 9)))
    blade = BladeBuilder.from_shell_mesh(mesh, geo, exclude=("tip_closure",)).build(
        by_label(mesh, skin=skin, web=skin, cap=cap), FSDTModel())
    bcs = BoundaryConditions().clamp(blade.nodes("root"))
    loads = LoadCase().add_body_load((0.0, -9.81 * 50, 0.0))  # 50 g, so the deflection is not tiny
    tip = blade.nodes("tip")[0]
    return blade, AnalysisModel(blade.mesh, bcs, loads, "clamped_blade"), tip


def test_calculix_deck_writes_gravity_as_a_body_load(cfrp, tmp_path):
    blade, model, _ = _clamped_blade_with_gravity(cfrp)
    text = CalculiXDeckWriter().write(model, tmp_path, "job").path.read_text(encoding="utf-8")
    assert "EALL, GRAV, 490.5, 0, -1, 0" in text
    assert "*CLOAD" not in text  # gravity is not turned into nodal forces and moments
    root = blade.nodes("root")[0]
    assert f"\n{root}, 1, 1, 0" in text and f"\n{root}, 4, 4, 0" in text  # rotations stay fixed, or ccx hinges the edge


@pytest.mark.external
@pytest.mark.skipif(shutil.which("ccx") is None, reason="CalculiX (ccx) is not installed")
def test_calculix_runs_a_clamped_offset_blade_under_gravity(cfrp, tmp_path):
    blade, model, tip = _clamped_blade_with_gravity(cfrp)
    native = NativePythonKernelAdapter().run(model)
    ccx = CalculiXKernelAdapter(work_dir=tmp_path).run(model)
    assert ccx.ok, ccx.message
    assert ccx.displacements[tip][1] == pytest.approx(native.displacements[tip][1], rel=0.05)


def _cantilever(cfrp, reverse=False):
    """A 1 m by 0.2 m plate clamped at x = 0, and four load cases."""
    from shell_fem import BoundaryConditions

    mesh = FEAMesh.rectangular_plate(1.0, 0.2, 20, 6, Laminate.from_angles(cfrp, [0, 0, 90, 90, 0, 0], 1.0e-3), FSDTModel())
    xyz = {n: mesh.node_coordinates(n) for n in mesh.node_ids}
    bcs = BoundaryConditions().clamp([n for n in xyz if xyz[n][0] < 1e-9])
    tip = [n for n in xyz if xyz[n][0] > 1.0 - 1e-9]
    force = LoadCase("force")
    for n in tip:
        force.add_nodal_load(n, DOF.UZ, 10.0)
    cases = [force, LoadCase("pressure").add_pressure(200.0), LoadCase("gravity").add_body_load((0.0, 0.0, -9.81)),
             LoadCase("spin").add_centrifugal(20.0, (-1.0, 0.0, 0.0), (0.0, 0.0, 1.0))]
    return mesh, bcs, cases[::-1] if reverse else cases, tip


def test_calculix_deck_of_several_steps(cfrp, tmp_path):
    mesh, bcs, cases, tip = _cantilever(cfrp)
    deck = CalculiXDeckWriter().write_steps(mesh, bcs, cases, tmp_path, "job", frequency_modes=3, print_nodes=tip)
    text = deck.path.read_text(encoding="utf-8")
    assert text.count("*STATIC") == 4 and text.count("*DLOAD, OP=NEW") == 4 and text.count("*FREQUENCY\n3\n") == 1
    assert "EALL, CENTRIF, 400, -1, 0, 0, 0, 0, 1" in text
    layers = text.split("*SHELL SECTION")[1].split("*BOUNDARY")[0].splitlines()[1:]
    assert [line.split(",")[0] for line in layers] == ["0.002"] * 3  # six plies, merged in pairs
    spins = LoadCase("two").add_centrifugal(1.0).add_centrifugal(2.0)
    with pytest.raises(UnsupportedFeatureError, match="one centrifugal"):
        CalculiXDeckWriter().write_steps(mesh, bcs, [spins], tmp_path, "job")
    hot = LoadCase("hot").set_hygrothermal(HygrothermalState(10.0, 0.0))
    with pytest.raises(UnsupportedFeatureError, match="hot"):
        CalculiXDeckWriter().write_steps(mesh, bcs, [hot], tmp_path, "job")


@pytest.mark.external
@pytest.mark.skipif(shutil.which("ccx") is None, reason="CalculiX (ccx) is not installed")
@pytest.mark.parametrize("reverse", [False, True])
def test_calculix_steps_agree_with_the_native_solver(cfrp, tmp_path, reverse):
    """Every load case stands on its own, in any order; so do the frequencies, the mass and the reactions."""
    from shell_fem import StructuralGlobalSolver, vibration_modes

    mesh, bcs, cases, tip = _cantilever(cfrp, reverse)
    CalculiXDeckWriter().write_steps(mesh, bcs, cases, tmp_path, "job", frequency_modes=3, print_nodes=tip,
                                     mode_print_nodes=tip)
    subprocess.run(["ccx", "job"], cwd=tmp_path, check=True, capture_output=True)
    steps = CalculiXResultReader().read_steps(tmp_path / "job.dat")
    native = StructuralGlobalSolver().solve_many(mesh, bcs, cases)
    mass = 1.0 * 0.2 * 6.0e-3 * cfrp.density
    assert steps.mass == pytest.approx(mass, rel=1e-6)
    assert len(steps.displacements) == len(cases) + 3 and len(steps.reactions) == len(cases)
    for case, u, solution in zip(cases, steps.displacements, native):
        dof = 0 if case.name == "spin" else 2
        expected = np.mean([solution.node_displacement(n)[dof] for n in tip])
        assert np.mean([u[n][dof] for n in tip]) == pytest.approx(expected, rel=0.01), case.name
    force = steps.reactions[[c.name for c in cases].index("force")]
    assert force == pytest.approx([0.0, 0.0, -10.0 * len(tip)], abs=1e-3)
    modes = vibration_modes(mesh, bcs, n_modes=3)
    assert steps.frequencies == pytest.approx(modes.frequencies_hz[:3], rel=0.01)


def _strip_with_alternating_stacks(stacks, nx=10, ny=5):
    """A 1 m by 0.5 m plate bent into a cylinder by a 100 N tip force, stacks alternating like a chessboard."""
    from shell_fem import BoundaryConditions

    base = FEAMesh.rectangular_plate(1.0, 0.5, nx, ny, stacks[0], FSDTModel())
    mesh = FEAMesh()
    for node in base.node_ids:
        mesh.add_node(node, base.node_coordinates(node))
    for k, element in enumerate(base.elements):
        i, j = divmod(k, nx)
        mesh.add_element(element.element_id, element.node_ids, stacks[(i + j) % len(stacks)], FSDTModel())
    xyz = {n: mesh.node_coordinates(n) for n in mesh.node_ids}
    bcs = BoundaryConditions().clamp([n for n in xyz if xyz[n][0] < 1e-9])
    bcs.fix([n for n in xyz if xyz[n][0] > 1e-9], (DOF.UY, DOF.RX))  # no strain or curvature across the width
    loads = LoadCase()
    tip = [n for n in xyz if xyz[n][0] > 1.0 - 1e-9]
    for n in tip:
        loads.add_nodal_load(n, DOF.UZ, 100.0 / ny * (0.5 if xyz[n][1] in (0.0, 0.5) else 1.0))
    return AnalysisModel(mesh, bcs, loads, "strip"), tip


def _thick_poisson_card():
    """A triaxial glass fabric: nu13 and nu23 are large, and there is no strength data."""
    from shell_fem import ElasticProperties3D, MaterialCard

    return MaterialCard("triax", ElasticProperties3D(
        E1=21.79e9, E2=14.67e9, E3=14.67e9, G12=9.413e9, G13=9.413e9, G23=9.413e9, v12=0.48, v13=0.48, v23=0.48), None)


@pytest.mark.external
@pytest.mark.skipif(shutil.which("ccx") is None, reason="CalculiX (ccx) is not installed")
@pytest.mark.parametrize("step", [0.0, 1.0e-4])
def test_calculix_bends_a_plate_whose_thickness_steps_as_plate_theory(tmp_path, step):
    """Where neighbours differ in thickness ccx makes the node a knot; the wall must not stiffen there."""
    card, t = _thick_poisson_card(), 0.02
    stacks = [Laminate.from_angles(card, [0, 0], 0.5 * t * f) for f in (1.0, 1.0 + step)]
    model, tip = _strip_with_alternating_stacks(stacks)
    ccx = CalculiXKernelAdapter(work_dir=tmp_path).run(model)
    assert ccx.ok, ccx.message
    e, width, force = card.elastic, 0.5, 100.0
    bending = e.E1 * t**3 / (12.0 * (1.0 - e.v12**2 * e.E2 / e.E1)) * width
    theory = force / (3.0 * bending) + force / (5.0 / 6.0 * e.G13 * t * width)
    assert np.mean([ccx.displacements[n][2] for n in tip]) == pytest.approx(theory, rel=2.0e-3)


def _stacks_of_unequal_layer_counts():
    card = _thick_poisson_card()
    return [Laminate.from_angles(card, [0, 90, 0, 90, 0, 90, 0, 90, 0][:n], t) for n, t in
            ((2, 2.5e-3), (2, 2.6e-3), (2, 2.7e-3), (9, 0.6e-3))]


def _section_cards(lines):
    """``(first line, whole card)`` of every ``*SHELL SECTION`` of a deck."""
    starts = [k for k, line in enumerate(lines) if line.startswith("*SHELL SECTION")]
    ends = [next(k for k in range(s + 1, len(lines)) if lines[k].startswith("*")) for s in starts]
    return [(lines[s], tuple(lines[s:e])) for s, e in zip(starts, ends)]


@pytest.mark.parametrize("writer, material", [(CalculiXDeckWriter, "*MATERIAL, NAME=M1"), (NastranDeckWriter, "MAT8")])
def test_decks_take_materials_without_strength_data(tmp_path, writer, material):
    model, _ = _strip_with_alternating_stacks([Laminate.from_angles(_thick_poisson_card(), [0, 90], 1.0e-3)])
    text = writer().write(model, tmp_path, "job").path.read_text(encoding="utf-8")
    assert material in text


def test_calculix_deck_is_in_plane_stress(model, tmp_path):
    lines = CalculiXDeckWriter().write(model, tmp_path, "job").path.read_text(encoding="utf-8").splitlines()
    constants = lines[lines.index("*ELASTIC, TYPE=ENGINEERING CONSTANTS") + 1].split(",")
    v12, v13, v23 = (float(c) for c in constants[3:6])
    assert v12 == model.mesh.elements[0].laminate.plies[0].material.elastic.v12
    assert (v13, v23) == (0.0, 0.0)


def test_calculix_deck_repeats_sections_where_ccx_has_no_room(tmp_path):
    """Sections that change from element to element are written again, identical; one section everywhere is not."""
    stacks = _stacks_of_unequal_layer_counts()
    for name, used, repeats in (("mixed", stacks, True), ("alike", stacks[-1:], False)):
        model, _ = _strip_with_alternating_stacks(used)
        lines = CalculiXDeckWriter().write(model, tmp_path, name).path.read_text(encoding="utf-8").splitlines()
        cards = _section_cards(lines)
        assert (len(cards) > len(set(cards))) is repeats
        assert len({first for first, _ in cards}) == len(set(cards))  # a repeated card is the same card


@pytest.mark.external
@pytest.mark.skipif(shutil.which("ccx") is None, reason="CalculiX (ccx) is not installed")
def test_calculix_runs_sections_of_different_layer_counts(tmp_path):
    stacks = _stacks_of_unequal_layer_counts()
    model, _ = _strip_with_alternating_stacks(stacks)
    ccx = CalculiXKernelAdapter(work_dir=tmp_path).run(model)
    assert ccx.ok, ccx.message  # stopped with "increase nk_" before sections were repeated


def test_calculix_rejects_gradient_states(model, tmp_path):
    model.load_case.set_hygrothermal(HygrothermalState(-30.0, temperature_gradient=1e3))
    with pytest.raises(UnsupportedFeatureError):
        CalculiXDeckWriter().write(model, tmp_path, "job")


def test_calculix_dat_reader(tmp_path):
    lines = [
        "",
        "                        S T E P       1",
        " displacements (vx,vy,vz) for set NALL and time  0.1000000E+01",
        "",
        "         1  0.000000E+00  0.000000E+00  0.000000E+00",
        "         2 -2.038103E-05  9.440893E-07  4.906632E-03",
        "",
        " stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EMON and time  0.1000000E+01",
        "",
    ]
    for ip in range(1, 17):
        level = (ip - 1) // 4
        lines.append(f"         7  {ip:2d}  {level + 1:.6E}  {10 * (level + 1):.6E}  0.0E+00  {100.0:.6E}  {1.0:.6E}  {2.0:.6E} OR1_shell")
    path = tmp_path / "x.dat"
    path.write_text("\n".join(lines), encoding="utf-8")
    reader = CalculiXResultReader()
    disp, stresses = reader.read(path)
    assert disp[2][2] == pytest.approx(4.906632e-3)
    profile = reader.thickness_profile(7, stresses[7], np.array([-0.3, -0.1, 0.1, 0.3]))
    assert np.allclose(profile.component("s11"), [1, 2, 3, 4])
    assert np.allclose(profile.component("t13"), 1.0) and np.allclose(profile.component("t23"), 2.0)


def test_missing_executables_are_skipped_with_deck(model, tmp_path):
    for adapter in (
        CalculiXKernelAdapter(executable="no-such-ccx-binary", work_dir=tmp_path / "c"),
        NastranKernelAdapter(executable="no-such-nastran-binary", work_dir=tmp_path / "n"),
    ):
        result = adapter.run(model)
        assert result.status is KernelStatus.SKIPPED
        assert result.files["deck"].exists()
        assert result.runtime >= 0.0


def test_native_kernel_and_registry(model):
    result = create_kernel("native").run(model)
    assert result.ok and len(result.displacements) == model.mesh.n_nodes
    assert set(result.stress_profiles[15]) == {"global", "material", "material_midply"}
    assert result.profile(15, "material").values.shape == (8, 5)
    assert isinstance(create_kernel("CalculiX"), CalculiXKernelAdapter)
    with pytest.raises(KeyError):
        create_kernel("abaqus")


def test_kernel_failures_are_captured(model):
    model.monitor_elements = (999,)
    result = NativePythonKernelAdapter().run(model)
    assert result.status is KernelStatus.FAILED and "KeyError" in result.message


@pytest.mark.external
@pytest.mark.skipif(shutil.which("ccx") is None, reason="CalculiX (ccx) is not installed")
def test_calculix_agrees_with_native_solver(model, tmp_path):
    native = NativePythonKernelAdapter().run(model)
    ccx = CalculiXKernelAdapter(work_dir=tmp_path).run(model)
    assert ccx.ok, ccx.message
    assert ccx.program_version and native.program_version == ""
    verifier = StressDistributionVerifier()
    stats = verifier.compare_displacements(native.displacements, ccx.displacements)
    assert stats["UZ"].normalized_max_error < 0.05
    assert native.max_abs_displacement(2) == pytest.approx(ccx.max_abs_displacement(2), rel=0.05)
    profile = verifier.compare_profiles(native.profile(15, "material"), ccx.profile(15, "material"), ("s11", "s22", "t12"))
    for name, stat in profile.items():
        assert stat.normalized_max_error < 0.1, (name, stat)


# ----------------------------------------------------------------- buckling


def _plate_in_compression():
    from test_buckling import small_plate

    named, bcs = small_plate()
    load = LoadCase().add_line_load(named.nodes("right"), (-1.0, 0, 0))
    return AnalysisModel(named.mesh, bcs, load, "plate_buckling", buckling_modes=2)


def test_calculix_buckling_deck_replaces_the_static_step(model, tmp_path):
    model.load_case = LoadCase().add_pressure(1.0e3)
    text = CalculiXDeckWriter().write(model, tmp_path, "job", buckling_modes=3).path.read_text(encoding="utf-8")
    assert "*STEP\n*BUCKLE\n3\n" in text
    assert "*STATIC" not in text and "*EL PRINT" not in text
    assert "*NODE PRINT, NSET=NALL\nU" in text


def test_calculix_buckling_reader(tmp_path):
    lines = [
        "", "                        S T E P       1", "",
        " displacements (vx,vy,vz) for set NALL and time  0.0000000E+00", "",
        "         1  1.000000E+00  0.000000E+00  0.000000E+00", "",
        "     B U C K L I N G   F A C T O R   O U T P U T", "",
        " MODE NO       BUCKLING", "                FACTOR", "",
        "      1   0.1569515E+01", "      2   0.2083347E+01", "",
        "                    E I G E N V A L U E    N U M B E R     1", "",
        " displacements (vx,vy,vz) for set NALL and time  0.0000000E+00", "",
        "         1  0.000000E+00  0.000000E+00 -2.000000E-01", "",
        "                    E I G E N V A L U E    N U M B E R     2", "",
        " displacements (vx,vy,vz) for set NALL and time  0.0000000E+00", "",
        "         1  0.000000E+00  3.000000E-01  0.000000E+00", "",
    ]
    path = tmp_path / "b.dat"
    path.write_text("\n".join(lines), encoding="utf-8")
    factors, modes = CalculiXResultReader().read_buckling(path)
    assert np.allclose(factors, [1.569515, 2.083347])
    assert len(modes) == 2 and np.allclose(modes[0][1], [0, 0, -0.2]) and np.allclose(modes[1][1], [0, 0.3, 0])


def test_native_kernel_reports_buckling_factors_and_normalised_shapes():
    model = _plate_in_compression()
    result = NativePythonKernelAdapter().run(model)
    assert result.ok, result.message
    assert len(result.buckling_factors) == 2 and result.buckling_factors[0] < result.buckling_factors[1]
    for shape in result.buckling_shapes:
        u = np.array(list(shape.values()))
        assert np.linalg.norm(u, axis=1).max() == pytest.approx(1.0)


def test_nastran_kernel_rejects_buckling(tmp_path):
    result = NastranKernelAdapter(work_dir=tmp_path).run(_plate_in_compression())
    assert result.status is KernelStatus.FAILED and "UnsupportedFeatureError" in result.message


@pytest.mark.external
@pytest.mark.skipif(shutil.which("ccx") is None, reason="CalculiX (ccx) is not installed")
def test_calculix_buckling_agrees_with_native_solver(tmp_path):
    model = _plate_in_compression()
    native = NativePythonKernelAdapter().run(model)
    ccx = CalculiXKernelAdapter(work_dir=tmp_path, threads=2).run(model)
    assert ccx.ok, ccx.message
    assert np.allclose(ccx.buckling_factors, native.buckling_factors, rtol=0.01)
    a = np.array([native.buckling_shapes[0][n] for n in model.mesh.node_ids]).ravel()
    b = np.array([ccx.buckling_shapes[0][n] for n in model.mesh.node_ids]).ravel()
    assert (a @ b) ** 2 / ((a @ a) * (b @ b)) > 0.99  # modal assurance criterion


def test_calculix_deck_merges_identical_plies_of_thick_laminates(cfrp, tmp_path):
    lam = Laminate.from_angles(cfrp, [0] * 14 + [45, 45], 0.5e-3)
    mesh = FEAMesh.rectangular_plate(0.2, 0.2, 2, 2, lam, FSDTModel())
    model = AnalysisModel(mesh, simply_supported(mesh, 0.2, 0.2, hard=False), LoadCase().add_pressure(1.0e3),
                          "thick", monitor_elements=(1,))
    deck = CalculiXDeckWriter().write(model, tmp_path, "job")
    section = deck.path.read_text(encoding="utf-8").split("COMPOSITE")[1].split("*")[0].strip().splitlines()[1:]
    assert [float(row.split(",")[0]) for row in section] == pytest.approx([7.0e-3, 1.0e-3])
    expected = [-0.5e-3 + s * 3.5e-3 / np.sqrt(3.0) for s in (-1, 1)] + [3.5e-3 + s * 0.5e-3 / np.sqrt(3.0) for s in (-1, 1)]
    assert np.allclose(deck.layer_heights[1], expected)  # two Gauss heights in each merged layer


@pytest.mark.external
@pytest.mark.skipif(shutil.which("ccx") is None, reason="CalculiX (ccx) is not installed")
def test_calculix_prints_stresses_of_a_laminate_with_many_plies(cfrp, tmp_path):
    lam = Laminate.from_angles(cfrp, [0] * 20, 0.5e-3)
    mesh = FEAMesh.rectangular_plate(0.2, 0.2, 4, 4, lam, FSDTModel())
    model = AnalysisModel(mesh, simply_supported(mesh, 0.2, 0.2, hard=False), LoadCase().add_pressure(1.0e4),
                          "many_plies", monitor_elements=(6,))
    native = NativePythonKernelAdapter().run(model)
    ccx = CalculiXKernelAdapter(work_dir=tmp_path).run(model)
    assert ccx.ok, ccx.message
    assert native.max_abs_displacement(2) == pytest.approx(ccx.max_abs_displacement(2), rel=0.05)
    assert len(ccx.profile(6, "material").z) == 2


# ----------------------------------------------------------------- adapter shape


def test_importing_shell_fem_does_not_load_the_external_adapters():
    code = ("import sys, shell_fem; "
            "assert not [m for m in sys.modules if m.startswith('shell_fem.simulation_runner.backends')]; "
            "assert shell_fem.CalculiXKernelAdapter.__name__ == 'CalculiXKernelAdapter'; "
            "assert 'CalculiXKernelAdapter' in shell_fem.__all__")
    subprocess.run([sys.executable, "-c", code], check=True)


def test_program_version_reads_the_first_version_number():
    from shell_fem.simulation_runner.backends import program_version

    assert program_version("\n************************************************************\n\nCalculiX Version 2.21, Copyright(C)") == "2.21"
    assert program_version("This is Version 2.22.1\n") == "2.22.1"
    assert program_version("MYSTRAN Version 15.2.1 Jan 2024") == "15.2.1"
    assert program_version("no number here") == ""


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX process groups")
def test_process_runner_kills_the_whole_tree_on_timeout(tmp_path):
    import time

    marker = tmp_path / "child_pid"
    # A parent that starts a long-lived child and waits on it, as a solver driver might.
    script = (f"import subprocess, sys; p = subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(60)']); "
              f"open({str(marker)!r}, 'w').write(str(p.pid)); p.wait()")
    with pytest.raises(subprocess.TimeoutExpired):
        ProcessRunner().run([sys.executable, "-c", script], tmp_path, timeout=2.0)
    child = int(marker.read_text(encoding="utf-8"))
    for _ in range(50):
        try:
            os.kill(child, 0)
        except ProcessLookupError:
            break
        time.sleep(0.1)
    else:
        pytest.fail(f"child process {child} outlived the timeout")
