"""KernelMeshBladeBuilder.build_layered: one laminate per element from its own layer keys and thicknesses."""

import numpy as np
import pytest

from shell_fem import BladeBuilder, FSDTModel, Laminate, create_default_library
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station

kernel_mesh = pytest.importorskip("implicit_geometry_kernel.mesh")
structure = pytest.importorskip("implicit_geometry_kernel.structure")
if not hasattr(structure, "LayerExtent"):
    pytest.skip("needs kernel layer extents (0.9.9)", allow_module_level=True)

HOST = "spar_cap_suction_surface"


@pytest.fixture(scope="module")
def geo():
    stations = [Station(0.0, 1.0, Airfoil.naca4("2424"), pitch_axis=0.3),
                Station(3.0, 0.7, Airfoil.naca4("2418"), pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, spar_cap_thickness=0.02, shear_web_thickness=0.004,
                         pitch_axis=0.3, trailing_edge="pinch")


@pytest.fixture(scope="module")
def materials():
    lib = create_default_library()
    return lib.get("E-glass/epoxy"), lib.get("T300/5208")


def _book(materials, calls=None):
    """A stand-in ply book: one 0-degree ply per layer, carbon on caps, innermost first."""
    glass, carbon = materials

    def laminate_for(keys, thicknesses, z):
        if calls is not None:
            calls.append((keys, thicknesses, z))
        plies = [p for k, t in zip(keys, thicknesses)
                 for p in Laminate.from_angles(carbon if "cap" in k or k.startswith("uc") else glass, [0], t).plies]
        return Laminate(plies, "+".join(keys))

    return laminate_for


def _staggered(n=3):
    return [structure.LayerExtent(f"uc{k}", HOST, (0.05 * k, 1.0 - 0.05 * k), 0.002, (0.0, 2.5 - 0.6 * k),
                                  position=k) for k in range(n)]


def test_stack_is_the_elements_layers_offset_by_the_mesh(geo, materials):
    sm = kernel_mesh.shell_mesh(geo, h=0.3)
    blade = BladeBuilder.from_shell_mesh(sm, geo).build_layered(_book(materials), FSDTModel())
    for i, (eid,) in enumerate(blade.source_elements):
        lam = blade.mesh.element(eid).laminate
        assert lam.thickness == pytest.approx(sum(sm.layer_thicknesses[i]), rel=1e-12)
        assert lam.offset == pytest.approx(-sm.eccentricity[i], abs=1e-15)
    caps = set(blade.elements("caps"))
    assert caps and caps <= set(blade.elements("skin"))
    assert all(blade.mesh.element(e).laminate.offset < 0.0 for e in caps)


def test_layer_extents_reach_the_element_and_keep_its_outer_face(geo, materials):
    ex = _staggered()
    sm = kernel_mesh.apply_layer_extents(kernel_mesh.shell_mesh(geo, h=0.3, sub_partitions=ex), geo, ex)
    blade = BladeBuilder.from_shell_mesh(sm, geo).build_layered(_book(materials), FSDTModel())
    covered = [i for i, keys in enumerate(sm.layers) if any(k.startswith("uc") for k in keys)]
    assert covered
    skin = [i for i in covered if sm.surface[i] == "skin"]
    # a kernel with the BG-091 fix keeps each covered skin element's thickness at the skin gauge; one
    # without it (0.9.11 and older) overwrites the gauge with the stack total and doubles the offset
    gauge_kept = any(float(sm.thickness[i]) != pytest.approx(sum(sm.layer_thicknesses[i])) for i in skin)
    for i in covered:
        (eid,) = blade.source_elements[i]
        lam = blade.mesh.element(eid).laminate
        assert lam.name.split("+") == list(sm.layers[i])
        assert lam.thickness == pytest.approx(sum(sm.layer_thicknesses[i]), rel=1e-12)
        assert lam.offset == pytest.approx(-sm.eccentricity[i], abs=1e-15)
        if gauge_kept and sm.surface[i] == "skin":
            # the nodes are the skin mid-surface, half the skin gauge inside the mould line, so the
            # stack's outer face stays on the mould line whatever the eccentricity
            assert sm.eccentricity[i] == pytest.approx(0.5 * (lam.thickness - sm.thickness[i]), abs=1e-15)
            assert 0.5 * lam.thickness + lam.offset == pytest.approx(0.5 * sm.thickness[i], abs=1e-15)
    if not gauge_kept:
        pytest.skip("outer face needs a kernel with the BG-091 cap-offset fix (after 0.9.11)")


def test_one_call_per_distinct_layers_and_centroid(geo, materials):
    sm = kernel_mesh.shell_mesh(geo, h=0.3)
    calls = []
    BladeBuilder.from_shell_mesh(sm, geo).build_layered(_book(materials, calls), FSDTModel())
    assert len(calls) == len(set(calls)) < len(sm.elements)
    z = {round(float(np.mean(np.asarray(sm.nodes)[list(c), 2])), 12) for c in sm.elements}
    assert {round(c[2], 12) for c in calls} <= z


def test_errors(geo, materials):
    sm = kernel_mesh.shell_mesh(geo, h=0.5)
    book = _book(materials)
    builder = BladeBuilder.from_shell_mesh(sm, geo)

    def thick(keys, thicknesses, z):
        lam = book(keys, thicknesses, z)
        return Laminate(list(lam.plies) * 2, lam.name)

    with pytest.raises(ValueError, match="mm thick"):
        builder.build_layered(thick, FSDTModel())
    builder.build_layered(thick, FSDTModel(), thickness_tol=None)
    with pytest.raises(TypeError, match="not a Laminate"):
        builder.build_layered(lambda keys, thicknesses, z: None, FSDTModel())


class _WithAngles:
    """A kernel mesh as it is, with fibre angles as a kernel with decision 0051 reports them."""

    def __init__(self, mesh, angles):
        self._mesh = mesh
        self.layer_angles = angles

    def __getattr__(self, name):
        return getattr(self._mesh, name)


def test_layer_angles_reach_laminate_for(geo, materials):
    """Kernel decision 0051: where the mesh carries layer angles, laminate_for gets them as ``angles=``."""
    ex = _staggered()
    sm = kernel_mesh.apply_layer_extents(kernel_mesh.shell_mesh(geo, h=0.3, sub_partitions=ex), geo, ex)
    nan = float("nan")
    angles = tuple(tuple(0.1 * (k + 1) if key.startswith("uc") else nan for k, key in enumerate(keys))
                   for keys in sm.layers)
    calls = []
    glass, carbon = materials

    def laminate_for(keys, thicknesses, z, angles=None):
        calls.append((keys, thicknesses, z, angles))
        plies = [p for k, t, a in zip(keys, thicknesses, angles)
                 for p in Laminate.from_angles(carbon if k.startswith("uc") else glass,
                                               [0.0 if np.isnan(a) else float(np.degrees(a))], t).plies]
        return Laminate(plies, "+".join(keys))

    blade = BladeBuilder.from_shell_mesh(_WithAngles(sm, angles), geo).build_layered(laminate_for, FSDTModel())
    assert calls and all(a is not None and len(a) == len(k) for k, _, _, a in calls)
    for i, keys in enumerate(sm.layers):
        (eid,) = blade.source_elements[i]
        plies = blade.mesh.element(eid).laminate.plies
        for key, a, ply in zip(keys, angles[i], plies):
            assert ply.angle == pytest.approx(0.0 if np.isnan(a) else np.degrees(a))
    # NaN entries do not defeat the shared calls: one call per distinct stack
    assert len(calls) == len({(k, t, z, tuple(None if np.isnan(a) else a for a in ang)) for k, t, z, ang in calls})


def test_a_mesh_without_angles_calls_laminate_for_as_before(geo, materials):
    calls = []
    sm = kernel_mesh.shell_mesh(geo, h=0.3)
    BladeBuilder.from_shell_mesh(sm, geo).build_layered(_book(materials, calls), FSDTModel())
    assert calls and all(len(c) == 3 for c in calls)


@pytest.mark.skipif(not hasattr(structure, "AlongDirection"), reason="needs kernel fibre rules (decision 0051)")
def test_kernel_fibre_rules_reach_laminate_for(geo, materials):
    """End to end: a ply book's fibre rule, evaluated by the kernel, arrives as the element's angle."""
    rule = structure.AlongDirection((0.0, 0.0, 1.0), 0.25)  # 0.25 rad from E's e1, which is the projected +z
    ex = [structure.LayerExtent("uc0", HOST, (0.1, 0.9), 0.002, (0.0, 2.5), fibre=rule)]
    sm = kernel_mesh.apply_layer_extents(kernel_mesh.shell_mesh(geo, h=0.3, sub_partitions=ex), geo, ex)
    seen = []

    def laminate_for(keys, thicknesses, z, angles=None):
        seen.append(dict(zip(keys, angles)))
        return _book(materials)(keys, thicknesses, z)

    BladeBuilder.from_shell_mesh(sm, geo).build_layered(laminate_for, FSDTModel())
    ruled = [a["uc0"] for a in seen if "uc0" in a]
    assert ruled and ruled == pytest.approx([0.25] * len(ruled), abs=1e-12)
