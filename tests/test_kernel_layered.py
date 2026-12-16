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
