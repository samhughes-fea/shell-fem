"""The kernel's curved second-order shell mesh as quad8_curved and tri6 elements."""

import warnings

import pytest

import implicit_geometry_kernel.mesh as kernel_mesh
from shell_fem import BladeBuilder, FSDTModel, Laminate, beam_section_properties

pytestmark = pytest.mark.skipif(not hasattr(kernel_mesh, "quadratic_shell_mesh"),
                                reason="needs a kernel with quadratic_shell_mesh (kernel decision 0021)")


@pytest.fixture(scope="module")
def blade_geometry():
    from implicit_geometry_kernel import Airfoil, BladeGeometry, Station

    airfoil = Airfoil.naca4("0024")
    stations = [Station(0.0, 1.0, airfoil, pitch_axis=0.3), Station(5.0, 1.0, airfoil, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, pivot_fraction=0.3, spar_cap_thickness=0.004,
                         shear_web_thickness=0.004, web_positions=(0.18, 0.48))


def test_curved_kernel_mesh_matches_the_station_mesher(aluminium, blade_geometry):
    geo = blade_geometry
    lam = Laminate.from_angles(aluminium, [0], 4e-3)
    lams = {"skin": lam, "cap": lam, "web": lam}
    linear = kernel_mesh.shell_mesh(geo, h=0.2, method="partition")
    curved = kernel_mesh.quadratic_shell_mesh(linear, geo)
    blade = BladeBuilder.from_shell_mesh(curved, geo).build(lams, FSDTModel())
    types = {type(e).__name__ for e in blade.mesh.shell_elements}
    assert len(blade.mesh.element_ids) == len(curved.elements)
    assert len(blade.mesh.node_ids) == len(curved.nodes)
    assert any("Quad8" in t or "Curved" in t for t in types) and any("Tri6" in t for t in types)
    props = beam_section_properties(blade, end_ribs=0.1)
    flat = beam_section_properties(BladeBuilder.from_shell_mesh(linear, geo).build(lams, FSDTModel()), end_ribs=0.1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        station = beam_section_properties(
            BladeBuilder.from_geometry(geo, n_span=25, element_size=0.2).build(lams, FSDTModel()), end_ribs=0.1)
    # curved 8-node elements on the kernel's nodes agree with the station mesher's curved
    # elements; flat 4-node facets are softer in torsion
    assert props.GJ == pytest.approx(station.GJ, rel=5e-3)
    assert props.EA == pytest.approx(station.EA, rel=2e-3)
    assert abs(flat.GJ - station.GJ) > abs(props.GJ - station.GJ)


def test_exclude_leaves_the_tip_closure_out(aluminium, blade_geometry):
    geo = blade_geometry
    lam = Laminate.from_angles(aluminium, [0], 4e-3)
    lams = {"skin": lam, "cap": lam, "web": lam}
    curved = kernel_mesh.quadratic_shell_mesh(kernel_mesh.shell_mesh(geo, h=0.2, method="partition"), geo)
    closed = BladeBuilder.from_shell_mesh(curved, geo).build(lams, FSDTModel())
    open_ = BladeBuilder.from_shell_mesh(curved, geo, exclude=("tip_closure",)).build(lams, FSDTModel())
    n_tip = sum(s == "tip_closure" for s in curved.surface)
    assert n_tip > 0
    assert len(open_.mesh.element_ids) == len(closed.mesh.element_ids) - n_tip
    assert "tip_closure" not in open_.element_sets
    # nodes only the tip closure used are gone; every node left belongs to an element
    used = {n for e in open_.mesh.shell_elements for n in e.node_ids}
    assert set(open_.mesh.node_ids) == used
    assert set(open_.nodes("tip")) <= used and open_.nodes("tip")
    assert len(open_.source_elements) == len(curved.elements)
    with pytest.raises(ValueError, match="no surface 'rib'"):
        BladeBuilder.from_shell_mesh(curved, geo, exclude=("rib",))
