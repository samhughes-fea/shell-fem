"""The kernel's curved second-order shell mesh as quad8_curved and tri6 elements."""

import pytest

from _kernel_labels import by_label

import implicit_geometry_kernel.mesh as kernel_mesh
from laminate_constitutive_model import FSDTModel, Laminate
from shell_fem import BladeBuilder, beam_section_properties

pytestmark = pytest.mark.skipif(not hasattr(kernel_mesh, "quadratic_shell_mesh"),
                                reason="needs a kernel with quadratic_shell_mesh (kernel decision 0021)")


@pytest.fixture(scope="module")
def blade_geometry():
    from implicit_geometry_kernel import Airfoil, BladeGeometry, Station

    airfoil = Airfoil.naca4("0024")
    stations = [Station(0.0, 1.0, airfoil, pitch_axis=0.3), Station(5.0, 1.0, airfoil, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.004, pitch_axis=0.3, spar_cap_thickness=0.004,
                         shear_web_thickness=0.004, web_positions=(0.18, 0.48), trailing_edge="pinch")


@pytest.mark.slow
def test_curved_kernel_mesh_converges_faster_than_flat_facets(aluminium, blade_geometry):
    geo = blade_geometry
    lam = Laminate.from_angles(aluminium, [0], 4e-3)
    linear = kernel_mesh.shell_mesh(geo, h=0.2, method="partition")
    lams = by_label(linear, skin=lam, cap=lam, web=lam)
    curved = kernel_mesh.quadratic_shell_mesh(linear, geo)
    blade = BladeBuilder.from_shell_mesh(curved, geo).build(lams, FSDTModel())
    types = {type(e).__name__ for e in blade.mesh.shell_elements}
    assert len(blade.mesh.element_ids) == len(curved.elements)
    assert len(blade.mesh.node_ids) == len(curved.nodes)
    assert any("Quad8" in t or "Curved" in t for t in types) and any("Tri6" in t for t in types)
    props = beam_section_properties(blade, end_ribs=0.1)
    flat = beam_section_properties(BladeBuilder.from_shell_mesh(linear, geo).build(lams, FSDTModel()), end_ribs=0.1)
    fine = beam_section_properties(BladeBuilder.from_shell_mesh(kernel_mesh.quadratic_shell_mesh(
        kernel_mesh.shell_mesh(geo, h=0.05, method="partition"), geo), geo).build(lams, FSDTModel()), end_ribs=0.1)
    # curved 8-node elements on the coarse kernel mesh agree with a fine one; flat
    # 4-node facets are softer in torsion
    assert props.GJ == pytest.approx(fine.GJ, rel=5e-3)
    assert props.EA == pytest.approx(fine.EA, rel=2e-3)
    assert abs(flat.GJ - fine.GJ) > abs(props.GJ - fine.GJ)


def test_exclude_leaves_the_tip_closure_out(aluminium, blade_geometry):
    geo = blade_geometry
    lam = Laminate.from_angles(aluminium, [0], 4e-3)
    curved = kernel_mesh.quadratic_shell_mesh(kernel_mesh.shell_mesh(geo, h=0.2, method="partition"), geo)
    lams = by_label(curved, skin=lam, cap=lam, web=lam)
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
