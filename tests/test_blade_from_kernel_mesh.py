"""BladeBuilder.from_shell_mesh: shell models on the geometry kernel's own shell mesh."""

import numpy as np
import pytest

from _kernel_labels import by_label

from laminate_constitutive_model import FSDTModel, Laminate, create_default_library
from shell_fem import BladeBuilder, beam_section_properties
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station

kernel_mesh = pytest.importorskip("implicit_geometry_kernel.mesh")

AIRFOIL = Airfoil.naca4("0024")


def _geometry(key="2D-F-LC-2R", length=4.0):
    stations = [Station(0.0, 1.0, AIRFOIL, pitch_axis=0.3), Station(length, 1.0, AIRFOIL, pitch_axis=0.3)]
    return BladeGeometry(stations, key, 0.003, pitch_axis=0.3, spar_cap_thickness=0.008,
                         shear_web_thickness=0.002, web_positions=(0.18, 0.48), trailing_edge="pinch")


@pytest.fixture(scope="module")
def laminates():
    lib = create_default_library()
    glass, carbon = lib.get("E-glass/epoxy"), lib.get("T300/5208")
    return {
        "skin": Laminate.from_angles(glass, [0, 45, -45, -45, 45, 0], 0.5e-3),
        "web": Laminate.from_angles(glass, [45, -45, -45, 45], 0.5e-3),
        "cap": Laminate.from_angles(carbon, [0] * 16, 0.5e-3),
    }


@pytest.fixture(scope="module")
def ribbed(laminates):
    geo = _geometry()
    sm = kernel_mesh.shell_mesh(geo, h=0.1)
    rib_t = {t for s, ts in zip(sm.surface, sm.layer_thicknesses) if s == "rib" for t in ts}
    assert len(rib_t) == 1
    lib = create_default_library()
    rib = Laminate.from_angles(lib.get("E-glass/epoxy"), [0, 90] * 12, rib_t.pop() / 24)
    blade = BladeBuilder.from_shell_mesh(sm, geo).build(by_label(sm, rib=rib, **laminates), FSDTModel())
    return sm, blade


def _normal(mesh, element):
    p = np.array([mesh.node_coordinates(n) for n in element.node_ids])
    a = 0.5 * np.sum(np.cross(p, np.roll(p, -1, axis=0)), axis=0)
    return a / np.linalg.norm(a), p.mean(axis=0)


def test_kernel_nodes_quads_and_polygon_fans(ribbed):
    sm, blade = ribbed
    mesh = blade.mesh
    n_poly = len(sm.polygons)
    assert len(mesh.node_ids) == len(sm.nodes) + n_poly  # one centre node per polygon
    for k in (0, len(sm.nodes) // 2, len(sm.nodes) - 1):
        assert np.allclose(mesh.node_coordinates(k + 1), sm.nodes[k])
    kinds = [len(e.node_ids) for e in mesh.shell_elements]
    assert kinds.count(4) == len(sm.quads)
    assert kinds.count(3) == len(sm.triangles) + sum(len(sm.elements[i]) for i in sm.polygons)
    assert blade.surface == "mid" and blade.shell_mesh is sm
    assert np.allclose(blade.span_positions, sm.stations)


def test_sets_and_normals(ribbed):
    _sm, blade = ribbed
    for name in ("skin", "caps", "webs", "ribs", "tip_closure", "all", "spar_cap_suction_surface", "shear_web_1",
                 "skin_suction_surface", "skin_pressure_surface:leading_edge", "shear_web_0"):
        assert blade.elements(name), name
    assert set(blade.elements("caps")) <= set(blade.elements("skin"))
    mesh = blade.mesh
    by_id = {e.element_id: e for e in mesh.shell_elements}
    flux = 0.0
    for eid in blade.elements("skin"):
        n, x = _normal(mesh, by_id[eid])
        flux += float(n[:2] @ x[:2])
        assert np.allclose(by_id[eid].frame[2], n, atol=1e-6)  # the element's normal is the kernel's
    assert flux > 0.0  # out of the section
    for eid in blade.elements("webs"):
        assert _normal(mesh, by_id[eid])[0][0] > 0.99  # towards the trailing edge
    for name in ("ribs", "tip_closure"):
        for eid in blade.elements(name):
            assert _normal(mesh, by_id[eid])[0][2] > 0.99
    assert np.allclose([mesh.node_coordinates(n)[2] for n in blade.nodes("tip")], 4.0)
    assert np.allclose([mesh.node_coordinates(n)[2] for n in blade.nodes("root")], 0.0)
    assert blade.nodes("shear_web_0")


def test_capped_skin_is_one_offset_stack_and_the_tip_is_skin(ribbed, laminates):
    _sm, blade = ribbed
    by_id = {e.element_id: e for e in blade.mesh.shell_elements}
    caps = set(blade.elements("caps"))
    for eid in caps:
        lam = by_id[eid].laminate
        assert lam.thickness == pytest.approx(0.011)
        assert lam.offset == pytest.approx(-0.004)  # half the 8 mm cap, inside the skin mid-surface
    for eid in set(blade.elements("skin")) - caps:
        assert by_id[eid].laminate.offset == 0.0
    for eid in blade.elements("tip_closure"):
        assert by_id[eid].laminate is laminates["skin"]


def test_errors(laminates):
    geo = _geometry("2D-F-LC-0R")
    sm = kernel_mesh.shell_mesh(geo, h=0.25)
    with pytest.raises(KeyError):
        BladeBuilder.from_shell_mesh(sm).build(by_label(sm, skin=laminates["skin"]), FSDTModel())
    thick = Laminate(list(laminates["skin"].plies) * 2, "thick")
    with pytest.raises(ValueError):
        BladeBuilder.from_shell_mesh(sm).build(by_label(sm, **dict(laminates, skin=thick)), FSDTModel())


@pytest.mark.slow
def test_beam_properties_of_flat_and_curved_kernel_meshes_agree(laminates):
    """Flat 4-node facets and curved 8-node elements on the same kernel mesh give the same beam."""
    geo = _geometry("2D-F-LC-0R", length=6.0)
    sm = kernel_mesh.shell_mesh(geo, h=0.1)
    flat = beam_section_properties(BladeBuilder.from_shell_mesh(sm, geo).build(by_label(sm, **laminates), FSDTModel()))
    curved = beam_section_properties(BladeBuilder.from_shell_mesh(kernel_mesh.quadratic_shell_mesh(sm, geo), geo)
                                     .build(by_label(sm, **laminates), FSDTModel()))
    for name in ("EA", "EI_x", "EI_y", "GJ"):
        assert getattr(flat, name) == pytest.approx(getattr(curved, name), rel=0.01), name


def test_rib_and_tip_zero_degree_axis_is_the_kernels(ribbed):
    """The span axis is normal to ribs and the tip closure: there the 0-degree axis is the
    kernel's reference frame (``reference_frames``' fallback: the section's twisted chord
    from kernel decision 0026, ``+x`` before it), not an element edge."""
    from implicit_geometry_kernel.mesh import reference_frames

    sm, blade = ribbed
    by_id = {e.element_id: e for e in blade.mesh.shell_elements}
    flat = dict.fromkeys(p for p, s in zip(sm.partition, sm.surface) if s in ("rib", "tip_closure"))
    checked = 0
    for part in flat:
        rf = reference_frames(sm, blade.geometry, partition=part, at="centroids")
        assert rf.fallback.all()
        for i, e1 in zip(rf.element, rf.frame[:, 0]):
            for eid in blade.source_elements[int(i)]:
                assert np.allclose(by_id[eid].frame[0], e1, atol=1e-9), (part, eid)
                checked += 1
    assert checked >= len(blade.elements("ribs")) + len(blade.elements("tip_closure"))
    for eid in blade.elements("skin")[:20]:
        assert abs(by_id[eid].frame[0][2]) > 0.5  # walls keep the span axis


def test_kirchhoff_takes_the_linear_mesh_as_discrete_kirchhoff_elements(laminates):
    from laminate_constitutive_model import CLPTModel
    from shell_fem import DKQShellElement, DKTShellElement

    geo = _geometry("2D-F-LC-0R")
    sm = kernel_mesh.shell_mesh(geo, h=0.25)
    blade = BladeBuilder.from_shell_mesh(sm, geo, kirchhoff=True).build(by_label(sm, **laminates), CLPTModel())
    kinds = {type(blade.mesh.element(e)) for e in blade.mesh.element_ids}
    assert DKQShellElement in kinds and kinds <= {DKQShellElement, DKTShellElement}
    with pytest.raises(ValueError, match="CLPTModel"):
        BladeBuilder.from_shell_mesh(sm, geo, kirchhoff=True).build(by_label(sm, **laminates), FSDTModel())
    with pytest.raises(ValueError, match="linear"):
        BladeBuilder.from_shell_mesh(kernel_mesh.quadratic_shell_mesh(sm, geo), geo, kirchhoff=True)


def test_laminates_by_kind_are_deprecated(laminates):
    """``build`` still finds a laminate by wall kind, with a DeprecationWarning (removed in 0.4.0)."""
    geo = _geometry("2D-F-LC-0R")
    sm = kernel_mesh.shell_mesh(geo, h=0.25)
    with pytest.warns(DeprecationWarning, match="label-to-kind"):
        by_kind = BladeBuilder.from_shell_mesh(sm, geo).build(laminates, FSDTModel())
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("error", DeprecationWarning)
        named = BladeBuilder.from_shell_mesh(sm, geo).build(by_label(sm, **laminates), FSDTModel())
    for a, b in zip(by_kind.mesh.shell_elements, named.mesh.shell_elements):
        assert a.laminate.thickness == b.laminate.thickness and a.laminate.offset == b.laminate.offset


def test_offsets_are_the_kernels_layer_intervals(ribbed):
    """Each capped stack's mid-plane is the middle of the kernel's layer intervals."""
    from implicit_geometry_kernel.mesh import layer_intervals

    sm, blade = ribbed
    for i, iv in enumerate(layer_intervals(sm)):
        if sm.surface[i] != "skin" or len(iv) < 2:
            continue
        lam = blade.mesh.element(blade.source_elements[i][0]).laminate
        assert lam.offset == pytest.approx(0.5 * (iv[0, 0] + iv[-1, 1]), abs=1e-12)


def test_root_tip_and_sections_come_from_the_kernel_probe(ribbed):
    """Root, tip and station sections are the kernel probe's nodes, the same set a z search finds."""
    sm, blade = ribbed
    mesh = blade.mesh
    z = np.array([mesh.node_coordinates(n)[2] for n in mesh.node_ids])
    ids = np.asarray(mesh.node_ids)
    for zk in blade.span_positions:
        section = blade.section(float(zk))
        assert section.at_station
        searched = set(ids[np.abs(z - zk) <= 1e-9].tolist())
        assert set(section.nodes) == searched, zk
        assert set(blade.section_nodes(float(zk))) == searched
    assert set(blade.nodes("root")) == set(blade.section(float(blade.span_positions[0])).nodes)
    assert set(blade.nodes("tip")) == set(blade.section(float(blade.span_positions[-1])).nodes)


def test_a_section_between_stations_interpolates(ribbed):
    """Between stations the probe gives edge points: no nodes, but fields interpolate and weights add up."""
    _sm, blade = ribbed
    z0, z1 = blade.span_positions[1], blade.span_positions[2]
    section = blade.section(0.5 * (z0 + z1))
    assert not section.at_station and section.segments
    with pytest.raises(ValueError, match="not a mesh section"):
        blade.section_nodes(0.5 * (z0 + z1))
    xyz = section.interpolate(blade.mesh.node_coordinates)
    assert np.allclose(xyz[:, :, 2], 0.5 * (z0 + z1), atol=1e-9)
    assert np.allclose(xyz, np.stack([s.points for s in section.segments]), atol=1e-12)
    weights = section.node_weights()
    assert sum(weights.values()) == pytest.approx(sum(s.length for s in section.segments))


def test_quadratic_station_sections_carry_the_mid_side_nodes(laminates):
    geo = _geometry("2D-F-LC-0R")
    curved = kernel_mesh.quadratic_shell_mesh(kernel_mesh.shell_mesh(geo, h=0.25), geo)
    blade = BladeBuilder.from_shell_mesh(curved, geo, exclude=("tip_closure",)).build(
        by_label(curved, **laminates), FSDTModel())
    mesh = blade.mesh
    z = np.array([mesh.node_coordinates(n)[2] for n in mesh.node_ids])
    ids = np.asarray(mesh.node_ids)
    zk = float(blade.span_positions[1])
    section = blade.section(zk)
    assert set(section.nodes) == set(ids[np.abs(z - zk) <= 1e-9].tolist())
    assert all(s.mid_node is not None for s in section.segments)


def test_section_load_cuts_from_the_probe_match_the_plane_cuts(ribbed):
    from shell_fem.processing.static.results.section_loads import SectionLoadIntegrator

    _sm, blade = ribbed
    probed = SectionLoadIntegrator.from_blade(blade)
    plane = SectionLoadIntegrator(blade.mesh, blade.span_positions)
    for a, b in zip(probed._cut_nodes, plane._cut_nodes):
        assert np.array_equal(a, b)
    assert [[e.element_id for e in c] for c in probed._cut_elements] == \
        [[e.element_id for e in c] for c in plane._cut_elements]


def _bent_geometry():
    """A two-web blade whose axis bends flapwise (offset y = 0.03 z^2): the tangent leans 13 degrees at z = 4."""
    stations = [Station(float(z), 1.0, AIRFOIL, pitch_axis=0.3, offset=(0.0, 0.03 * float(z) ** 2))
                for z in np.linspace(0.0, 4.0, 9)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.003, pitch_axis=0.3, spar_cap_thickness=0.008,
                         shear_web_thickness=0.002, web_positions=(0.18, 0.48), span_interp="pchip",
                         trailing_edge="pinch")


@pytest.mark.skipif(not hasattr(kernel_mesh, "axis_directions"),
                    reason="needs the kernel's axis tangent for E (kernel decision 0044, v0.9.17)")
def test_wall_zero_degree_axis_is_the_kernels_frame_on_a_bent_blade(laminates):
    """Kernel decision 0044: E's e1 is the reference axis tangent projected onto the element. The builder
    takes that axis from the kernel, so each wall element's 0-degree direction is the kernel's e1, the
    direction the kernel's layer angles are measured from. A fixed +z is a different direction there."""
    geo = _bent_geometry()
    sm = kernel_mesh.shell_mesh(geo, h=0.2)
    axes = kernel_mesh.element_axes(sm, geo)
    blade = BladeBuilder.from_shell_mesh(sm, geo).build(by_label(sm, **laminates), FSDTModel())
    fixed = BladeBuilder.from_shell_mesh(sm, geo, material_axis=(0.0, 0.0, 1.0)).build(by_label(sm, **laminates),
                                                                                    FSDTModel())
    ours = {e.element_id: e for e in blade.mesh.shell_elements}
    theirs = {e.element_id: e for e in fixed.mesh.shell_elements}
    checked, turned = 0, 0.0
    for i, surface in enumerate(sm.surface):
        if surface not in ("skin", "web"):
            continue
        for eid in blade.source_elements[i]:
            assert np.allclose(ours[eid].frame[0], np.asarray(axes.e1)[i], atol=1e-9), (i, eid)
            turned = max(turned, float(np.degrees(np.arccos(min(1.0, abs(ours[eid].frame[0] @ theirs[eid].frame[0]))))))
            checked += 1
    assert checked >= sum(surface in ("skin", "web") for surface in sm.surface)
    assert turned > 5.0  # walls that face across the bend turn by the lean of the axis


def test_wall_zero_degree_axis_is_the_span_axis_on_a_straight_blade(laminates):
    """On a straight axis the kernel's axis is +z: the default and a given +z build the same model."""
    geo = _geometry("2D-F-LC-0R")
    sm = kernel_mesh.shell_mesh(geo, h=0.25)
    a = BladeBuilder.from_shell_mesh(sm, geo).build(by_label(sm, **laminates), FSDTModel())
    b = BladeBuilder.from_shell_mesh(sm, geo, material_axis=(0.0, 0.0, 1.0)).build(by_label(sm, **laminates), FSDTModel())
    for ea, eb in zip(a.mesh.shell_elements, b.mesh.shell_elements):
        assert np.array_equal(ea.frame, eb.frame)


@pytest.mark.parametrize("quadratic", [False, True])
@pytest.mark.parametrize("layered", [False, True])
def test_a_ply_drop_between_stations_takes_one_stations_stack(layered, quadratic):
    # The cap steps from 8 to 4 mm at mid-bay, between the stations at 1.6 and 2.4 m, and
    # turns from 0 to 30 degrees with it: the step in angle has no thickness check to stop it.
    def cap_ply(z):
        return (0.008, 0.0) if z < 2.0 else (0.004, 30.0)

    lib = create_default_library()
    glass, carbon = lib.get("E-glass/epoxy"), lib.get("T300/5208")
    stations = [Station(z, 1.0, AIRFOIL, pitch_axis=0.3) for z in (0.0, 4.0)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.003, pitch_axis=0.3, spar_cap_thickness=lambda z: cap_ply(z)[0],
                        shear_web_thickness=0.002, web_positions=(0.18, 0.48), trailing_edge="pinch")
    linear = kernel_mesh.shell_mesh(geo, h=0.3, zs=np.linspace(0.0, 4.0, 6))
    sm = kernel_mesh.quadratic_shell_mesh(linear, geo) if quadratic else linear

    def cap(z):
        t, angle = cap_ply(z)
        return Laminate.from_angles(carbon, [angle], t)

    skin, web = Laminate.from_angles(glass, [0], 0.003), Laminate.from_angles(glass, [45], 0.002)

    def laminate_for(keys, thicknesses, z):
        parts = [cap(z) if "cap" in k else web if "web" in k else skin for k in keys]
        return Laminate([p for part in parts for p in part.plies])

    builder = BladeBuilder.from_shell_mesh(sm, geo)
    blade = (builder.build_layered(laminate_for, FSDTModel()) if layered
             else builder.build(by_label(sm, skin=skin, web=web, cap=cap), FSDTModel()))
    seen = set()
    for i, eids in enumerate(blade.source_elements):
        if len(linear.layers[i]) < 2 or linear.surface[i] != "skin":
            continue
        t = linear.layer_thicknesses[i][0]
        ply = blade.mesh.element(eids[0]).laminate.plies[0]
        assert ply.thickness == pytest.approx(t, rel=1e-9)
        assert ply.angle == (0.0 if t > 0.006 else 30.0)
        seen.add(round(t, 6))
    assert seen == {0.008, 0.004}


def test_build_takes_the_medial_trailing_edge_bond(laminates):
    """Kernel decision 0030 (#160): on a medial trailing edge the bond's layers are the suction and the
    pressure skin, pressed into the section's thickness. ``build`` scales both skins' laminates, ply by ply,
    to the thickness the mesh gives the element, so the bond carries both skins' plies, the bottom skin turned
    over, and is exactly as thick as the kernel's bond element."""
    stations = [Station(0.0, 1.0, AIRFOIL, pitch_axis=0.3), Station(2.0, 1.0, AIRFOIL, pitch_axis=0.3)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.003, pitch_axis=0.3, spar_cap_thickness=0.008,
                        shear_web_thickness=0.002, web_positions=(0.18, 0.48), trailing_edge="medial")
    sm = kernel_mesh.shell_mesh(geo, h=0.1)
    bonds = [i for i, s in enumerate(sm.surface) if s == "trailing_edge_bond"]
    assert bonds
    blade = BladeBuilder.from_shell_mesh(sm, geo).build(by_label(sm, **laminates), FSDTModel())
    by_id = {e.element_id: e for e in blade.mesh.shell_elements}
    skin = laminates["skin"]
    for i in bonds:
        ids = blade.source_elements[i]
        assert ids
        # the element's own thickness, shared as the layers share the run's mean thickness
        shares = np.asarray(sm.layer_thicknesses[i]) / sum(sm.layer_thicknesses[i])
        assert len(sm.layers[i]) == 2 and "suction" in sm.layers[i][0] and "pressure" in sm.layers[i][1]
        for eid in ids:
            lam = by_id[eid].laminate
            assert lam.thickness == pytest.approx(sm.thickness[i], rel=1e-12)
            assert lam.thickness < 2 * skin.thickness  # pressed: the section is thinner than both skins
            angles = [p.angle for p in skin.plies]
            assert [p.angle for p in lam.plies] == [-a for a in reversed(angles)] + angles
            for t, part in zip(shares * sm.thickness[i], (lam.plies[:len(angles)][::-1], lam.plies[len(angles):])):
                assert sum(p.thickness for p in part) == pytest.approx(t, rel=1e-12)
                assert [p.thickness / t for p in part] == pytest.approx([p.thickness / skin.thickness for p in skin.plies])
