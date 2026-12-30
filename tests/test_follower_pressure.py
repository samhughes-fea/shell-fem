"""Follower pressure: force along the current normal, its load stiffness, and two closed forms."""

import warnings

import numpy as np
import pytest

from laminate_constitutive_model import CLPTModel, FSDTModel, Laminate
from shell_fem import (DOF, ArcLengthRunner, BoundaryConditions, FEAMesh, GeometricNonlinearRunner, linear_buckling,
                       LinearBucklingRunner, LoadCase, solid_block)
from shell_fem.pre_processing.mesh_library.builders import CylindricalPanelBuilder
from shell_fem.processing.nonlinear import NonlinearState
from shell_fem.processing import AssembleFollowerPressure, without_pressure
from shell_fem.processing.static.operations.assembly import AssembleLoadVector
from shell_fem.verification.shell_benchmarks import isotropic_laminate

ELEMENTS = ("quad4", "tri3", "quad8_curved", "tri6", "quad4_curved", "quad4_dkq", "tri3_dkt", "quad8")


def _panel(element):
    kinematics = CLPTModel() if "dk" in element else FSDTModel()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # flat Quad8 on a curved panel warns
        return CylindricalPanelBuilder(2.0, 1.0, 2, 3, 0.0, 60.0, element=element).build(
            isotropic_laminate(1.0e3, 0.3, 0.05), kinematics)


@pytest.mark.parametrize("element", ELEMENTS)
def test_load_stiffness_is_the_derivative_of_the_follower_force(element):
    mesh = _panel(element)
    follower = AssembleFollowerPressure(mesh, LoadCase().add_pressure(lambda x: 1.0 + 0.3 * x[0]))
    state = NonlinearState.undeformed(mesh)
    state.u = 0.1 * np.random.default_rng(0).normal(size=state.u.shape)
    _, K = follower.run(state)
    K = K.toarray()
    h = 1e-6
    for j in mesh.standard_dof_indices()[:, :3].ravel():
        e = np.zeros(mesh.n_dof)
        e[j] = h
        plus, minus = state.copy(), state.copy()
        plus.apply(e)
        minus.apply(-e)
        column = (follower.run(plus, False)[0] - follower.run(minus, False)[0]) / (2 * h)
        assert np.allclose(K[:, j], column, rtol=0, atol=1e-6 * np.abs(K).max())
    assert not np.allclose(K, K.T)  # unsymmetric element by element


@pytest.mark.parametrize("element", ELEMENTS[:-1])
def test_on_the_undeformed_mesh_the_follower_force_is_the_dead_pressure_load(element):
    """Flat Quad8 is left out: it integrates the dead pressure on its projected plane."""
    mesh = _panel(element)
    load = LoadCase().add_pressure(lambda x: 1.0 + 0.3 * x[0])
    f, _ = AssembleFollowerPressure(mesh, load).run(NonlinearState.undeformed(mesh), tangent=False)
    dead = AssembleLoadVector(mesh).run(load)
    translations = mesh.standard_dof_indices()[:, :3].ravel()
    assert np.allclose(f[translations], dead[translations], rtol=0, atol=1e-12 * np.abs(dead).max())
    assert not np.any(AssembleLoadVector(mesh).run(without_pressure(load)))


def _ring(element, n, R=1.0, h=0.01, E=1.0e6):
    """A thin ring as a short closed cylinder about x, held to plane, inextensible-free motion in y-z."""
    mesh = CylindricalPanelBuilder(R, 0.05, 1, n, 0.0, 360.0, element=element).build_named(
        isotropic_laminate(E, 0.0, h), FSDTModel()).mesh
    bcs = BoundaryConditions().fix(mesh.node_ids, [DOF.UX, DOF.RY, DOF.RZ])
    bcs.fix([mesh.closest_node((0.0, R, 0.0)), mesh.closest_node((0.0, -R, 0.0))], [DOF.UZ])
    bcs.fix([mesh.closest_node((0.0, 0.0, R))], [DOF.UY])
    return mesh, bcs


def test_ring_under_external_follower_pressure_buckles_at_three_EI_over_R_cubed():
    R, h, E = 1.0, 0.01, 1.0e6
    mesh, bcs = _ring("quad8_curved", 24, R, h, E)
    p_cr = 3.0 * E * h**3 / 12.0 / R**3  # per unit length, nu = 0
    load = LoadCase("external").add_pressure(-p_cr)  # normals point outward
    results = ArcLengthRunner(mesh, bcs, load, initial_load_factor=0.2, max_load_factor=1.6, max_arc=1.0,
                              pressure="follower").execute().get_results()
    first = results.bifurcations[0]
    assert first.load_factor == pytest.approx(1.0, rel=0.02)
    assert not results.limit_points
    # a dead (fixed-direction) pressure is stiffer, and matches linear buckling
    dead = ArcLengthRunner(mesh, bcs, load, initial_load_factor=0.2, max_load_factor=1.6,
                           max_arc=1.0).execute().get_results()
    linear = LinearBucklingRunner(mesh, bcs, load).execute().get_results().critical_load_factor
    assert dead.bifurcations[0].load_factor == pytest.approx(linear, rel=0.01)
    assert linear > 1.05


def test_dead_pressure_buckling_depends_on_how_the_ring_is_held():
    """4 EI / R^3 with symmetry on a quarter, 36/11 held at three points: a dead pressure works in a rotation."""
    R, h, E = 1.0, 0.01, 1.0e6
    load = LoadCase().add_pressure(-E * h**3 / 12.0 / R**3)
    whole = LinearBucklingRunner(*_ring("quad8_curved", 24, R, h, E), load).execute().get_results()
    assert whole.critical_load_factor == pytest.approx(36.0 / 11.0, rel=2e-3)
    quarter = CylindricalPanelBuilder(R, 0.05, 1, 6, 0.0, 90.0).build_named(isotropic_laminate(E, 0.0, h), FSDTModel())
    bcs = BoundaryConditions().fix(quarter.mesh.node_ids, [DOF.UX, DOF.RY, DOF.RZ])
    bcs.fix(quarter.nodes("phi0"), [DOF.UZ, DOF.RX]).fix(quarter.nodes("phi1"), [DOF.UY, DOF.RX])
    held = LinearBucklingRunner(quarter.mesh, bcs, load).execute().get_results()
    assert held.critical_load_factor == pytest.approx(4.0, rel=2e-3)


@pytest.mark.parametrize("element, n", [("quad8_curved", 16), ("quad4", 48)])
def test_pressurised_cylinder_matches_the_membrane_closed_form(element, n):
    """Hoop stretch s = r / R of a ring under internal pressure, x = p R / (E h), at 2% strain.

    Quad4 (linear corotational strain): follower s - 1 = x / (1 - x), dead s - 1 = x.
    Curved Quad8 (second-order membrane strains, a St Venant-Kirchhoff membrane):
    follower s^2 = 1 + 2 x, dead s (s^2 - 1) / 2 = x.
    """
    R, h, E = 1.0, 0.01, 1.0e6
    mesh, bcs = _ring(element, n, R, h, E)
    x = 0.02
    load = LoadCase("internal").add_pressure(x * E * h / R)
    if element == "quad4":
        expected = {"follower": x / (1.0 - x), "dead": x}
    else:
        dead_s = np.roots([0.5, 0.0, -0.5, -x])
        expected = {"follower": np.sqrt(1.0 + 2.0 * x) - 1.0, "dead": float(dead_s[np.isreal(dead_s)].real.max()) - 1.0}
    for mode, strain in expected.items():
        results = GeometricNonlinearRunner(mesh, bcs, load, n_steps=4, pressure=mode).execute().get_results()
        radius = np.linalg.norm(results.final.positions[:, 1:], axis=1)
        assert radius.mean() / R - 1.0 == pytest.approx(strain, rel=5e-3)
        assert radius.std() < 1e-4 * R
    assert expected["follower"] > expected["dead"]


def test_follower_reactions_vanish_where_nothing_holds_the_ring():
    """The pressure on a closed ring is self-equilibrated: only round-off reaches the free DOFs and supports."""
    mesh, bcs = _ring("quad4", 24)
    load = LoadCase().add_pressure(1.0e2)
    results = GeometricNonlinearRunner(mesh, bcs, load, n_steps=2, pressure="follower").execute().get_results()
    held = {mesh.dof_index(node, dof) for node, dof in bcs.numeric_prescribed()}
    in_plane = [mesh.dof_index(node, dof) for node in mesh.node_ids for dof in (DOF.UY, DOF.UZ)]
    free = [i for i in in_plane if i not in held]
    scale = 1.0e2 * 2.0 * np.pi * 0.05 / len(mesh.node_ids)  # nodal share of the pressure force
    assert np.abs(results.final.reactions[free]).max() < 1e-5 * scale
    supports = [i for i in in_plane if i in held]
    assert np.abs(results.final.reactions[supports]).max() < 1e-5 * scale


# ------------------------------------------------------------------ linear buckling
TUBE = dict(R=0.1, h=0.01, E=70.0e9, nu=0.3)


def _tube(length, n_span, element="quad8_curved", n_hoop=12):
    """A tube along x clamped at x = 0 and open at the other end, under unit outside pressure."""
    named = CylindricalPanelBuilder(TUBE["R"], length, n_span, n_hoop, 0.0, 360.0, element=element).build_named(
        isotropic_laminate(TUBE["E"], TUBE["nu"], TUBE["h"]), FSDTModel())
    mesh = named.mesh
    bcs = BoundaryConditions().fix([n for n in mesh.node_ids if abs(mesh.node_coordinates(n)[0]) < 1e-9], range(6))
    return mesh, bcs, LoadCase().add_pressure(-1.0)


def _factor(mesh, bcs, load, **options):
    return LinearBucklingRunner(mesh, bcs, load, n_modes=1, **options).execute().get_results().critical_load_factor


@pytest.mark.parametrize("element, n", [("quad8_curved", 24), ("quad4", 96), ("tri6", 24)])
def test_linear_buckling_of_a_ring_under_follower_pressure(element, n):
    """3 EI / R^3 however the ring is held, where the dead pressure gives 36/11 at these supports."""
    R, h, E = 1.0, 0.01, 1.0e6
    mesh, bcs = _ring(element, n, R, h, E)
    load = LoadCase().add_pressure(-E * h**3 / 12.0 / R**3)
    assert _factor(mesh, bcs, load, pressure="follower") == pytest.approx(3.0, rel=5e-3)
    assert _factor(mesh, bcs, load) == pytest.approx(36.0 / 11.0, rel=5e-3)


def test_dead_pressure_twists_a_long_tube_and_follower_pressure_does_not():
    """Bug log SO-011. Dead: G J (pi / 2 L)^2 = 2 p A, the work of p on the enclosed area as the section turns.
    Follower: the wall flattens, near 3 E I / (1 - nu^2) R^3 of a long tube."""
    R, h, E, nu = TUBE["R"], TUBE["h"], TUBE["E"], TUBE["nu"]
    length = 4.0
    mesh, bcs, load = _tube(length, 16)
    twist = E / (2.0 * (1.0 + nu)) * 2.0 * np.pi * R**3 * h * (np.pi / (2.0 * length)) ** 2 / (2.0 * np.pi * R**2)
    flatten = 3.0 * E * h**3 / 12.0 / (1.0 - nu**2) / R**3
    assert _factor(mesh, bcs, load) == pytest.approx(twist, rel=0.01)
    assert _factor(mesh, bcs, load, pressure="follower") == pytest.approx(flatten, rel=0.03)


def test_load_stiffness_takes_back_the_work_of_a_dead_pressure_in_a_turn():
    """Turned about its axis, a closed section under unit outside pressure does 2 A per unit length: K_p holds that."""
    mesh, _, load = _tube(0.5, 4, n_hoop=24)
    turn = np.zeros(mesh.n_dof)
    for node in mesh.node_ids:
        _, y, z = mesh.node_coordinates(node)
        turn[mesh.dof_index(node, DOF.UY)], turn[mesh.dof_index(node, DOF.UZ)] = -z, y
    K_p = AssembleFollowerPressure(mesh, load).run(NonlinearState.undeformed(mesh))[1]
    assert turn @ (K_p @ turn) == pytest.approx(-2.0 * np.pi * TUBE["R"] ** 2 * 0.5, rel=1e-3)


def _filled_box(length=4.0, a=0.1, skin=1.0e-3, n=4, n_span=12):
    """A square box of Quad4 skins on the faces of a solid Hex8 foam core, clamped at x = 0; also the skins' ids."""
    mesh = FEAMesh()
    solid_block(mesh, isotropic_laminate(130.0e6, 0.3, a), length, a, n_span, n, elements_per_ply=n)
    xyz = np.array([mesh.node_coordinates(i) for i in mesh.node_ids])
    low = xyz.min(axis=0)
    at = {tuple(np.rint((x - low) / (length / n_span, a / n, a / n)).astype(int)): i for i, x in zip(mesh.node_ids, xyz)}
    ring = ([(j, 0) for j in range(n)] + [(n, k) for k in range(n)] + [(j, n) for j in range(n, 0, -1)]
            + [(0, k) for k in range(n, 0, -1)])
    laminate = Laminate(isotropic_laminate(TUBE["E"], TUBE["nu"], skin).plies, "skin", offset=0.5 * skin)
    first = max(e.element_id for e in mesh.elements) + 1
    skins = []
    for i in range(n_span):
        for p, q in zip(ring, ring[1:] + ring[:1]):  # e_x x (q - p) points inward, so this order points outward
            skins.append(first + len(skins))
            mesh.add_element(skins[-1], [at[(i, *p)], at[(i, *q)], at[(i + 1, *q)], at[(i + 1, *p)]], laminate,
                             FSDTModel(), "quad4")
    return mesh, BoundaryConditions().fix([v for k, v in at.items() if k[0] == 0], range(6)), skins


def test_follower_pressure_on_the_skins_of_a_solid_foam_core():
    """The twisting mode of the dead load (G J from the skin and the core) is there with a foam core and goes with the option."""
    a, skin, length = 0.1, 1.0e-3, 4.0
    mesh, bcs, skins = _filled_box(length, a, skin)
    normals = np.array([mesh.element(e).frame[2] for e in skins])
    centres = np.array([mesh.element(e).centroid for e in skins])
    assert np.all(np.einsum("ij,ij->i", normals, centres - centres.mean(axis=0) * (0, 1, 1) - centres * (1, 0, 0)) > 0.0)
    load = LoadCase().add_pressure(-1.0, skins)
    GJ = TUBE["E"] / 2.6 * (a + skin) ** 3 * skin + 0.1406 * 130.0e6 / 2.6 * a**4
    twist = GJ * (np.pi / (2.0 * length)) ** 2 / (2.0 * a**2)
    dead = _factor(mesh, bcs, load)
    assert dead == pytest.approx(twist, rel=0.05)
    assert _factor(mesh, bcs, load, pressure="follower") > 2.0 * dead
    with pytest.raises(NotImplementedError, match="layered solid"):
        _factor(mesh, bcs, LoadCase().add_pressure(-1.0), pressure="follower")


def test_the_options_of_linear_buckling():
    mesh, bcs, load = _tube(1.0, 4)
    dead, follower = (_factor(mesh, bcs, load, pressure=p) for p in ("dead", "follower"))
    assert abs(follower / dead - 1.0) > 0.1
    assert _factor(mesh, bcs, load) == pytest.approx(dead, rel=1e-9)
    assert linear_buckling(mesh, bcs, load).load_factors[0] == pytest.approx(dead, rel=1e-9)
    assert linear_buckling(mesh, bcs, load, pressure="follower").load_factors[0] == pytest.approx(follower, rel=1e-9)
    pull = LoadCase().add_nodal_load(mesh.node_ids[-1], DOF.UX, -1.0)  # no pressure: the option changes nothing
    assert _factor(mesh, bcs, pull, pressure="follower") == pytest.approx(_factor(mesh, bcs, pull), rel=1e-9)
    with pytest.raises(ValueError, match="dead"):
        LinearBucklingRunner(mesh, bcs, load, pressure="live")


@pytest.mark.parametrize("element", ["quad8_curved", "quad4"])
def test_the_symmetric_part_is_a_close_lower_bound_on_an_open_tube(element):
    """At the open end K_p is not symmetric; the full problem's lowest factor is just above the symmetric one's."""
    from scipy.sparse.linalg import LinearOperator, eigs, splu
    from shell_fem.processing import AssembleGeometricStiffness, ConstraintEliminator, GlobalAssembler

    mesh, bcs, load = _tube(1.0, 8, element, 12 if element == "quad8_curved" else 24)
    results = LinearBucklingRunner(mesh, bcs, load, n_modes=1, pressure="follower").execute().get_results()
    T, _ = ConstraintEliminator().build(mesh, bcs)
    K = (T.T @ GlobalAssembler().assemble_stiffness(mesh, bcs) @ T).tocsc()
    K_p = AssembleFollowerPressure(mesh, load).run(NonlinearState.undeformed(mesh))[1]
    G = T.T @ (AssembleGeometricStiffness(mesh).run(results.reference).K_g - K_p) @ T
    solve = splu(K).solve
    mu = eigs(LinearOperator(K.shape, matvec=lambda x: -solve(G @ x), dtype=float), k=2, which="LR")[0]
    full = 1.0 / mu.real.max()
    assert np.abs(mu.imag).max() < 1e-6 * mu.real.max()
    assert results.critical_load_factor <= full * (1.0 + 1e-8)
    assert results.critical_load_factor == pytest.approx(full, rel=2e-3)


def _box_on_springs(springs, triangles=False, slant=0, length=4.0, a=0.2, b=0.05, skin=2.0e-3, n_span=16, ny=8, nz=2):
    """An a x b box of Quad4 skins clamped at x = 0; with springs, a 130 MPa foam as springs across b.

    ``triangles`` splits every third quad into two Tri3. ``slant`` ties each node to one that many elements along the
    width on the opposite face, so the springs run at an angle. Returns the mesh, the supports, an assembler that adds
    the springs to K, and their geometric stiffness.
    """
    from scipy.sparse import coo_matrix
    from shell_fem.processing import GlobalAssembler

    mesh, at, laminate = FEAMesh(), {}, isotropic_laminate(TUBE["E"], TUBE["nu"], skin)
    ring = ([(j, 0) for j in range(ny)] + [(ny, k) for k in range(nz)] + [(j, nz) for j in range(ny, 0, -1)]
            + [(0, k) for k in range(nz, 0, -1)])
    for i in range(n_span + 1):
        for j, k in ring:
            at[i, j, k] = len(at) + 1
            mesh.add_node(at[i, j, k], (length * i / n_span, a * (j / ny - 0.5), b * (k / nz - 0.5)))
    for i in range(n_span):
        for s, (p, q) in enumerate(zip(ring, ring[1:] + ring[:1])):
            quad = [at[(i, *p)], at[(i, *q)], at[(i + 1, *q)], at[(i + 1, *p)]]
            for nodes in ([quad[:3], quad[:1] + quad[2:]] if triangles and (i + s) % 3 == 0 else [quad]):
                mesh.add_element(len(mesh.elements) + 1, nodes, laminate, FSDTModel(), "quad4" if len(nodes) == 4 else "tri3")
    pairs = []  # (end p, end q, unit vector from p to q, length, stiffness)
    for i in range(n_span + 1):
        for j in range(1, ny) if springs else ():
            for step in {slant, -slant}:
                if 0 < j + step < ny:
                    p, q = at[i, j, 0], at[i, j + step, nz]
                    d = np.subtract(mesh.node_coordinates(q), mesh.node_coordinates(p))
                    size, area = np.linalg.norm(d), (0.5 if i in (0, n_span) else 1.0) * length / n_span * a / ny
                    pairs.append((p, q, d / size, size, area * 130.0e6 / size))

    def between_ends(blocks):
        rows, cols, data = [], [], []
        for (p, q, *_), block in zip(pairs, blocks):
            ends = [mesh.dof_index(n, k) for n in (p, q) for k in range(3)]
            rows += np.repeat(ends, 6).tolist()
            cols += np.tile(ends, 6).tolist()
            data += np.kron([[1.0, -1.0], [-1.0, 1.0]], block).ravel().tolist()
        return coo_matrix((data, (rows, cols)), shape=(mesh.n_dof, mesh.n_dof)).tocsr()

    class WithSprings(GlobalAssembler):
        def assemble_stiffness(self, mesh, bcs=None):
            return super().assemble_stiffness(mesh, bcs) + between_ends([k * np.outer(d, d) for *_, d, _, k in pairs])

    def geometric(reference):
        """N/L (I - d d^T) between the ends of each spring, N = k d . (u_q - u_p) its tension."""
        u = {n: reference.node_displacement(n)[:3] for pair in pairs for n in pair[:2]}
        return between_ends([k * (d @ (u[q] - u[p])) / size * (np.eye(3) - np.outer(d, d)) for p, q, d, size, k in pairs])

    return mesh, BoundaryConditions().fix([v for k, v in at.items() if k[0] == 0], range(6)), WithSprings(), geometric


@pytest.mark.parametrize("triangles", [False, True], ids=["quads", "mixed"])
@pytest.mark.parametrize("pressure", ["dead", "follower"])
def test_springs_across_a_box_need_their_geometric_stiffness(pressure, triangles):
    """The first mode moves the box as a whole, so springs across it must not change its factor.

    They carry about three quarters of the pressure. With their N/L in K_g the factor is the empty box's; without it,
    the prestress is out of balance and the factor is far too high.
    """
    load = LoadCase().add_pressure(-1.0)
    mesh, bcs, _, _ = _box_on_springs(False, triangles)
    empty = _factor(mesh, bcs, load, pressure=pressure)
    mesh, bcs, assembler, geometric = _box_on_springs(True, triangles)
    sprung = _factor(mesh, bcs, load, pressure=pressure, assembler=assembler, extra_geometric_stiffness=geometric)
    assert sprung == pytest.approx(empty, rel=2e-3)
    assert _factor(mesh, bcs, load, pressure=pressure, assembler=assembler) > 1.1 * sprung


def test_springs_at_an_angle_need_their_geometric_stiffness():
    """The same under the dead load, with crossed springs that also stretch across the width."""
    load = LoadCase().add_pressure(-1.0)
    mesh, bcs, _, _ = _box_on_springs(False)
    empty = _factor(mesh, bcs, load)
    mesh, bcs, assembler, geometric = _box_on_springs(True, slant=1)
    assert _factor(mesh, bcs, load, assembler=assembler, extra_geometric_stiffness=geometric) == pytest.approx(empty, rel=0.01)
    assert _factor(mesh, bcs, load, assembler=assembler) > 1.1 * empty


def test_load_stiffness_on_a_mesh_of_quads_and_triangles():
    """SO-012: element types with different numbers of nodes in one mesh; force and stiffness against differences."""
    mesh, _, _, _ = _box_on_springs(False, True, n_span=3, ny=2)
    assert {len(e.node_ids) for e in mesh.elements} == {3, 4}
    load = LoadCase().add_pressure(lambda x: 1.0 + 0.3 * x[0])
    follower, state = AssembleFollowerPressure(mesh, load), NonlinearState.undeformed(mesh)
    f, K_p = follower.run(state)
    assert np.allclose(f, AssembleLoadVector(mesh).run(load), atol=1e-12)
    du = np.zeros(mesh.n_dof)
    du[mesh.standard_dof_indices()[:, :3].ravel()] = 1e-6 * np.random.default_rng(0).normal(size=3 * len(mesh.node_ids))
    plus, minus = state.copy(), state.copy()
    plus.apply(du)
    minus.apply(-du)
    change = 0.5 * (follower.run(plus, tangent=False)[0] - follower.run(minus, tangent=False)[0])
    assert np.allclose(K_p @ du, change, atol=1e-6 * np.abs(change).max())


def test_blade_runner_passes_the_buckling_options_on():
    from types import SimpleNamespace
    from shell_fem.simulation_runner import BladeStaticRunner

    mesh, bcs, load = _tube(1.0, 4)
    blade = SimpleNamespace(mesh=mesh, nodes=lambda name: bcs_nodes)
    bcs_nodes = [n for n in mesh.node_ids if abs(mesh.node_coordinates(n)[0]) < 1e-9]
    load.name = "sea"

    def factor(**options):
        results = BladeStaticRunner(blade, load, bcs=bcs, buckling_modes=1, **options).execute().get_results()
        return results["sea"].buckling.critical_load_factor

    assert factor() == pytest.approx(_factor(mesh, bcs, load), rel=1e-9)
    follower = _factor(mesh, bcs, load, pressure="follower")
    assert factor(buckling_pressure="follower") == pytest.approx(follower, rel=1e-9)
    seen = []

    def nothing(reference):
        seen.append(reference)
        return np.zeros((mesh.n_dof, mesh.n_dof))

    assert factor(buckling_pressure="follower", buckling_extra_geometric_stiffness=nothing) == pytest.approx(follower, rel=1e-9)
    assert len(seen) == 1
    with pytest.raises(ValueError, match="buckling_pressure"):
        factor(buckling_pressure="live")


def test_extra_geometric_stiffness_must_fit_the_mesh():
    mesh, bcs, load = _tube(1.0, 4)
    with pytest.raises(ValueError, match="extra_geometric_stiffness must return"):
        _factor(mesh, bcs, load, extra_geometric_stiffness=lambda reference: np.zeros((3, 3)))
