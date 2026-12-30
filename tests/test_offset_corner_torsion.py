"""Torsion of closed sections whose laminates are offset from the nodes, against a solid section (bug log SO-006).

A slice one element long, free to warp, gives the shell's GJ. The reference is the
Saint-Venant warping problem of the solid cross-section on quadratic elements, within
0.1% of its converged value. The numbers record a known limit: they are too low.
"""

import numpy as np
import pytest

from laminate_constitutive_model import CLPTModel, FSDTModel, Laminate, integrate_abd

from shell_fem import BoundaryConditions, FEAMesh
from shell_fem.processing.static import ConstraintEliminator, GlobalAssembler
from shell_fem.verification.shell_benchmarks import isotropic_laminate

sparse = pytest.importorskip("scipy.sparse")
splu = pytest.importorskip("scipy.sparse.linalg").splu


# ------------------------------------------------------------------ the solid section
def _grid(breaks, h=0.04):
    """Two cells across every layer; long gaps graded towards both ends."""
    breaks = np.unique(np.round(breaks, 12))
    points = [breaks[:1]]
    for a, b in zip(breaks[:-1], breaks[1:]):
        if b - a < 0.05:
            points.append(np.linspace(a, b, 3)[1:])
        else:
            s = np.linspace(-1.0, 1.0, max(8, int((b - a) / h)) + 1)
            points.append((a + (b - a) * (np.tanh(2.2 * s) / np.tanh(2.2) + 1.0) / 2.0)[1:])
    return np.concatenate(points)


def solid_gj(x_breaks, y_breaks, shear_modulus):
    """GJ of the section with G = ``shear_modulus(x, y)`` (zero outside it)."""
    X, Y = _grid(x_breaks), _grid(y_breaks)
    i, j = (a.ravel() for a in np.meshgrid(np.arange(X.size - 1), np.arange(Y.size - 1), indexing="ij"))
    cx, cy = 0.5 * (X[i] + X[i + 1]), 0.5 * (Y[j] + Y[j + 1])
    G = shear_modulus(cx, cy)
    i, j, cx, cy, G = (a[G > 0.0] for a in (i, j, cx, cy, G))
    columns = 2 * Y.size - 1
    dofs = np.stack([(2 * i + a) * columns + 2 * j + b for a in range(3) for b in range(3)], axis=1)
    x, y = (np.stack([v[k], 0.5 * (v[k] + v[k + 1]), v[k + 1]], axis=1) for v, k in ((X, i), (Y, j)))
    return _warping_gj(np.stack([np.repeat(x, 3, axis=1), np.tile(y, 3)], axis=2), dofs, G)


def _warping_gj(xy, dofs, G):
    """Saint-Venant GJ on 9-node elements: node positions ``xy`` (n, 9, 2), node numbers and shear moduli."""
    used, dofs = np.unique(dofs, return_inverse=True)
    dofs = dofs.reshape(-1, 9)
    points, weights = np.polynomial.legendre.leggauss(3)
    K, F, polar = np.zeros((G.size, 9, 9)), np.zeros((G.size, 9)), 0.0
    for a, wa in zip(points, weights):
        for b, wb in zip(points, weights):
            Na, Nb = (np.array([s * (s - 1) / 2, 1 - s * s, s * (s + 1) / 2]) for s in (a, b))
            Da, Db = (np.array([s - 0.5, -2 * s, s + 0.5]) for s in (a, b))
            dN = np.array([np.kron(Da, Nb), np.kron(Na, Db)])
            J = np.einsum("kn,end->ekd", dN, xy)
            B = np.einsum("ekl,ln->ekn", np.linalg.inv(J), dN)
            x, y = np.einsum("n,end->de", np.kron(Na, Nb), xy)
            c = G * np.abs(np.linalg.det(J)) * wa * wb
            K += np.einsum("e,eki,ekj->eij", c, B, B)
            F += (c * y)[:, None] * B[:, 0] - (c * x)[:, None] * B[:, 1]
            polar += np.sum(c * (x * x + y * y))
    n = used.size
    A = sparse.csc_matrix((K.ravel(), (np.repeat(dofs, 9, axis=1).ravel(), np.tile(dofs, 9).ravel())), shape=(n, n))
    f = np.bincount(dofs.ravel(), F.ravel(), n)
    return polar - f[1:] @ splu(A[1:, 1:]).solve(f[1:])


# ------------------------------------------------------------------ the shell slice
def slice_gj(walls, h, element="quad4", kinematics=None, dz=0.05, directors=None, foam=None, springs=0.0, **options):
    """GJ of straight ``walls`` (start, end, laminate, normal) under unit twist rate, free to warp.

    ``directors(point)`` gives the shell normal shared by the elements at a node. ``foam`` = (x lines, half height,
    shear modulus) fills the section with Hex8 between those lines, on the walls' nodes. ``springs`` is the stiffness
    of a spring in y, stretching only, between each pair of nodes at (x, y) and (x, -y).
    """
    mesh, ids = FEAMesh(), {}

    def node(p, z):
        key = (round(p[0], 9), round(p[1], 9), z)
        if key not in ids:
            ids[key] = len(ids) + 1
            mesh.add_node(ids[key], key)
        return ids[key]

    count = 0
    for start, end, laminate, normal in walls:
        start, end = np.array(start, float), np.array(end, float)
        points = np.linspace(start, end, int(np.ceil(np.linalg.norm(end - start) / h - 1e-9)) + 1)
        for u, v in zip(points[:-1], points[1:]):
            d = v - u
            if d[1] * normal[0] - d[0] * normal[1] < 0.0:        # the element normal is d x e_z
                u, v = v, u
            count += 1
            if directors is not None:
                options["directors"] = [directors(p) for p in (u, v, v, u)]
            nodes = [node(u, 0.0), node(v, 0.0), node(v, dz), node(u, dz)]
            if element.startswith("quad8"):                       # mid-side nodes on straight edges
                mid = 0.5 * (u + v)
                nodes += [node(mid, 0.0), node(v, 0.5 * dz), node(mid, dz), node(u, 0.5 * dz)]
            mesh.add_element(count, nodes, laminate,
                             kinematics or FSDTModel(), element, material_axis=(0.0, 0.0, 1.0), **options)
    on_walls = set(ids)
    if foam is not None:
        lines, half, modulus = foam
        x = np.unique(np.round(np.concatenate([np.linspace(p, q, int(np.ceil((q - p) / h - 1e-9)) + 1)
                                               for p, q in zip(lines[:-1], lines[1:])]), 9))
        y = np.linspace(-half, half, int(np.ceil(2.0 * half / h - 1e-9)) + 1)
        block = isotropic_laminate(2.6 * modulus, 0.3, dz)
        for p, q in zip(x[:-1], x[1:]):
            for u, v in zip(y[:-1], y[1:]):
                count += 1
                mesh.add_solid(count, [node(c, z) for z in (0.0, dz) for c in ((p, u), (q, u), (q, v), (p, v))], block)
    bcs = BoundaryConditions()
    ends = [(x, y, ids[x, y, 0.0], ids[x, y, dz]) for x, y, z in ids if z == 0.0]
    for x, y, low, high in ends:                                  # the far end repeats the near one, turned by dz
        for dof, turn in enumerate((-dz * y, dz * x, 0.0, 0.0, 0.0, dz)):
            if dof < 3 or (x, y, 0.0) in on_walls:
                bcs.add_constraint((high, dof), [((low, dof), 1.0)], turn)
        if (x, y, 0.0) not in on_walls:                           # the foam's own nodes do not rotate
            bcs.fix([low, high], [3, 4, 5])
    x0, y0, first, _ = ends[0]
    other = max(ends, key=lambda end: abs(end[0] - x0))[2]
    bcs.fix([first], [0, 1, 2]).fix([other], [1])
    K = GlobalAssembler().assemble_stiffness(mesh, bcs)
    if springs:
        pairs = np.array([(mesh.dof_index(i, 1), mesh.dof_index(ids[x, -y, z], 1)) for (x, y, z), i in ids.items()
                          if y > 0.0 and (x, -y, z) in ids])
        low, high = pairs.T
        one = np.full(len(pairs), springs)
        K = K + sparse.coo_matrix((np.concatenate([one, one, -one, -one]),
                                   (np.concatenate([low, high, low, high]), np.concatenate([low, high, high, low]))), K.shape).tocsr()
    T, g = ConstraintEliminator().build(mesh, bcs)
    U = T @ splu((T.T @ K @ T).tocsc()).solve(-(T.T @ (K @ g))) + g
    return float(U @ (K @ U)) / dz


def _ply(E, nu, t):
    return isotropic_laminate(E, nu, t).plies[0]


# ------------------------------------------------------------------ three-cell sandwich box
WIDTH, HEIGHT, WEB = 2.0, 0.5, 0.35
FACE, CORE = (22.0e9, 0.25), (140.0e6, 0.32)
SKIN, WEB_SKIN, WEB_CORE = 3.0e-3, 2.0e-3, 20.0e-3


def _sandwich(face, core, offset=0.0):
    return Laminate([_ply(*FACE, face), _ply(*CORE, core), _ply(*FACE, face)], "sandwich", offset=offset)


def sandwich_box(core, depth):
    """Walls of the box with its nodes ``depth`` (fraction of the wall) inside the outer face."""
    t = core + 2 * SKIN
    a, b = WIDTH / 2 - depth * t, HEIGHT / 2 - depth * t
    wall, web = _sandwich(SKIN, core, (0.5 - depth) * t), _sandwich(WEB_SKIN, WEB_CORE)
    xs = (-a, -WEB, WEB, a)
    walls = [((p, s * b), (q, s * b), wall, (0, -s)) for p, q in zip(xs[:-1], xs[1:]) for s in (-1, 1)]
    walls += [((s * a, -b), (s * a, b), wall, (-s, 0)) for s in (-1, 1)]
    return walls + [((s * WEB, -b), (s * WEB, b), web, (1, 0)) for s in (-1, 1)]


@pytest.fixture(scope="module")
def solid_box():
    core, (Gf, Gc) = 0.040, (E / (2 * (1 + nu)) for E, nu in (FACE, CORE))
    layers = (0.0, SKIN, SKIN + core, 2 * SKIN + core)

    def G(x, y):
        depth, web = np.minimum(WIDTH / 2 - abs(x), HEIGHT / 2 - abs(y)), abs(abs(x) - WEB)
        inside = np.where(web < WEB_CORE / 2, Gc, np.where(web < WEB_CORE / 2 + WEB_SKIN, Gf, 0.0))
        return np.select([depth < d for d in layers[1:]], [Gf, Gc, Gf], inside)

    webs = [WEB + s * d for s in (-1, 1) for d in (WEB_CORE / 2, WEB_CORE / 2 + WEB_SKIN)]
    return solid_gj([s * v for s in (-1, 1) for v in [WIDTH / 2 - d for d in layers] + webs],
                    [s * (HEIGHT / 2 - d) for s in (-1, 1) for d in layers], G)


def test_the_solid_section_has_the_gj_of_a_square_bar():
    a = 0.1
    assert solid_gj([-a / 2, a / 2], [-a / 2, a / 2], lambda x, y: np.ones(x.size)) == pytest.approx(0.140577 * a ** 4, rel=5e-4)  # eight cells across


def test_mid_plane_nodes_give_the_solid_sections_torsion_stiffness(solid_box):
    """The remedy for SO-006 on balanced walls: within 0.7%, on a coarse or a fine mesh, with either shear stiffness."""
    for h in (0.25, 0.025):
        for shear in (5.0 / 6.0, "equilibrium"):
            ratio = slice_gj(sandwich_box(0.040, 0.5), h, kinematics=FSDTModel(shear)) / solid_box
            assert 0.993 < ratio < 1.0


@pytest.mark.parametrize("h, element, kinematics, error", [
    (0.5, "quad4", FSDTModel(), -0.049),
    (0.1, "quad4", FSDTModel(), -0.060),
    (0.025, "quad4", FSDTModel(), -0.068),                        # refining makes it worse
    (0.025, "quad4", FSDTModel("equilibrium"), -0.146),
    (0.25, "quad4_dkq", CLPTModel(), -0.041),                     # no transverse shear: the overlap alone, on any mesh
    (0.025, "quad4_dkq", CLPTModel(), -0.041),
])
def test_outer_face_nodes_are_too_soft_in_torsion(solid_box, h, element, kinematics, error):
    ratio = slice_gj(sandwich_box(0.040, 0.0), h, element, kinematics) / solid_box
    assert ratio - 1.0 == pytest.approx(error, abs=0.002)


# ------------------------------------------------------------------ box spar with caps inside the skin
#: Width, height, web position, skin, cap and web thickness (m) of the two capped boxes of SO-006.
CAPPED_BOXES = {"8 mm cap": (0.7, 0.15, 0.105, 3e-3, 8e-3, 2e-3), "30 mm cap": (2.0, 0.6, 0.35, 3e-3, 30e-3, 5e-3)}


CAPPED_SHEAR = (8.5e9, 7.0e9, 11.0e9)                              # skin, cap, web


def capped_solid(name, foam=0.0):
    """GJ of the solid section; ``foam`` is the shear modulus of what fills its three cells."""
    (width, height, web_x, skin, cap, web), (Gs, Gc, Gw) = CAPPED_BOXES[name], CAPPED_SHEAR

    def G(x, y):
        d, dy, ax = np.minimum(width / 2 - abs(x), height / 2 - abs(y)), height / 2 - abs(y), abs(x)
        return np.select([d < skin, abs(ax - web_x) < web / 2, (ax < web_x) & (dy < skin + cap)], [Gs, Gw, Gc], foam)

    return solid_gj([s * v for s in (-1, 1) for v in (width / 2 - skin, width / 2, web_x - web / 2, web_x + web / 2)],
                    [s * (height / 2 - d) for s in (-1, 1) for d in (0.0, skin, skin + cap)], G)


def capped_walls(name, on_z0=False, step=0.01):
    """Skin nodes on the skin's mid-surface, the cap inside it between the webs, on the same nodes or at its own z0.

    A strip of skin ``step`` wide then joins the two node planes outside the web.
    """
    (width, height, web_x, skin, cap, web), (Gs, Gc, Gw) = CAPPED_BOXES[name], CAPPED_SHEAR

    def ply(modulus, t):
        return _ply(2.6 * modulus, 0.3, t)

    a, b = (width - skin) / 2, (height - skin) / 2
    z0 = Gc * cap * (skin + cap) / 2 / (Gs * skin + Gc * cap) if on_z0 else 0.0
    plain, webs = Laminate([ply(Gs, skin)], "skin"), Laminate([ply(Gw, web)], "web")
    capped = Laminate([ply(Gs, skin), ply(Gc, cap)], "capped", offset=cap / 2 - z0)   # inward normals
    walls = [((-web_x, s * (b - z0)), (web_x, s * (b - z0)), capped, (0, -s)) for s in (-1, 1)]
    for s in (-1, 1):
        for side in (-1, 1):
            foot, start = (side * web_x, s * (b - z0)), (side * (web_x + (step if on_z0 else 0.0)), s * b)
            walls += [(foot, start, plain, (0, -s))] if on_z0 else []
            walls.append((start, (side * a, s * b), plain, (0, -s)))
    walls += [((s * a, -b), (s * a, b), plain, (-s, 0)) for s in (-1, 1)]
    return walls + [((s * web_x, z0 - b), (s * web_x, b - z0), webs, (1, 0)) for s in (-1, 1)]


@pytest.fixture(scope="module", params=CAPPED_BOXES)
def capped_box(request):
    """(name, walls, solid GJ) of the empty box with its nodes at mid-skin."""
    return request.param, capped_walls(request.param), capped_solid(request.param)


def test_caps_stacked_inside_the_skin_soften_torsion_and_more_so_with_transverse_shear(capped_box):
    """The solid section sides with Kirchhoff-Love, not with FSDT."""
    name, walls, solid = capped_box
    h, fsdt, kirchhoff = {"8 mm cap": (0.004, -0.019, -0.013), "30 mm cap": (0.0125, -0.036, -0.026)}[name]
    assert slice_gj(walls, h) / solid - 1.0 == pytest.approx(fsdt, abs=0.001)
    assert slice_gj(walls, h, "quad4_dkq", CLPTModel()) / solid - 1.0 == pytest.approx(kirchhoff, abs=0.001)


#: GJ error on flat Quad4 with FSDT: element size (m) -> {drilling factor: error}, coarse mesh first.
CAPPED_BOX_ERRORS = {
    "8 mm cap": {0.05: {1e-3: -0.0144, 0.1: -0.0113}, 0.004: {1e-3: -0.0192, 0.1: -0.0188}},
    "30 mm cap": {0.05: {1e-3: -0.0318, 0.1: -0.0303}, 0.0125: {1e-3: -0.0355, 0.1: -0.0349}},
}


def test_a_stiffer_drilling_term_does_not_cure_offset_caps(capped_box):
    """A factor of 0.1 gains little on a coarse mesh, and refining takes most of that away."""
    name, walls, solid = capped_box
    gains = []
    for h, expected in CAPPED_BOX_ERRORS[name].items():
        found = {d: slice_gj(walls, h, drilling_factor=d) / solid - 1.0 for d in expected}
        assert found == pytest.approx(expected, abs=0.001)
        gains.append(found[0.1] - found[1e-3])
    assert 0.0 < gains[1] < 0.5 * gains[0] < 0.002


def test_caps_with_their_nodes_at_z0_lose_less_on_any_mesh(capped_box):
    """z0 takes away the growth with refining and 40 to 50% of the error on a fine mesh, with either shear factor. The rest stays."""
    name, walls, solid = capped_box
    error = {"8 mm cap": -0.0115, "30 mm cap": -0.0178}[name]
    for h, shear in ((0.05, 5.0 / 6.0), (0.05, "equilibrium"), (0.025, 5.0 / 6.0)):
        found = slice_gj(capped_walls(name, True), h, kinematics=FSDTModel(shear)) / solid - 1.0
        assert found == pytest.approx(error, abs=0.001)
        assert found > slice_gj(walls, h, kinematics=FSDTModel(shear)) / solid - 1.0 + 0.002


#: Foam of G = 50 MPa in all three cells: its share of the solid GJ, and the shell's error with it as Hex8 (h = 50 mm).
FILLED_BOXES = {"8 mm cap": (0.079, -0.010), "30 mm cap": (0.238, -0.027)}


def test_a_foam_filling_carries_torsion_that_stretching_springs_leave_out(capped_box):
    """Solid foam between the skins gives the filled section's GJ but for SO-006; springs across the box give the empty one's."""
    name, walls, empty = capped_box
    width, height, web_x, skin, *_ = CAPPED_BOXES[name]
    a, foam = (width - skin) / 2, 50.0e6
    filled, (share, error) = capped_solid(name, foam), FILLED_BOXES[name]
    assert filled / empty - 1.0 == pytest.approx(share, abs=0.002)
    with_foam = slice_gj(walls, 0.05, dz=0.02, foam=((-a, -web_x, web_x, a), (height - skin) / 2, foam))
    assert with_foam / filled - 1.0 == pytest.approx(error, abs=0.002)
    assert slice_gj(walls, 0.05, springs=1.0e7) == pytest.approx(slice_gj(walls, 0.05), rel=1e-4)


# ------------------------------------------------------------------ ellipse: a smooth skin of straight-edged elements
A, B = WIDTH / 2, HEIGHT / 2


def _ellipse(n, depth=0.0):
    """``n`` points equally spaced along the ellipse, moved ``depth`` inward, and the outward normals there."""
    t = np.linspace(0.0, 2.0 * np.pi, 20001)

    def at(t):
        normal = np.column_stack([np.cos(t) / A, np.sin(t) / B])
        normal /= np.linalg.norm(normal, axis=1)[:, None]
        return np.column_stack([A * np.cos(t), B * np.sin(t)]) - depth * normal, normal

    s = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(at(t)[0], axis=0), axis=1))])
    return at(np.interp(np.linspace(0.0, s[-1], n + 1)[:-1], s, t))


@pytest.fixture(scope="module")
def solid_ellipse():
    core, n = 0.020, 300
    layers = np.interp(np.arange(13), (0, 4, 8, 12), (0.0, SKIN, SKIN + core, 2 * SKIN + core))
    points, normals = _ellipse(2 * n)
    xy = (points[:, None] - layers[None, :, None] * normals[:, None]).reshape(-1, 2)
    i, j = (a.ravel() for a in np.meshgrid(np.arange(n), np.arange(6), indexing="ij"))
    dofs = np.stack([((2 * i + a) % (2 * n)) * 13 + 2 * j + b for a in range(3) for b in range(3)], axis=1)
    Gf, Gc = (E / (2 * (1 + nu)) for E, nu in (FACE, CORE))
    return _warping_gj(xy[dofs], dofs, np.where((j == 2) | (j == 3), Gc, Gf))


def ellipse_error(solid, element, kinematics, outer=True, shared=False, n=64, **options):
    t = 0.020 + 2 * SKIN
    points, normals = _ellipse(n, 0.0 if outer else 0.5 * t)
    wall = _sandwich(SKIN, 0.020, 0.5 * t if outer else 0.0)
    walls = [(points[i - 1], points[i], wall, -(normals[i - 1] + normals[i])) for i in range(n)]

    def director(p):
        return (*-normals[np.argmin(np.linalg.norm(points - p, axis=1))], 0.0)

    return slice_gj(walls, 1.0, element, kinematics, directors=director if shared else None, **options) / solid - 1.0


@pytest.mark.parametrize("element, shear, drilling, error", [
    ("quad4", 5.0 / 6.0, 1e-3, -0.090), ("quad4", "equilibrium", 1e-3, -0.163),
    ("quad4", "equilibrium", 1e-6, -0.483),                       # each fold leans on the drilling stiffness
    ("quad8_curved", 5.0 / 6.0, 1e-3, -0.146), ("quad8_curved", "equilibrium", 1e-3, -0.250),  # straight edges
])
def test_facets_on_a_smooth_offset_skin_are_too_soft_in_torsion(solid_ellipse, element, shear, drilling, error):
    found = ellipse_error(solid_ellipse, element, FSDTModel(shear), drilling_factor=drilling)
    assert found == pytest.approx(error, abs=0.002)


@pytest.mark.parametrize("shear", [5.0 / 6.0, "equilibrium"])
def test_mid_plane_nodes_or_shared_normals_cure_a_smooth_offset_skin(solid_ellipse, shear):
    """The other remedy for SO-006, on smooth skins only: one normal at each node (``directors=``)."""
    kinematics = FSDTModel(shear)
    assert -0.007 < ellipse_error(solid_ellipse, "quad4", kinematics, outer=False) < 0.0
    for drilling in (1e-3, 1e-6):
        assert -0.007 < ellipse_error(solid_ellipse, "quad4_curved", kinematics, shared=True, drilling_factor=drilling) < 0.0


# ------------------------------------------------------------------ unbalanced walls: nodes on the plane of the shear flow
GLASS, FOAM, FOAM_CORE, WALL = (26.0e9, 0.3), (130.0e6, 0.3), 20.0e-3, 26.0e-3
THICK_OUTSIDE, BALANCED, THICK_INSIDE = (5e-3, 1e-3), (3e-3, 3e-3), (1e-3, 5e-3)   # outer and inner skin


def _wall(skins, on_z0):
    """The sandwich, plies from the outside in (inward normal), and the node plane's height above its mid-plane."""
    plies = [_ply(*GLASS, skins[0]), _ply(*FOAM, FOAM_CORE), _ply(*GLASS, skins[1])]
    abd = np.asarray(integrate_abd(Laminate(plies, "wall")))
    z0 = abd[2, 5] / abd[2, 2] if on_z0 else 0.0
    return Laminate(plies, "wall", offset=-z0), z0


def _layer_moduli(depth, skins):
    Gg, Gf = (E / (2.0 * (1.0 + nu)) for E, nu in (GLASS, FOAM))
    return np.select([depth < d for d in (skins[0], skins[0] + FOAM_CORE, WALL)], [Gg, Gf, Gg], 0.0)


def tube_error(skins, on_z0, element, drilling, shared=False, n=32, radius=0.5):
    laminate, z0 = _wall(skins, on_z0)
    angle = 2.0 * np.pi * np.arange(n) / n
    normals = np.column_stack([np.cos(angle), np.sin(angle)])
    points = (radius - z0) * normals
    walls = [(points[i - 1], points[i], laminate, -(normals[i - 1] + normals[i])) for i in range(n)]
    r = radius + WALL / 2 - np.array([0.0, skins[0], skins[0] + FOAM_CORE, WALL])
    exact = np.pi / 2 * np.sum(_layer_moduli(radius + WALL / 2 - 0.5 * (r[1:] + r[:-1]), skins) * (r[:-1] ** 4 - r[1:] ** 4))
    return slice_gj(walls, 1.0, element, FSDTModel("equilibrium"), drilling_factor=drilling,
                    directors=(lambda p: (*-p / np.linalg.norm(p), 0.0)) if shared else None) / exact - 1.0


@pytest.mark.parametrize("element, drilling, error", [
    ("quad4", 1e-3, -0.128), ("quad4", 0.1, -0.013), ("quad8", 1e-3, -0.263), ("quad8", 0.1, -0.022)])
def test_an_unbalanced_tube_needs_its_nodes_at_z0_not_on_the_mid_plane(element, drilling, error):
    """Straight edges, 32 round: the last 1.2% is the polygon's smaller area."""
    assert tube_error(THICK_OUTSIDE, False, element, drilling) == pytest.approx(error, abs=0.002)
    assert tube_error(THICK_OUTSIDE, True, element, drilling) == pytest.approx(-0.0115, abs=0.001)


def test_shared_normals_cure_an_unbalanced_tube_on_either_plane():
    for on_z0 in (False, True):
        assert tube_error(THICK_OUTSIDE, on_z0, "quad4_curved", 1e-3, shared=True) == pytest.approx(-0.0115, abs=0.001)


@pytest.mark.parametrize("side, mid_plane, z0", [
    (THICK_OUTSIDE, {1e-3: -0.090, 0.1: -0.068}, -0.006),         # the same wall all round: cured
    (BALANCED, {1e-3: -0.023, 0.1: -0.010}, 0.022),               # the skins do not line up at the corner,
    (THICK_INSIDE, {1e-3: 0.028, 0.1: 0.055}, 0.125),             # which no shell model sees
])
def test_corners_of_unbalanced_walls(side, mid_plane, z0):
    """A 1.0 x 0.4 m box, top and bottom with the thick skin outside, against the solid section."""
    top, (W, H) = THICK_OUTSIDE, (1.0, 0.4)

    def G(x, y):
        dx, dy = W / 2 - abs(x), H / 2 - abs(y)
        return np.where(dy <= dx, _layer_moduli(dy, top), _layer_moduli(dx, side))   # mitred corner

    depths = sorted({d for s in (top, side) for d in (0.0, s[0], s[0] + FOAM_CORE, WALL)})
    solid = solid_gj([s * (W / 2 - d) for s in (-1, 1) for d in depths], [s * (H / 2 - d) for s in (-1, 1) for d in depths], G)

    def error(on_z0, drilling):
        (flat, zt), (upright, zs) = _wall(top, on_z0), _wall(side, on_z0)
        a, b = (W - WALL) / 2 - zs, (H - WALL) / 2 - zt                              # nodes where the planes cross
        walls = [((-a, s * b), (a, s * b), flat, (0, -s)) for s in (-1, 1)]
        walls += [((s * a, -b), (s * a, b), upright, (-s, 0)) for s in (-1, 1)]
        return slice_gj(walls, 0.02, kinematics=FSDTModel("equilibrium"), drilling_factor=drilling) / solid - 1.0

    for drilling, expected in mid_plane.items():
        assert error(False, drilling) == pytest.approx(expected, abs=0.002)
        assert error(True, drilling) == pytest.approx(z0, abs=0.001)


# ------------------------------------------------------------------ a web that ends on foam (bug log SO-009)
@pytest.mark.parametrize("foam, ratio", [(20.0e-3, 1.219), (0.0, 0.992)])
def test_a_web_that_lands_on_foam_is_joined_too_stiffly(foam, ratio):
    """Shared nodes pass the web's shear flow straight to the cap glass; the solid passes it through ``foam``.

    The solid's coarse grid is 0.4% too stiff with the foam: SO-009 gives 1.223 on a finer one.
    """
    Gg, Gf = (E / (2.0 * (1.0 + nu)) for E, nu in (GLASS, FOAM))
    top, cap, thin, front, web_x, front_end = 0.153, 6e-3, 1e-3, -3e-3, 0.3, 0.25   # outer faces at front and +-top
    rear, inner = 1.003, top - cap - foam

    def G(x, y):
        a, b, w = abs(y), np.minimum(top - abs(y), x - front), abs(x - web_x)
        ahead = np.select([b < thin, b < cap + foam], [Gg, Gf], 0.0)
        behind = np.select([(a > top - cap) | (x > rear - cap), a > inner], [Gg, Gf], 0.0)
        return np.where((w < 15e-3) & (a < inner), np.where(w < 10e-3, Gf, Gg), np.where(x < front_end, ahead, behind))

    solid = solid_gj([front, front + thin, front + cap + foam, front_end, rear - cap, rear]
                     + [web_x + s * d for s in (-1, 1) for d in (10e-3, 15e-3)],
                     [s * y for s in (-1, 1) for y in (top, top - thin, top - cap, inner)], G)

    def wall(*layers):
        """Plies from the outside in, and the depth of its z0 plane below the outer face."""
        plies = [_ply(*material, t) for material, t in layers if t > 0.0]
        abd = np.asarray(integrate_abd(Laminate(plies, "wall")))
        z0 = abd[2, 5] / abd[2, 2]
        return Laminate(plies, "wall", offset=-z0), 0.5 * sum(t for _, t in layers) + z0

    (thick, d1), (nose, d2), (back, d3) = wall((GLASS, cap), (FOAM, foam)), wall((GLASS, thin), (FOAM, cap + foam - thin)), wall((GLASS, cap))
    web, _ = wall((GLASS, 5e-3), (FOAM, 20e-3), (GLASS, 5e-3))
    y, yn, x0, x1 = top - d1, top - d2, front + d2, rear - d3
    walls = [((x0, -yn), (x0, yn), nose, (1, 0)), ((x1, -y), (x1, y), back, (-1, 0)), ((web_x, -y), (web_x, y), web, (1, 0))]
    for s in (-1, 1):                                             # a short strip joins the two node planes at the step
        for p, q, laminate in (((x0, yn), (front_end - 0.02, yn), nose), ((front_end - 0.02, yn), (front_end, y), nose),
                               ((front_end, y), (web_x, y), thick), ((web_x, y), (x1, y), thick)):
            walls.append(((p[0], s * p[1]), (q[0], s * q[1]), laminate, (0, -s)))
    for h, drilling in ((0.1, 1e-3), (0.02, 1e-3), (0.1, 0.1)):
        found = slice_gj(walls, h, kinematics=FSDTModel("equilibrium"), drilling_factor=drilling) / solid
        assert found == pytest.approx(ratio, abs=0.003)
