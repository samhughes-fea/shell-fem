"""The singularity test: it refuses mechanisms and accepts sound models, whatever the element size (bug log SO-007)."""

import numpy as np
import pytest

from laminate_constitutive_model import FSDTModel

from shell_fem import (
    BoundaryConditions, DenseLinearSolver, FEAMesh, LoadCase, SingularStiffnessError, SparseLinearSolver,
    StructuralGlobalSolver)
from shell_fem.processing.static import ConstraintEliminator, GlobalAssembler
from shell_fem.verification.shell_benchmarks import isotropic_laminate

pytest.importorskip("scipy")

SOLVERS = {"sparse": SparseLinearSolver, "unsymmetric": lambda: SparseLinearSolver(ordering="MMD_ATA", symmetric=False),
           "dense": DenseLinearSolver}


def curved_mesh(stations, angles, radius, laminate, moved=(), step=0.0, element="quad8_curved"):
    """8-node mesh of a cylinder along x; ``moved`` pairs a station index with the
    share of ``step`` by which its first node sits inside the surface."""
    mesh, ids = FEAMesh(), {}
    closed = np.isclose(angles[-1] - angles[0], 2.0 * np.pi)
    x, a = (np.insert(v, np.arange(1, len(v)), 0.5 * (v[1:] + v[:-1])) for v in map(np.asarray, (stations, angles)))

    def node(i, j):
        j = j % (len(a) - 1) if closed else j
        if (i, j) not in ids:
            r = radius - (step * dict(moved).get(i, 0.0) if j == 0 else 0.0)
            ids[i, j] = len(ids) + 1
            mesh.add_node(ids[i, j], (x[i], r * np.sin(a[j]), r * np.cos(a[j])))
        return ids[i, j]

    corners = [(0, 0), (2, 0), (2, 2), (0, 2), (1, 0), (2, 1), (1, 2), (0, 1)]
    for i in range(0, len(x) - 1, 2):
        for j in range(0, len(a) - 1, 2):
            mesh.add_element(mesh.n_elements + 1, [node(i + p, j + q) for p, q in corners], laminate(j // 2),
                             FSDTModel(), element)
    return mesh, [n for (i, _), n in ids.items() if i == 0]


def sliver_panel():
    """A thin curved panel with a thick edge strip and one row of elements 0.04 mm long, one node of it 6 mm off."""
    thin, thick = (isotropic_laminate(40e9, 0.3, t) for t in (0.5e-3, 0.1))
    stations = [0.0, 0.5, 1.0, 1.0 + 4e-5, 1.5, 2.0]
    return curved_mesh(stations, np.linspace(-0.25, 0.25, 10), 1.0, lambda j: thick if j == 0 else thin,
                       moved=((5, 0.5), (6, 1.0)), step=6e-3)


def reduced(mesh, bcs):
    T, _ = ConstraintEliminator().build(mesh, bcs)
    return (T.T @ GlobalAssembler().assemble_stiffness(mesh, bcs) @ T).tocsc()


def test_a_sound_panel_with_sliver_elements_is_solved():
    mesh, root = sliver_panel()
    K = reduced(mesh, BoundaryConditions().fix(root, range(6)))
    known = np.random.default_rng(0).standard_normal(K.shape[0]) / np.sqrt(K.diagonal())
    found = SparseLinearSolver().solve(K, K @ known)
    assert np.abs((found - known) * np.sqrt(K.diagonal())).max() < 1e-4


@pytest.mark.parametrize("solver", SOLVERS)
def test_a_mechanism_with_sliver_elements_is_refused(solver):
    mesh, root = sliver_panel()
    K = reduced(mesh, BoundaryConditions().fix(root[:1], [0, 1, 2]))
    with pytest.raises(SingularStiffnessError):
        SOLVERS[solver]().factorize(K)


@pytest.mark.parametrize("supports", [[], [0, 1, 2]], ids=["free", "pinned at one node"])
def test_an_ordinary_tube_that_can_turn_is_refused(supports):
    """Pinned at one node it was solved before: its smallest pivot is 6e-13 of the stiffness."""
    lam = isotropic_laminate(70e9, 0.3, 0.01)
    mesh, root = curved_mesh(np.arange(0.0, 5.1, 0.5), np.linspace(0.0, 2.0 * np.pi, 9), 0.5, lambda j: lam)
    bcs = BoundaryConditions()
    if supports:
        bcs.fix(root[:1], supports)
    with pytest.raises(SingularStiffnessError):
        StructuralGlobalSolver().solve(mesh, bcs, LoadCase().add_pressure(1000.0))


def scaled_system(singular):
    """A dense system with eight orders of magnitude between the scales of its unknowns, and those scales."""
    rng, n = np.random.default_rng(3), 40
    B = rng.standard_normal((n, n))
    K = B @ B.T + n * np.eye(n)
    if singular:
        mode = rng.standard_normal(n)
        P = np.eye(n) - np.outer(mode, mode) / (mode @ mode)
        K = P @ K @ P
    scale = 10.0 ** rng.uniform(-4.0, 4.0, n)
    K = scale[:, None] * K * scale
    return pytest.importorskip("scipy.sparse").csc_matrix(0.5 * (K + K.T)), scale


@pytest.mark.parametrize("solver", SOLVERS)
def test_a_sound_system_is_solved_whatever_the_scale_of_its_unknowns(solver):
    K, scale = scaled_system(singular=False)
    x = SOLVERS[solver]().solve(K, K @ (1.0 / scale))
    assert np.allclose(x * scale, 1.0, rtol=1e-9)


def test_a_pivot_off_the_diagonal_is_no_sign_of_a_mechanism():
    """The first unknown joins the next two, so eliminating it fills their entry, zero in K. The second is so soft
    that SuperLU takes that entry as its pivot; the old test compared it with the largest entry of K, here a stiff
    spring that nothing else touches."""
    K = pytest.importorskip("scipy.sparse").csc_matrix(
        [[1.0, 5e-6, 0.5, 0.0], [5e-6, 1e-10, 0.0, 0.0], [0.5, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 1e10]])
    x = SparseLinearSolver(ordering="NATURAL").solve(K, K @ np.array([1.0, 1e5, 1.0, 1e-10]))
    assert x == pytest.approx([1.0, 1e5, 1.0, 1e-10], rel=1e-9)


@pytest.mark.parametrize("solver", SOLVERS)
def test_a_singular_system_is_refused_whatever_the_scale_of_its_unknowns(solver):
    K, _ = scaled_system(singular=True)
    with pytest.raises(SingularStiffnessError):
        SOLVERS[solver]().factorize(K)
