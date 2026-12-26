"""A ring under external pressure: follower and dead loads, the supports, and the path to closure.

A thin ring (R = 1 m, wall 10 mm, one strip of shell elements wide, plane) carries a uniform
external pressure. Three questions, each with a reference that no shell model is part of:

* the buckling pressure when the pressure turns with the wall (follower) and when it keeps
  its first direction (dead), for six elements on three meshes each;
* what the supports do to it: a quarter ring with symmetry on its cuts, and a whole ring
  held at three points. The follower pressure is the same on both, the dead one is not;
* the path after buckling, until opposite walls touch, against the inextensible elastica
  (a boundary value problem solved here with SciPy).

Pressures are in units of EI / R^3 per unit length of ring, with nu = 0. Writes results.json
(every number of the README) and figures/ring_pressure_buckling.png. ``--replot`` redraws
from results.json without solving.
"""

import json
import sys
import time
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
from scipy.integrate import solve_bvp

from _shared.plotting import REFERENCE, SERIES, plt, save
from laminate_constitutive_model import CLPTModel, FSDTModel
from shell_fem import (
    DOF, ArcLengthRunner, BoundaryConditions, CylindricalPanelBuilder, LinearBucklingRunner, LoadCase,
    ModalImperfection)
from shell_fem.verification.shell_benchmarks import isotropic_laminate

HERE = Path(__file__).resolve().parent
R, WIDTH, H, E = 1.0, 0.05, 0.01, 1.0e6
UNIT = E * H ** 3 / 12.0 / R ** 3  # EI / R^3 per unit length
FOLLOWER, DEAD, DEAD_PINNED = 3.0, 4.0, 36.0 / 11.0
#: element: elements round a quarter of the ring, coarse to fine
MESHES = {"quad8_curved": (2, 4, 8), "tri6": (2, 4, 8), "quad4": (8, 16, 32), "quad4_curved": (8, 16, 32),
          "quad4_dkq": (8, 16, 32), "tri3_dkt": (8, 16, 32)}
NAMES = {"quad8_curved": "Curved Quad8", "tri6": "Tri6", "quad4": "Quad4", "quad4_curved": "Curved Quad4",
         "quad4_dkq": "DKQ", "tri3_dkt": "DKT"}
PATH_MESHES = {"quad8_curved": 8, "quad4": 32}
IMPERFECTION = 0.05  # of the wall thickness, in the shape of the first mode
DEFLECTIONS = (0.1, 0.2, 0.4, 0.6, 0.8, 1.0)  # inward deflection of the flattening wall over R
SHAPES = (0.3, 0.6, 1.0)  # deflections whose deformed ring is drawn


def ring(element, n, whole=False):
    """The mesh and supports: a quarter with symmetry on both cuts, or the whole ring held at three points.

    ``n`` counts elements round a quarter either way. UX, RY and RZ are held everywhere, which
    keeps the strip plane.
    """
    kinematics = CLPTModel() if "dk" in element else FSDTModel()
    named = CylindricalPanelBuilder(R, WIDTH, 1, 4 * n if whole else n, 0.0, 360.0 if whole else 90.0,
                                    element=element).build_named(isotropic_laminate(E, 0.0, H), kinematics)
    mesh = named.mesh
    bcs = BoundaryConditions().fix(mesh.node_ids, [DOF.UX, DOF.RY, DOF.RZ])
    if whole:
        bcs.fix([mesh.closest_node((0.0, R, 0.0)), mesh.closest_node((0.0, -R, 0.0))], [DOF.UZ])
        bcs.fix([mesh.closest_node((0.0, 0.0, R))], [DOF.UY])
    else:
        bcs.fix(named.nodes("phi0"), [DOF.UZ, DOF.RX]).fix(named.nodes("phi1"), [DOF.UY, DOF.RX])
    return mesh, bcs


def first_bifurcation(mesh, bcs, pressure):
    results = ArcLengthRunner(mesh, bcs, LoadCase().add_pressure(-UNIT), initial_load_factor=0.6,
                              max_load_factor=8.0, max_arc=1.0, pressure=pressure).execute().get_results()
    return float(results.bifurcations[0].load_factor)


def buckling_loads(element, n, whole=False):
    mesh, bcs = ring(element, n, whole)
    linear = LinearBucklingRunner(mesh, bcs, LoadCase().add_pressure(-UNIT), n_modes=1).execute().get_results()
    return dict(n=n, n_dof=int(mesh.n_dof), follower=first_bifurcation(mesh, bcs, "follower"),
                dead=first_bifurcation(mesh, bcs, "dead"), linear=float(linear.critical_load_factor))


def buckled_path(element, n, pressure):
    """Inward deflection of the flattening wall (the cut on the z axis or the y axis) against pressure."""
    mesh, bcs = ring(element, n)
    load = LoadCase().add_pressure(-UNIT)
    mode = LinearBucklingRunner(mesh, bcs, load, n_modes=1).execute().get_results().modes
    results = ArcLengthRunner(mesh, bcs, load, initial_load_factor=0.6, max_steps=400, max_arc=100.0,
                              max_displacement=1.02 * R, pressure=pressure,
                              imperfection=ModalImperfection(mode, amplitude=IMPERFECTION)).execute().get_results()
    ids = list(mesh.node_ids)
    ends = [ids.index(mesh.closest_node(p)) for p in ((0.0, R, 0.0), (0.0, 0.0, R))]
    factors, inward, steps = [0.0], [0.0], []
    arc = [ids.index(mesh.closest_node((0.0, R * np.cos(a), R * np.sin(a)))) for a in np.linspace(0, np.pi / 2, n + 1)]
    for step in results.steps:
        x = np.asarray(step.positions)
        factors.append(float(step.load_factor))
        inward.append(float(max(R - x[ends[0], 1], R - x[ends[1], 2])))
        steps.append(x[arc, 1:])
    shapes = []
    for d in SHAPES:
        k = int(np.argmin(np.abs(np.array(inward[1:]) - d)))
        quarter = steps[k]
        if quarter[0, 0] < quarter[-1, 1]:  # the mode's sign decides which wall flattens
            quarter = quarter[::-1, ::-1]
        shapes.append(dict(deflection=inward[k + 1], load=factors[k + 1], quarter=np.round(quarter, 6).tolist()))
    return dict(load=factors, deflection=inward, shapes=shapes)


def elastica(deflections, pressure):
    """Pressure at which an inextensible quarter ring has each inward deflection, and its shape there.

    With the tangent angle ``a``, the curvature ``k = 1 + m`` and the cut force ``(N, V)`` along
    the tangent and the inward normal (lengths in R, forces in EI / R^2):
    ``m' = -V``, ``N' = k V - q_t``, ``V' = -k N - q_n``. A follower pressure p has ``q_n = p``,
    ``q_t = 0``; a dead one keeps the direction of the undeformed inward normal.
    """
    s = np.linspace(0.0, np.pi / 2, 61)
    small = 0.03 * np.cos(2.0 * s)
    y = np.array([np.cos(s), np.sin(s), s + np.pi / 2, small, np.full_like(s, -3.0), np.zeros_like(s)])
    p = np.array([FOLLOWER if pressure == "follower" else DEAD])
    loads, shapes = [], []
    for d in deflections:
        def slope(s, y, p):
            k = 1.0 + y[3]
            turn = 0.0 if pressure == "follower" else s + np.pi / 2 - y[2]
            q_t, q_n = -p[0] * np.sin(turn), p[0] * np.cos(turn)
            return np.array([np.cos(y[2]), np.sin(y[2]), k, -y[5], k * y[5] - q_t, -k * y[4] - q_n])

        def ends(a, b, p, d=d):
            return np.array([a[1], a[2] - np.pi / 2, a[5], b[0], b[2] - np.pi, b[5], b[1] - (1.0 - d)])

        solution = solve_bvp(slope, ends, s, y, p=p, tol=1e-8, max_nodes=20000)
        if not solution.success:
            raise RuntimeError(f"elastica at {d}: {solution.message}")
        s, y, p = solution.x, solution.y, solution.p
        loads.append(float(p[0]))
        shapes.append(solution.sol(np.linspace(0.0, np.pi / 2, 61))[:2].T.tolist())
    return loads, shapes


def solve():
    results = dict(example="47_ring_pressure_buckling", units="EI / R^3", radius_over_wall=R / H, quarter={}, whole={})
    print(f"{'element':<14}{'n':>4}{'DOFs':>7}{'follower/3':>12}{'dead/4':>10}{'linear/4':>10}")
    for element, ladder in MESHES.items():
        rows = results["quarter"][element] = [buckling_loads(element, n) for n in ladder]
        for r in rows:
            print(f"{NAMES[element]:<14}{r['n']:4d}{r['n_dof']:7d}{r['follower'] / FOLLOWER:12.4f}"
                  f"{r['dead'] / DEAD:10.4f}{r['linear'] / DEAD:10.4f}", flush=True)
    print(f"\nwhole ring held at three points\n{'element':<14}{'follower/3':>12}{'dead/(36/11)':>14}{'linear/(36/11)':>16}")
    for element, ladder in MESHES.items():
        r = results["whole"][element] = buckling_loads(element, ladder[-1], whole=True)
        print(f"{NAMES[element]:<14}{r['follower'] / FOLLOWER:12.4f}{r['dead'] / DEAD_PINNED:14.4f}"
              f"{r['linear'] / DEAD_PINNED:16.4f}", flush=True)

    fine = np.concatenate([[0.02, 0.05], np.linspace(0.1, 1.0, 19)])
    results["elastica"], results["path"] = {}, {}
    for pressure in ("follower", "dead"):
        results["elastica"][pressure] = dict(deflection=fine.tolist(), load=elastica(fine, pressure)[0])
    for element, n in PATH_MESHES.items():
        results["path"][element] = {}
        for pressure in ("follower", "dead"):
            path = results["path"][element][pressure] = buckled_path(element, n, pressure)
            exact = np.interp(DEFLECTIONS, fine, results["elastica"][pressure]["load"])
            ours = np.interp(DEFLECTIONS, path["deflection"], path["load"])
            path["at"] = dict(deflection=DEFLECTIONS, load=ours.tolist(), elastica=exact.tolist())
            print(f"\n{NAMES[element]}, {pressure}: pressure at deflection / R =", DEFLECTIONS)
            print("  shell   ", np.round(ours, 3), "\n  elastica", np.round(exact, 3), flush=True)
    return results


def figure(results):
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.8), layout="constrained")
    ax = axes[0]
    for i, (element, rows) in enumerate(results["quarter"].items()):
        dofs = [r["n_dof"] for r in rows]
        ax.loglog(dofs, [abs(r["follower"] / FOLLOWER - 1) for r in rows], "o-", color=SERIES[i], label=NAMES[element])
        ax.loglog(dofs, [abs(r["dead"] / DEAD - 1) for r in rows], "^:", color=SERIES[i], mfc="none", lw=1.2)
    ax.plot([], [], "o-", color=REFERENCE, label="follower, against 3")
    ax.plot([], [], "^:", color=REFERENCE, mfc="none", lw=1.2, label="dead, against 4")
    ax.set(xlabel="degrees of freedom (quarter ring)", ylabel="relative error of the buckling pressure",
           title="Buckling pressure converges")
    ax.legend(fontsize=7.5)

    ax = axes[1]
    for i, pressure in enumerate(("follower", "dead")):
        exact, path = results["elastica"][pressure], results["path"]["quad8_curved"][pressure]
        ax.plot([0.0, *exact["deflection"]], [(FOLLOWER, DEAD)[i], *exact["load"]], "--", color=REFERENCE, lw=1.2,
                label="elastica" if i == 0 else None)
        ax.plot(path["deflection"], path["load"], "-", color=SERIES[i], label=f"{pressure}, curved Quad8", zorder=1)
        other = results["path"]["quad4"][pressure]["at"]
        ax.plot(other["deflection"], other["load"], "o", color=SERIES[i], mfc="none", label=f"{pressure}, Quad4")
    ax.axvline(1.0, color=REFERENCE, lw=0.8, ls=":")
    ax.annotate("walls touch", xy=(0.985, 0.3), rotation=90, ha="right", fontsize=8)
    ax.set(xlabel="inward deflection of the flattening wall / R", ylabel=r"pressure / ($EI/R^3$)",
           xlim=(0.0, 1.05), ylim=(0.0, None), title="After buckling")
    ax.legend(fontsize=8, loc="lower center")

    ax = axes[2]
    angle = np.linspace(0.0, 2.0 * np.pi, 200)
    ax.plot(np.cos(angle), np.sin(angle), color=REFERENCE, lw=0.8, ls=":")
    shapes = results["path"]["quad8_curved"]["follower"]["shapes"]
    lines = elastica([shape["deflection"] for shape in shapes], "follower")[1]
    for i, (shape, line) in enumerate(zip(shapes, map(np.array, lines))):
        quarter = np.array(shape["quarter"])
        for sx in (1, -1):
            for sy in (1, -1):
                ax.plot(sx * line[:, 0], sy * line[:, 1], "--", color=REFERENCE, lw=1.0)
                ax.plot(sx * quarter[:, 0], sy * quarter[:, 1], "o", color=SERIES[i], ms=4,
                        label=f"p = {shape['load']:.2f}" if sx == sy == 1 else None)
    ax.set_aspect("equal")
    ax.set(xlabel="y / R", ylabel="z / R", title="Follower pressure: shell (dots), elastica (dashed)")
    ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncols=3)
    save(fig, __file__, "ring_pressure_buckling.png")


def main():
    warnings.simplefilter("ignore")
    start = time.perf_counter()
    path = HERE / "results.json"
    if "--replot" in sys.argv:
        results = json.loads(path.read_text(encoding="utf-8"))
    else:
        results = solve()
        path.write_text(json.dumps(results, indent=1) + "\n", encoding="utf-8")
    figure(results)
    print(f"({time.perf_counter() - start:.0f} s)")


if __name__ == "__main__":
    main()
