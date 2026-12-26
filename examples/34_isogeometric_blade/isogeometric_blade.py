"""The full blade as joined isogeometric patches, Kirchhoff-Love and Reissner-Mindlin, against the curved Quad8 mesh.

The blade of Example 29 (10 m, NACA 0030 to 0015, box spar with carbon caps and two
glass webs), with its tip open. Each of the geometry kernel's partitions (four skin
runs, two spar caps, two shear webs) becomes one spline patch on the kernel's exact
partition surface (``KernelBladeShell``); the patches are joined at the partition
boundaries, the sharp trailing edge and the web roots, with the displacement shared
and the angle held by a rotation penalty. ``KernelBladeReissnerMindlinShell`` is the
same blade on Reissner-Mindlin patches, which share their rotations at the seams and
carry the transverse shear through the wall. The same blade on the kernel's curved
second-order mesh (``quad8_curved`` and ``tri6``, FSDT) is the reference.

Three load cases, a uniform traction of 1 kPa on the skin:

- flap: along +y;
- edge: along +x;
- torsion: q (-y, x) / 0.3 m about the pitch axis.

The script prints the tip motion of the spar box (the mean of its four corners) and
the tip twist, and plots them along the span.
"""

import sys
import time
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from _shared.plotting import SERIES, TEXT_SECONDARY, plt, save
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
import implicit_geometry_kernel.mesh as kernel_mesh
from laminate_constitutive_model import FSDTModel, Laminate, create_default_library
from shell_fem import BladeBuilder, LoadCase
from shell_fem.processing.isogeometric import KernelBladeReissnerMindlinShell, KernelBladeShell
from shell_fem.simulation_runner.blade import BladeStaticRunner

L = 10.0
Q = 1000.0  # Pa
CASES = {"flap": lambda x: np.array([0.0, Q, 0.0]),
         "edge": lambda x: np.array([Q, 0.0, 0.0]),
         "torsion": lambda x: Q / 0.3 * np.array([-x[1], x[0], 0.0])}
# (shell class, short name, knot spans along the span, span length across) per model
SPLINES = ((KernelBladeShell, "KL", 10, 0.2), (KernelBladeShell, "KL", 20, 0.1),
           (KernelBladeReissnerMindlinShell, "RM", 20, 0.1), (KernelBladeReissnerMindlinShell, "RM", 20, 0.05))
QUAD8_H = 0.2
CORNERS = (("spar_cap_suction_surface", "skin_suction_surface:leading_edge"),
           ("skin_suction_surface:trailing_edge", "spar_cap_suction_surface"),
           ("skin_pressure_surface:leading_edge", "spar_cap_pressure_surface"),
           ("spar_cap_pressure_surface", "skin_pressure_surface:trailing_edge"))


def geometry():
    stations = [Station(0.0, 1.0, Airfoil.naca4("0030"), pitch_axis=0.3, twist=10.0),
                Station(L, 0.4, Airfoil.naca4("0015"), pitch_axis=0.3, twist=0.0)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.003, pitch_axis=0.3, spar_cap_thickness=0.008,
                         shear_web_thickness=0.002, web_positions=(0.18, 0.48), trailing_edge="pinch")


def laminates():
    library = create_default_library()
    glass, carbon = library.get("E-glass/epoxy"), library.get("T300/5208")
    skin = Laminate.from_angles(glass, [0, 45, -45, -45, 45, 0], 0.5e-3)
    web = Laminate.from_angles(glass, [45, -45, -45, 45], 0.5e-3)
    cap = Laminate.from_angles(carbon, [0] * 16, 0.5e-3)
    return {"skin_suction_surface": skin, "skin_pressure_surface": skin, "shear_web_0": web, "shear_web_1": web,
            "spar_cap_suction_surface": cap, "spar_cap_pressure_surface": cap}


def corners(geo, z):
    """(4, 3) spar-box corners at span z (the cap partition boundaries)."""
    edges = {(e.name_a, e.name_b): e.point for e in geo.section_at(z).shell_graph().partition_edges()}
    return np.array([np.asarray(edges.get(pair, edges.get(pair[::-1])), float) for pair in CORNERS])


def box_motion(x, u):
    """Mean translation of the corners and their rigid twist about z (radians)."""
    r = x[:, :2] - x[:, :2].mean(axis=0)
    du = u[:, :2] - u[:, :2].mean(axis=0)
    return u.mean(axis=0), float(np.sum(r[:, 0] * du[:, 1] - r[:, 1] * du[:, 0]) / np.sum(r * r))


def quad8(geo, zs):
    mesh = kernel_mesh.quadratic_shell_mesh(kernel_mesh.shell_mesh(geo, h=QUAD8_H), geo)
    b = BladeBuilder.from_shell_mesh(mesh, geo, exclude=("tip_closure",)).build(laminates(), FSDTModel())
    cases = [LoadCase(n).add_traction(f, b.elements("skin")) for n, f in CASES.items()]
    start = time.perf_counter()
    res = BladeStaticRunner(b, cases).execute().get_results()
    elapsed = time.perf_counter() - start
    xyz = b.mesh.coordinates_array()
    out = {}
    for name in CASES:
        u = res[name].solution.displacement_array()[:, :3]
        rows = []
        for z in zs:
            c = corners(geo, z)
            nodes = [int(np.argmin(np.linalg.norm(xyz - p, axis=1))) for p in c]
            rows.append(box_motion(xyz[nodes], u[nodes]))
        out[name] = rows
    return out, b.mesh.n_dof, elapsed


def splines(geo, zs, cls, along, h):
    start = time.perf_counter()
    shell = cls(geo, laminates(), np.linspace(0.0, L, 21), along, h).clamp_root()
    out = {}
    for name, traction in CASES.items():
        sol = shell.clear_loads().add_traction(traction, kinds=("skin", "cap")).solve()
        rows = []
        for z in zs:
            c = corners(geo, z)
            u = []
            for p in c:  # each corner is an edge of a patch: find it and read the displacement there
                k, s = min(((float(np.linalg.norm(q.surface.derivatives(s, z / L)["x"] - p)), k, s)
                            for k, q in enumerate(shell.patches) for s in (0.0, 1.0)))[1:]
                u.append(sol.displacement(k, s, z / L))
            rows.append(box_motion(c, np.array(u)))
        out[name] = rows
    return out, shell.n_dof, time.perf_counter() - start, shell


def main():
    warnings.simplefilter("ignore")
    geo = geometry()
    zs = np.linspace(0.0, L, 11)
    reference, n_ref, t_ref = quad8(geo, zs)
    models = [splines(geo, zs, cls, along, h) for cls, _, along, h in SPLINES]
    print(f"{'model':<36}{'DOFs':>8}{'time':>8}{'flap v':>11}{'edge u':>11}{'twist':>10}")
    rows = [(f"Quad8/Tri6 curved, h = {QUAD8_H} m", n_ref, t_ref, reference)]
    rows += [(f"splines {name} p=3, {along} x {h} m", n, t, out)
             for (_, name, along, h), (out, n, t, _) in zip(SPLINES, models)]
    for label, n, t, out in rows:
        flap, edge, tor = out["flap"][-1][0][1], out["edge"][-1][0][0], out["torsion"][-1][1]
        print(f"{label:<36}{n:8d}{t:7.0f}s{1e3 * flap:9.2f}mm{1e3 * edge:9.2f}mm{np.degrees(tor):9.3f}°")
    print("(tip: mean motion of the spar-box corners, and their rigid twist; time includes building)")
    for theory in ("KL", "RM"):
        best = [m for s, m in zip(SPLINES, models) if s[1] == theory][-1][0]
        for name, key in (("flap", 1), ("edge", 0)):
            r = best[name][-1][0][key] / reference[name][-1][0][key]
            print(f"finest {theory} splines / Quad8 at the tip, {name}: {r:.4f}")
        print(f"finest {theory} splines / Quad8 at the tip, twist: "
              f"{best['torsion'][-1][1] / reference['torsion'][-1][1]:.4f}")

    fig, axes = plt.subplots(1, 4, figsize=(15.0, 3.8))
    panels = (("flap", lambda r: 1e3 * r[0][1], "Flap: spar-box v (mm)"),
              ("edge", lambda r: 1e3 * r[0][0], "Edge: spar-box u (mm)"),
              ("torsion", lambda r: np.degrees(r[1]), "Torsion: twist (degrees)"))
    for ax, (name, value, title) in zip(axes, panels):
        ax.plot(zs, [value(r) for r in reference[name]], "o", color=TEXT_SECONDARY, mfc="none", ms=6,
                label=f"Quad8/Tri6, {n_ref:,} DOFs")
        for i, ((_, theory, along, h), (out, n, _, _)) in enumerate(zip(SPLINES, models)):
            ax.plot(zs, [value(r) for r in out[name]], color=SERIES[i], ls="--" if theory == "KL" else "-",
                    label=f"{theory} splines {along} x {h} m, {n:,} DOFs")
        ax.set_title(title)
        ax.set_xlabel("span z (m)")
    axes[0].legend(fontsize=8)

    ax = axes[3]
    shell = models[1][3]
    for i, (name, patch) in enumerate(zip(shell.names, shell.patches)):
        s = np.linspace(0.0, 1.0, 60)
        x = np.array([patch.surface.derivatives(v, 0.0)["x"] for v in s])
        ax.plot(x[:, 0], x[:, 1], color=SERIES[i % len(SERIES)], lw=2.5 if shell.kinds[name] == "cap" else 1.5)
        ax.plot(x[[0, -1], 0], x[[0, -1], 1], "o", color=TEXT_SECONDARY, ms=3)
    ax.set_aspect("equal")
    ax.set_title(f"Root section: {len(shell.patches)} patches, {len(shell.seams)} seams")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.grid(False)
    fig.tight_layout()
    save(fig, __file__, "isogeometric_blade.png")


if __name__ == "__main__":
    main()
