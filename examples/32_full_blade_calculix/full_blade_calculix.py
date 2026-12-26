"""The full blade of Example 29 through the native solver and CalculiX.

The blade, mesh and loads are Example 29's: a 10 m tapered, twisted NACA blade on the
geometry kernel's curved second-order shell mesh (Quad8 and Tri6, h = 0.2 m), clamped
at the root, under aero, gravity and rotation, and ULS = 1.35 aero + 1.1 gravity +
1.0 rotation.

Each case goes into one ``AnalysisModel`` and through ``NativePythonKernelAdapter``
and ``CalculiXKernelAdapter``. CalculiX takes the curved mesh node for node, as S8R and
S6 composite shells, and expands every shell into a brick its laminate thick
(C3D20R and C3D15 with the plies inside), so it also checks the cap offsets and the
web-to-skin joints in 3D. The aero tractions go to CalculiX as the consistent
nodal forces of the native elements; gravity and rotation go as ``GRAV`` and ``CENTRIF``,
which CalculiX integrates over the bricks.

Compared:

* deflection and twist along the span for every case (from node translations,
  since CalculiX does not print shell rotations),
* every node's displacement,
* the fibre stress in both spar caps along the span (ULS),
* the ULS linear buckling load factors and mode shapes (``AnalysisModel(buckling_modes=4)``,
  a ``*BUCKLE`` step in CalculiX).

CalculiX must be on the PATH as ``ccx`` (``apt install calculix-ccx``); without it
the script prints a message and stops.
"""

import shutil
import sys
import time
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "29_full_blade_loading"))

import numpy as np

from _shared.plotting import DIVERGING, SERIES, TEXT_SECONDARY, plt, save
from full_blade_loading import ULS, blade, load_cases
from shell_fem import (AnalysisModel, CalculiXKernelAdapter, LoadCase, NativePythonKernelAdapter,
                       StressDistributionVerifier)
from shell_fem.pre_processing.load_library.blade_loads import clamp_root

CASES = ("aero", "gravity", "rotation", "ULS")
COLOURS = dict(zip(CASES, (SERIES[0], SERIES[1], SERIES[2], SERIES[7])))
N_MODES = 4
WORK_DIR = Path(__file__).resolve().parent / "calculix_run"


def section_motion(b, displacements):
    """Per mesh section: span z, mean edgewise and flapwise translation, and the least-squares twist."""
    mesh = b.mesh
    out = []
    for z in b.span_positions:
        nodes = [n for n in b.section_nodes(float(z)) if n in displacements]
        X = np.array([mesh.node_coordinates(n)[:2] for n in nodes])
        U = np.array([displacements[n][:2] for n in nodes])
        r, u = X - X.mean(axis=0), U - U.mean(axis=0)
        twist = np.sum(r[:, 0] * u[:, 1] - r[:, 1] * u[:, 0]) / np.sum(r**2)
        out.append((float(z), *U.mean(axis=0), twist))
    return np.array(out)


def cap_line(b, name, width=0.2):
    """One element per span bin of ``width``: the one of cap ``name`` nearest the cap centre line."""
    mesh = b.mesh
    bins = {}
    for eid in b.element_sets[name]:
        c = np.asarray(mesh.element(eid).centroid)
        bins.setdefault(int(c[2] // width), []).append((eid, c))
    picks = []
    for _, items in sorted(bins.items()):
        xs = np.array([c[0] for _, c in items])
        picks.append(items[int(np.argmin(np.abs(xs - xs.mean())))][0])
    return picks


def carbon_fibre_stress(b, result, eid):
    """Fibre stress averaged over the Gauss heights in the carbon plies of a cap element."""
    laminate = b.mesh.element(eid).laminate
    bounds = [zb for zb, p in zip(laminate.ply_bounds(), laminate.plies) if "T300" in p.material.name]
    lo, hi = min(z[0] for z in bounds), max(z[1] for z in bounds)
    profile = result.profile(eid, "material")
    inside = (profile.z > lo) & (profile.z < hi)
    return float(np.mean(profile.component("s11")[inside]))


def mac(a, b, nodes):
    """Modal assurance criterion of two translation shapes over ``nodes``."""
    x = np.array([a[n] for n in nodes]).ravel()
    y = np.array([b[n] for n in nodes]).ravel()
    return float((x @ y) ** 2 / ((x @ x) * (y @ y)))


def run():
    b = blade()
    by_name = {c.name: c for c in load_cases(b)}
    by_name["ULS"] = LoadCase.combine(ULS.terms(by_name), name="ULS")
    bcs = clamp_root(b)
    caps = {side: cap_line(b, f"spar_cap_{side}_surface") for side in ("suction", "pressure")}
    monitor = tuple(caps["suction"] + caps["pressure"])
    print(f"kernel curved shell mesh: {b.mesh.n_elements} elements, {b.mesh.n_nodes} nodes, {b.mesh.n_dof} DOFs")
    runs = {}
    for name in CASES:
        model = AnalysisModel(b.mesh, bcs, by_name[name], title=f"full_blade_{name}",
                              monitor_elements=monitor if name == "ULS" else (),
                              buckling_modes=N_MODES if name == "ULS" else 0)
        native = NativePythonKernelAdapter().run(model)
        if not native.ok:
            raise RuntimeError(native.message)
        ccx = CalculiXKernelAdapter(work_dir=WORK_DIR / name, timeout=3600.0).run(model)
        if not ccx.ok:
            raise RuntimeError(f"CalculiX failed: {ccx.message}")
        print(f"  {name}: native {native.runtime:.0f} s, CalculiX {ccx.runtime:.0f} s")
        runs[name] = (native, ccx)
    return b, caps, runs


def report(b, caps, runs):
    verifier = StressDistributionVerifier()
    print(f"\n{'case':<10}{'tip flap (mm)':>22}{'tip edge (mm)':>22}{'tip twist (deg)':>24}{'flap node error':>16}")
    print(f"{'':<10}{'native':>8}{'ccx':>8}{'diff':>6}{'native':>8}{'ccx':>8}{'diff':>6}"
          f"{'native':>9}{'ccx':>9}{'diff':>6}{'(% of peak)':>16}")
    motion = {}
    for name in CASES:
        native, ccx = runs[name]
        m_n, m_c = section_motion(b, native.displacements), section_motion(b, ccx.displacements)
        motion[name] = (m_n, m_c)
        stats = verifier.compare_displacements(native.displacements, ccx.displacements)
        worst = stats["UY"].normalized_max_error
        cells = []
        for k, scale, fmt in ((2, 1e3, "8.2f"), (1, 1e3, "8.2f"), (3, np.degrees(1.0), "9.4f")):
            a, c = m_n[-1, k] * scale, m_c[-1, k] * scale
            cells.append(f"{a:{fmt}}{c:{fmt}}{100 * (a / c - 1):5.1f}%")
        print(f"{name:<10}" + "".join(cells) + f"{100 * worst:15.1f}%")
    print("(differences are native / CalculiX - 1; flap node error is the largest difference in any node's "
          "flapwise translation over its peak)")

    native, ccx = runs["ULS"]
    print("\nULS spar-cap fibre stress (MPa), mean through the carbon:")
    peaks = {}
    for side in ("suction", "pressure"):
        sn = np.array([carbon_fibre_stress(b, native, e) for e in caps[side]])
        sc = np.array([carbon_fibre_stress(b, ccx, e) for e in caps[side]])
        k = int(np.argmax(np.abs(sn)))
        peaks[side] = (sn, sc)
        print(f"  {side} cap: peak {sn[k] / 1e6:7.1f} native, {sc[k] / 1e6:7.1f} CalculiX; "
              f"largest difference along the span {100 * np.abs(sn - sc).max() / np.abs(sn).max():.1f}% of the peak")

    nodes = b.mesh.node_ids
    print(f"\nULS linear buckling load factors:\n{'mode':>6}{'native':>10}{'CalculiX':>10}{'diff':>8}{'MAC':>8}")
    for k in range(N_MODES):
        a, c = native.buckling_factors[k], ccx.buckling_factors[k]
        print(f"{k + 1:6d}{a:10.3f}{c:10.3f}{100 * (a / c - 1):7.1f}%"
              f"{mac(native.buckling_shapes[k], ccx.buckling_shapes[k], nodes):8.3f}")
    return motion, peaks


def figure(b, caps, runs, motion, peaks):
    fig, axes = plt.subplots(2, 3, figsize=(14.0, 8.4), layout="constrained")
    for ax, k, title, unit, scale in ((axes[0, 0], 2, "Flapwise deflection", "mm", 1e3),
                                      (axes[0, 1], 1, "Edgewise deflection", "mm", 1e3),
                                      (axes[0, 2], 3, "Section twist", "degrees", np.degrees(1.0))):
        for name in CASES:
            m_n, m_c = motion[name]
            ax.plot(m_n[:, 0], scale * m_n[:, k], color=COLOURS[name], label=f"{name}, native")
            ax.plot(m_c[::5, 0], scale * m_c[::5, k], "o", color=COLOURS[name], mfc="none", ms=5)
        ax.axhline(0.0, color=TEXT_SECONDARY, lw=0.8)
        ax.set_title(title, loc="left")
        ax.set_xlabel("span z (m)")
        ax.set_ylabel(f"{title.split()[-1]} ({unit})" if k == 3 else f"section translation ({unit})")
    axes[0, 0].legend(fontsize=8, title="lines: native, circles: CalculiX", title_fontsize=8)

    ax = axes[1, 0]
    for side, colour in (("suction", SERIES[0]), ("pressure", SERIES[1])):
        z = np.array([np.asarray(b.mesh.element(e).centroid)[2] for e in caps[side]])
        sn, sc = peaks[side]
        ax.plot(z, sn / 1e6, color=colour, label=f"{side} cap, native")
        ax.plot(z[::2], sc[::2] / 1e6, "o", color=colour, mfc="none", ms=5, label=f"{side} cap, CalculiX")
    ax.axhline(0.0, color=TEXT_SECONDARY, lw=0.8)
    ax.set_title("ULS spar-cap fibre stress", loc="left")
    ax.set_xlabel("span z (m)")
    ax.set_ylabel("σ11 in the carbon, mean through it (MPa)")
    ax.legend(fontsize=8)

    native, ccx = runs["ULS"]
    xyz = b.mesh.coordinates_array()
    suction = sorted({n for e in b.elements("skin_suction_surface") for n in b.mesh.element(e).node_ids})
    idx = [b.mesh.node_ids.index(n) for n in suction]
    for ax, result, label in ((axes[1, 1], native, "native"), (axes[1, 2], ccx, "CalculiX")):
        shape = result.buckling_shapes[0]
        w = np.array([shape[n][1] for n in suction])
        w = w / w[np.argmax(np.abs(w))]  # same sign in both plots
        sc = ax.scatter(xyz[idx, 2], xyz[idx, 0], c=w, cmap=DIVERGING, vmin=-1.0, vmax=1.0, s=10, linewidths=0)
        ax.set_xlim(0.0, 4.0)
        ax.set_title(f"ULS mode 1, {label}: λ = {result.buckling_factors[0]:.3f}", loc="left")
        ax.set_xlabel("span z (m)")
        ax.set_ylabel("chord x (m)")
        ax.grid(False)
    fig.colorbar(sc, ax=axes[1, 1:], shrink=0.85, label="flapwise mode displacement, suction side")
    fig.text(0.0, -0.01, "Example 29 blade on the kernel's curved Quad8/Tri6 mesh (h = 0.2 m). "
             "CalculiX expands each S8R/S6 shell into a brick with the plies inside.",
             fontsize=8, color=TEXT_SECONDARY)
    save(fig, __file__, "full_blade_calculix.png")


def main():
    if shutil.which("ccx") is None:
        print("CalculiX (ccx) is not on the PATH; skipping this example.")
        return
    warnings.simplefilter("ignore")
    t0 = time.perf_counter()
    b, caps, runs = run()
    motion, peaks = report(b, caps, runs)
    figure(b, caps, runs, motion, peaks)
    print(f"\n({time.perf_counter() - t0:.0f} s)")


if __name__ == "__main__":
    main()
