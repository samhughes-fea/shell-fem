"""Geometrically nonlinear statics against the benchmarks of Sze, Liu and Lo (2004).

A cantilever rolled into a ring by an end moment, a cantilever under a large end
force, a slit annular plate lifted at one end, a pinched hemisphere and the snap-through
of a hinged cylindrical roof (by displacement control). The problems live in
``shell_fem.verification.nonlinear_benchmarks``.

Panel 1: deformed shapes of the cantilever under the end moment.
Panels 2-6: load against deflection, computed (lines) and reference (points or dashed).
"""

import sys
import time
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from _shared.plotting import REFERENCE, SERIES, plt, save
from shell_fem.verification import nonlinear_benchmarks as nb

QUAD4, CURVED = SERIES[1], SERIES[0]


def run(label, fn, *args, **kwargs):
    t0 = time.perf_counter()
    bench = fn(*args, **kwargs)
    seconds = time.perf_counter() - t0
    r = bench.results
    worst = max(float(np.max(np.abs(e))) for e in bench.errors().values()) if bench.problem != "hinged_roof" else None
    if bench.problem == "hinged_roof":
        worst = max(abs(nb.roof_load_at(bench, w) / p[0] - 1.0) for w, p in bench.reference.items())
    print(f"{label:<44}{bench.n_dof:>7d}{len(r):>7d}{r.total_iterations:>7d}{100 * worst:>9.2f}%{seconds:>8.1f} s")
    return bench


def main():
    warnings.simplefilter("ignore")
    print(f"{'problem, element and mesh':<44}{'DOF':>7}{'steps':>7}{'iters':>7}{'worst':>10}{'time':>10}")
    moment_q4 = run("end moment, Quad4 16 x 1", nb.cantilever_end_moment, "quad4", 16)
    moment_q8 = run("end moment, curved Quad8 8 x 1", nb.cantilever_end_moment, "quad8_curved", 8)
    shear_q4 = run("end shear, Quad4 16 x 1", nb.cantilever_end_shear, "quad4", 16)
    shear_q8 = run("end shear, curved Quad8 8 x 1", nb.cantilever_end_shear, "quad8_curved", 8)
    slit_q4 = run("slit annular plate, Quad4 10 x 80", nb.slit_annular_plate, "quad4", 10, 80)
    slit_q8 = run("slit annular plate, curved Quad8 6 x 30", nb.slit_annular_plate, "quad8_curved", 6, 30)
    hemi_q4 = run("pinched hemisphere, Quad4 16 x 16", nb.pinched_hemisphere, "quad4", 16)
    hemi_q8 = run("pinched hemisphere, curved Quad8 12 x 12", nb.pinched_hemisphere, "quad8_curved", 12)
    roof_q4 = run("hinged roof, Quad4 16 x 16", nb.hinged_roof, "quad4", 16)
    roof_q8 = run("hinged roof, curved Quad8 8 x 8", nb.hinged_roof, "quad8_curved", 8)

    fig, axes = plt.subplots(2, 3, figsize=(13.0, 7.8))

    ax = axes.flat[0]
    results = moment_q8.results
    for i, step in enumerate(results.steps[3::4]):
        xyz = step.positions
        order = np.argsort(results.mesh.coordinates_array()[:, 0])
        edge = [k for k in order if abs(results.mesh.coordinates_array()[k, 1]) < 1e-9]
        ax.plot(xyz[edge, 0], xyz[edge, 2], color=CURVED, alpha=0.35 + 0.13 * i, lw=1.6)
    ax.plot([0, 12], [0, 0], color=REFERENCE, lw=1.0, ls="--")
    ax.set_aspect("equal")
    ax.set_title("End moment rolls the strip into a ring")
    ax.set_xlabel("x")
    ax.set_ylabel("z")

    ax = axes.flat[1]
    M = np.linspace(0.0, 1.0, 200)[1:]
    k = 2.0 * np.pi * M
    ax.plot(M, 12.0 * (1.0 - np.sin(k) / k), color=REFERENCE, ls="--", lw=1.0, label="closed form")
    ax.plot(M, 12.0 * (1.0 - np.cos(k)) / k, color=REFERENCE, ls="--", lw=1.0)
    for bench, colour, name in ((moment_q4, QUAD4, "Quad4 16 x 1"), (moment_q8, CURVED, "curved Quad8 8 x 1")):
        m = bench.load / bench.load[-1]
        ax.plot(m, bench.values[:, 0], color=colour, marker="o", ms=3, lw=0, label=f"{name}: -U, W")
        ax.plot(m, bench.values[:, 1], color=colour, marker="o", ms=3, lw=0)
    ax.set_title("Cantilever, end moment")
    ax.set_xlabel("M / M_max (M_max = 2 pi EI / L)")
    ax.set_ylabel("tip displacement")
    ax.legend(loc="upper left")

    ax = axes.flat[2]
    P = np.linspace(0.0, 4.0, 41)
    elastica = np.array([nb.elastica_tip(p) for p in P]) * 10.0
    ax.plot(P, elastica[:, 0], color=REFERENCE, ls="--", lw=1.0, label="elastica")
    ax.plot(P, elastica[:, 1], color=REFERENCE, ls="--", lw=1.0)
    for bench, colour, name in ((shear_q4, QUAD4, "Quad4 16 x 1"), (shear_q8, CURVED, "curved Quad8 8 x 1")):
        ax.plot(bench.load, bench.values[:, 0], color=colour, lw=1.6, label=f"{name}: -U, W")
        ax.plot(bench.load, bench.values[:, 1], color=colour, lw=1.6)
    pts = np.array([(p, *v) for p, v in shear_q4.reference.items()])
    ax.plot(pts[:, 0], pts[:, 1], "kx", label="Sze et al. (S4R)")
    ax.plot(pts[:, 0], pts[:, 2], "kx")
    ax.set_title("Cantilever, end force")
    ax.set_xlabel("P")
    ax.set_ylabel("tip displacement")
    ax.legend(loc="upper left")

    for ax, (b4, b8, title, xlabel, labels) in zip(axes.flat[3:5], (
            (slit_q4, slit_q8, "Slit annular plate, lifting line force", "line force q", ("W_A", "W_B")),
            (hemi_q4, hemi_q8, "Pinched hemisphere with 18 degree hole", "pinching force P", ("V_A", "-U_B")))):
        for bench, colour, name in ((b4, QUAD4, "Quad4"), (b8, CURVED, "curved Quad8")):
            ax.plot(bench.load, bench.values[:, 0], color=colour, lw=1.6, label=f"{name} {labels[0]}, {labels[1]}")
            ax.plot(bench.load, bench.values[:, 1], color=colour, lw=1.6, ls=(0, (4, 2)))
        pts = np.array([(p, *v) for p, v in b4.reference.items()])
        ax.plot(pts[:, 0], pts[:, 1], "kx", label="Sze et al. (S4R)")
        ax.plot(pts[:, 0], pts[:, 2], "kx")
        ax.set_title(title)
        ax.set_xlabel(xlabel)
        ax.set_ylabel("deflection")
        ax.legend(loc="lower right")

    ax = axes.flat[5]
    for bench, colour, name in ((roof_q4, QUAD4, "Quad4 16 x 16"), (roof_q8, CURVED, "curved Quad8 8 x 8")):
        ax.plot(bench.load, bench.values[:, 0] / 1e3, color=colour, lw=1.6, label=name)
    pts = np.array([(w, p[0]) for w, p in roof_q8.reference.items()])
    ax.plot(pts[:, 0], pts[:, 1] / 1e3, "kx", label="Sze et al. (S4R, Riks)")
    ax.axhline(0.0, color=REFERENCE, lw=0.8)
    ax.set_title("Hinged roof snap-through (displacement control)")
    ax.set_xlabel("centre deflection -W_C")
    ax.set_ylabel("centre load P (x 1000)")
    ax.legend(loc="upper left")

    fig.tight_layout()
    save(fig, __file__, "geometric_nonlinearity.png")


if __name__ == "__main__":
    main()
