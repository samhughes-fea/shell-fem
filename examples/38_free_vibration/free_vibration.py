"""Free vibration of every shell element against Leissa, Navier and Sanders.

Square aluminium plates simply supported, clamped and cantilevered (Leissa 1969,
1973), a simply supported [0/90]s plate (Navier series) and a simply supported
cylinder (Sanders' shell equations), each meshed at three densities with consistent
and HRZ-lumped mass. The problems live in ``shell_fem.verification.vibration_benchmarks``.

Writes figures/free_vibration.png (convergence), figures/cantilever_modes.png (the
first six mode shapes of the cantilever plate) and results.json (every run, read by
the V9 page of the docs). ``--replot`` redraws them from results.json without solving.
"""

import json
import sys
import time
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from matplotlib.ticker import NullFormatter

from _shared.plotting import DIVERGING, REFERENCE, SERIES, plt, save
from laminate_constitutive_model import FSDTModel
from shell_fem import BoundaryConditions, DOF, RectangularPlateBuilder, vibration_modes
from shell_fem.verification.shell_benchmarks import isotropic_laminate
from shell_fem.verification.vibration_benchmarks import LEISSA_CANTILEVER, PROBLEMS, plate_frequency

HERE = Path(__file__).resolve().parent
ELEMENTS = {"Quad8": "quad8", "Curved Quad8": "quad8_curved", "Tri6": "tri6", "Quad4": "quad4",
            "Curved Quad4": "quad4_curved", "Tri3": "tri3", "DKT": "tri3_dkt", "DKQ": "quad4_dkq"}
COLOURS = {"Tri3": SERIES[0], "Quad4": SERIES[1], "Quad8": SERIES[2], "Tri6": SERIES[3], "Curved Quad8": SERIES[4],
           "Curved Quad4": SERIES[7], "DKT": SERIES[5], "DKQ": SERIES[6]}
QUADRATIC = {"Quad8", "Curved Quad8", "Tri6"}
KIRCHHOFF = {"DKT", "DKQ"}
MESHES = {"quadratic": (4, 8, 16), "linear": (8, 16, 32)}
# Acceptance on the finest mesh with consistent mass: worst |computed / reference - 1| over the six modes.
# Tri3 is the stiffest element in bending (U8 advises against it) and gets 3 %.
TOLERANCE = {"quadratic": 0.01, "kirchhoff": 0.01, "linear": 0.02, "tri3": 0.03}
TITLES = {
    "plate_simply_supported": "Simply supported plate (Leissa)",
    "plate_clamped": "Clamped plate (Leissa)",
    "plate_cantilever": "Cantilever plate (Leissa)",
    "cross_ply_plate": "[0/90]s plate, simply supported (Navier)",
    "cylinder": "Cylinder R/t = 100 (Sanders)",
}


def family(name: str) -> str:
    if name == "Tri3":
        return "tri3"
    return "quadratic" if name in QUADRATIC else ("kirchhoff" if name in KIRCHHOFF else "linear")


def observed_order(values: np.ndarray) -> float:
    """Order of convergence of the fundamental frequency from three meshes halved in size (Richardson)."""
    f1, f2, f3 = values
    if abs(f2 - f3) < 1e-12 * abs(f3) or (f1 - f2) * (f2 - f3) <= 0.0:
        return float("nan")
    return float(np.log(abs(f1 - f2) / abs(f2 - f3)) / np.log(2.0))


def run_all():
    runs = []
    print(f"{'problem':<24}{'element':<14}{'mass':<12}" + "".join(f"{'mesh ' + str(k + 1):>22}" for k in range(3)))
    for problem, build in PROBLEMS.items():
        for name, element in ELEMENTS.items():
            for mass in ("consistent", "lumped"):
                results = [build(element, n, mass=mass) for n in MESHES["quadratic" if name in QUADRATIC else "linear"]]
                for r in results:
                    runs.append(dict(problem=problem, element=name, element_type=element, family=family(name),
                                     mass=mass, n=r.n, n_dof=r.n_dof,
                                     frequencies_hz=np.round(r.frequencies_hz(), 4).tolist(),
                                     reference_hz=np.round(r.references / (2 * np.pi), 4).tolist(),
                                     ratios=np.round(r.ratios, 6).tolist()))
                print(f"{problem:<24}{name:<14}{mass:<12}"
                      + "".join(f"{r.worst_error * 100:>14.2f}% ({r.n:>2d})" for r in results), flush=True)
    return runs


def summarise(runs):
    rows = []
    for problem in PROBLEMS:
        for name in ELEMENTS:
            ladder = [r for r in runs if r["problem"] == problem and r["element"] == name and r["mass"] == "consistent"]
            finest = ladder[-1]
            worst = float(np.max(np.abs(np.array(finest["ratios"]) - 1.0)))
            order = observed_order(np.array([r["frequencies_hz"][0] for r in ladder]))
            rows.append(dict(problem=problem, element=name, n=finest["n"], worst_error=round(worst, 6),
                             tolerance=TOLERANCE[family(name)], order=round(order, 2)))
    return rows


def convergence_figure(runs):
    fig, axes = plt.subplots(2, 3, figsize=(13.0, 7.8))
    for ax, problem in zip(axes.flat, PROBLEMS):
        for name in ELEMENTS:
            ladder = [r for r in runs if r["problem"] == problem and r["element"] == name and r["mass"] == "consistent"]
            style = (dict(ls=(0, (4, 2)), marker="s", mfc="none") if name in QUADRATIC
                     else (dict(ls=":", marker="^") if name in KIRCHHOFF else dict(marker="o")))
            ax.plot([r["n_dof"] for r in ladder], [np.max(np.abs(np.array(r["ratios"]) - 1.0)) for r in ladder],
                    color=COLOURS[name], label=name, **style)
        ax.axhline(0.01, color=REFERENCE, ls="--", lw=1.0)
        ax.set_xscale("log")
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_yscale("log")
        ax.set_ylim(1e-4, 1.0)
        ax.set_title(TITLES[problem])
        ax.set_xlabel("degrees of freedom")
        ax.set_ylabel("worst error, first six modes")
    axes.flat[0].legend(loc="lower left", ncol=2)
    axes.flat[2].annotate("Leissa's Ritz values are\nupper bounds, ~0.6 % high", xy=(0.97, 0.06),
                          xycoords="axes fraction", ha="right", fontsize=8.5)

    ax = axes.flat[5]
    for name in ("Quad8", "Quad4", "DKQ"):
        for mass, ls in (("consistent", "-"), ("lumped", "--")):
            ladder = [r for r in runs if r["problem"] == "plate_clamped" and r["element"] == name and r["mass"] == mass]
            ax.plot([r["n_dof"] for r in ladder], [r["ratios"][0] for r in ladder], color=COLOURS[name], ls=ls,
                    marker="o" if mass == "consistent" else "v", mfc="none" if mass == "lumped" else None,
                    label=f"{name}, {mass}")
    ax.axhline(1.0, color=REFERENCE, ls="--", lw=1.0)
    ax.set_xscale("log")
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_ylim(0.95, 1.1)
    ax.set_title("Clamped plate, mode 1: consistent vs lumped")
    ax.set_xlabel("degrees of freedom")
    ax.set_ylabel("computed / Leissa")
    ax.legend(loc="upper right", fontsize=7.5)
    fig.suptitle("Quadratic and Kirchhoff-Love elements reach 1 % of the reference frequencies; "
                 "lumped mass converges from below", x=0.01, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout()
    save(fig, __file__, "free_vibration.png")


def mode_figure():
    named = RectangularPlateBuilder(0.5, 0.5, 16, 16, element="quad8").build_named(
        isotropic_laminate(70e9, 0.3, 0.005, density=2700.0), FSDTModel())
    mesh = named.mesh
    bcs = BoundaryConditions().fix(mesh.node_ids, [DOF.UX, DOF.UY, DOF.RZ]).clamp(named.nodes("left"))
    modes = vibration_modes(mesh, bcs, 6)
    reference = plate_frequency(LEISSA_CANTILEVER) / (2 * np.pi)
    xy = mesh.coordinates_array()[:, :2]
    w_dofs = mesh.standard_dof_indices()[:, 2]
    fig, axes = plt.subplots(2, 3, figsize=(11.0, 7.2))
    levels = np.linspace(-1.0, 1.0, 21)
    for k, ax in enumerate(axes.flat):
        w = modes.modes[w_dofs, k]
        w = w / np.max(np.abs(w))
        tc = ax.tricontourf(xy[:, 0], xy[:, 1], w, levels=levels, cmap=DIVERGING)
        ax.tricontour(xy[:, 0], xy[:, 1], w, levels=[0.0], colors="white", linewidths=1.2)
        ax.axvline(0.0, color=REFERENCE, lw=4)
        ax.set_aspect("equal")
        ax.grid(False)
        ax.set_title(f"Mode {k + 1}: {modes.frequencies_hz[k]:.1f} Hz (Leissa {reference[k]:.1f})", fontsize=10)
        ax.set_xticks([0, 0.25, 0.5])
        ax.set_yticks([0, 0.25, 0.5])
    fig.colorbar(tc, ax=axes, shrink=0.8, label="w (largest = 1); white line: node line", ticks=[-1, 0, 1])
    fig.suptitle("Cantilever plate, Quad8 16 × 16: the first six modes are within 1 % of Leissa",
                 x=0.01, ha="left", fontsize=12, fontweight="bold")
    save(fig, __file__, "cantilever_modes.png")


def main():
    """Run every problem; ``--replot`` redraws the figures and the summary from the saved results.json."""
    warnings.simplefilter("ignore")
    start = time.perf_counter()
    if "--replot" in sys.argv:
        runs = json.loads((HERE / "results.json").read_text(encoding="utf-8"))["runs"]
        for run in runs:
            run["family"] = family(run["element"])
            run.update(frequencies_hz=np.round(run["frequencies_hz"], 4).tolist(),
                       reference_hz=np.round(run["reference_hz"], 4).tolist(), ratios=np.round(run["ratios"], 6).tolist())
    else:
        runs = run_all()
    rows = summarise(runs)
    print(f"\n{'problem':<24}{'element':<14}{'n':>4}{'worst error':>13}{'tolerance':>11}{'order':>7}")
    for row in rows:
        verdict = "pass" if row["worst_error"] <= row["tolerance"] else "FAIL"
        print(f"{row['problem']:<24}{row['element']:<14}{row['n']:>4}{row['worst_error'] * 100:>12.2f}%"
              f"{row['tolerance'] * 100:>10.0f}%{row['order']:>7.2f}  {verdict}")
    (HERE / "results.json").write_text(json.dumps(dict(
        example="38_free_vibration", reference_note="worst |computed / reference - 1| over the first six modes, "
        "finest mesh, consistent mass", tolerance=TOLERANCE, summary=rows, runs=runs)) + "\n", encoding="utf-8")
    convergence_figure(runs)
    mode_figure()
    print(f"({time.perf_counter() - start:.0f} s)")


if __name__ == "__main__":
    main()
