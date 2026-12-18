"""Reference case R5 for the section model: stress near a clamp and at a ply drop.

The aluminium box of Example 40 (0.4 x 0.2 m, 8 mm wall, 1.2 m long, clamped at the
root) under a tip shear force and a tip torque, with the spanwise membrane force of
the top wall read near the clamp; and the same box with a T300/5208 wall that drops
its two inner plies at mid-span, pulled along its axis, with the strain of the outer
surface read through the drop. The cases live in
``shell_fem.verification.section_reference_cases``.

Each runs on three meshes. Writes results.json (every number of the README and of
V12) and figures/section_reference_end_effects.png; ``--replot`` redraws.
"""

import json
import sys
import time
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from _shared.plotting import SERIES, plt, save
from shell_fem.verification import section_reference_cases as rc

HERE = Path(__file__).resolve().parent
NS = (2, 4, 8)


def solve():
    results = dict(example="44_section_reference_end_effects", box=dict(rc.BOX), tip_region=rc.TIP_REGION,
                   clamp_stations=list(rc.CLAMP_STATIONS), ply_drop=dict(rc.PLY_DROP, stack=list(rc.PLY_DROP_STACK)),
                   ply_drop_stations=list(rc.PLY_DROP_STATIONS), clamp={}, drop={})
    for n in NS:
        t0 = time.perf_counter()
        results["clamp"][str(n)] = {k: [float(x) for x in v] for k, v in rc.box_clamp_stress(n=n).items()}
        results["drop"][str(n)] = {k: [float(x) for x in v] for k, v in rc.box_ply_drop(n=n).items()}
        print(f"n = {n}: corner under shear {results['clamp'][str(n)]['shear_corner'][0]:.4f} at {rc.CLAMP_STATIONS[0]} m, "
              f"{results['clamp'][str(n)]['shear_corner_root'][0]:.4f} on the clamp line; outer strain at the drop "
              f"{results['drop'][str(n)]['outer'][3]:.4f}   ({time.perf_counter() - t0:.0f} s)", flush=True)
    return results


def figure(results):
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 3.6))
    zs = results["clamp_stations"]
    ax = axes[0]
    for j, n in enumerate(NS):
        row = results["clamp"][str(n)]
        ax.plot([0.0] + zs, row["shear_corner_root"] + row["shear_corner"], "o-", color=SERIES[j], label=f"corner, n = {n}")
        ax.plot([0.0] + zs, row["shear_centre_root"] + row["shear_centre"], "s--", color=SERIES[j], label=f"centre, n = {n}")
    ax.axhline(1.0, color="0.4", lw=0.8)
    ax.set_xlabel("distance from the clamp (m)")
    ax.set_title("Tip shear: top wall over the beam's stress", loc="left")
    ax.legend(frameon=False, fontsize=7, ncol=2)
    ax = axes[1]
    for j, n in enumerate(NS):
        row = results["clamp"][str(n)]
        ax.plot(zs, row["torque_corner"], "o-", color=SERIES[j], label=f"corner, n = {n}")
        ax.plot(zs, row["torque_quarter"], "s--", color=SERIES[j], label=f"quarter width, n = {n}")
    ax.axhline(0.0, color="0.4", lw=0.8)
    ax.set_xlabel("distance from the clamp (m)")
    ax.set_title("Tip torque: axial force over the shear flow", loc="left")
    ax.legend(frameon=False, fontsize=7, ncol=2)
    ax = axes[2]
    for j, n in enumerate(NS):
        ax.plot(results["ply_drop_stations"], results["drop"][str(n)]["outer"], "o-", color=SERIES[j], label=f"n = {n}")
    ax.axhline(1.0, color="0.4", lw=0.8)
    ax.axvline(results["ply_drop"]["z"], color="0.4", lw=0.8, ls=":")
    ax.set_xlabel("span position (m)")
    ax.set_title("Ply drop: outer strain over the uniform wall's", loc="left")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    save(fig, __file__, "section_reference_end_effects.png")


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
