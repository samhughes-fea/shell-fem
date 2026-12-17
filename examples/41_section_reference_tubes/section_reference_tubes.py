"""Reference case R2 for the section model: curved and pretwisted closed tubes, isotropic and laminated.

A single-cell elliptical tube from the geometry kernel (chord 0.4 m, 2 to 1, 8 mm wall,
2 m long), clamped at the root, in four shapes (straight, pretwisted by 30 degrees,
curved, and both) and four walls (aluminium and three T300/5208 stacks). Each takes a
uniform force per span along x, y and z and a uniform torque about z; the tip
translation and twist of each make a 4 x 4 flexibility table per tube. The cases live
in ``shell_fem.verification.section_reference_cases``.

The straight aluminium tube is set beside beam theory, and every aluminium shape is
run on a second mesh. Writes results.json (every number of the README and of V12)
and figures/section_reference_tubes.png; ``--replot`` redraws without solving.
"""

import json
import sys
import time
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from _shared.plotting import SERIES, plt, save
from shell_fem.verification import section_reference_cases as rc

HERE = Path(__file__).resolve().parent
H, H_FINE = 0.2, 0.1      # kernel mesh sizes: 20 and 40 sections along the span
LABELS = {"fx": "u under fx", "fy": "v under fy", "fz": "w under fz", "mz": "twist under mz"}


def solve():
    results = dict(example="41_section_reference_tubes", tube=dict(rc.TUBE), variants=rc.TUBE_VARIANTS,
                   walls={k: (list(v) if v else None) for k, v in rc.TUBE_WALLS.items()}, load=rc.TUBE_LOAD,
                   h=H, h_fine=H_FINE, beam_theory=rc.tube_beam_theory(), response={}, mesh_change={})
    for wall in rc.TUBE_WALLS:
        for variant in rc.TUBE_VARIANTS:
            t0 = time.perf_counter()
            r = rc.tube_response(variant, wall, H)
            results["response"][f"{wall}/{variant}"] = {k: [float(x) for x in v] for k, v in r.items()}
            line = "  ".join(f"{1e6 * r[name][k]:10.3f}" for k, name in enumerate(rc.TUBE_LOADS))
            print(f"{wall:<10}{variant:<18}{line}   ({time.perf_counter() - t0:.0f} s)", flush=True)
            if wall == "aluminium":
                change = rc.tube_mesh_change(r, rc.tube_response(variant, wall, H_FINE))
                results["mesh_change"][variant] = change
                print(f"{'':<28}largest change of a direct term on h = {H_FINE}: {100 * change:.3f}%", flush=True)
    return results


def figure(results):
    fig, axes = plt.subplots(1, 4, figsize=(14.0, 3.6))
    variants = list(results["variants"])
    width = 0.8 / len(results["walls"])
    for k, (ax, name) in enumerate(zip(axes, rc.TUBE_LOADS)):
        for j, wall in enumerate(results["walls"]):
            base = results["response"][f"{wall}/straight"][name][k]
            values = [results["response"][f"{wall}/{v}"][name][k] / base for v in variants]
            ax.bar(np.arange(len(variants)) + j * width, values, width, color=SERIES[j], label=wall.replace("_", "-"))
        ax.axhline(1.0, color="0.4", lw=0.8)
        ax.set_xticks(np.arange(len(variants)) + 0.4 - width / 2)
        ax.set_xticklabels([v.replace("_", "\n") for v in variants], fontsize=8)
        ax.set_title(LABELS[name], loc="left")
        ax.set_ylabel("over the straight tube")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=len(labels), frameon=False, bbox_to_anchor=(0.5, 1.06))
    fig.tight_layout()
    save(fig, __file__, "section_reference_tubes.png")


def main():
    warnings.simplefilter("ignore")
    start = time.perf_counter()
    path = HERE / "results.json"
    if "--replot" in sys.argv:
        results = json.loads(path.read_text(encoding="utf-8"))
    else:
        results = solve()
        path.write_text(json.dumps(results, indent=1) + "\n", encoding="utf-8")
    beam = results["beam_theory"]
    straight = results["response"]["aluminium/straight"]
    print("straight aluminium tube over beam theory: "
          + ", ".join(f"{name} {straight[name][k] / beam[name]:.4f}" for k, name in enumerate(rc.TUBE_LOADS)))
    figure(results)
    print(f"({time.perf_counter() - start:.0f} s)")


if __name__ == "__main__":
    main()
