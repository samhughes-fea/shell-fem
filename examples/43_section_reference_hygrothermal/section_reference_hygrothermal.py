"""Reference case R4 for the section model: heated and moisture-loaded closed tubes.

The straight elliptical kernel tube of Example 41 (chord 0.4 m, 8 mm wall, 2 m long,
clamped at the root) with five walls, under a rise of 50 K, a moisture uptake of 0.5%
by mass and a gradient of 50 K through the wall. Away from the clamp a closed tube
takes its wall's free strains, so the tip extension, the growth of the mid-span
section and the tip twist are set beside the laminate's own free strains. The cases
live in ``shell_fem.verification.section_reference_cases``.

Every tube runs on two meshes of the kernel's flat Quad4 facets. The heated aluminium
tube also runs on the curved second-order mesh, which agrees (it did not before bug
SO-002 was fixed). Writes results.json (every number of the README and of V12) and
figures/section_reference_hygrothermal.png; ``--replot`` redraws.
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
H, H_FINE = 0.1, 0.05
WALLS = ("aluminium", "cross_ply", "angle_ply", "off_axis", "sandwich")
STATES = ("heated", "moist", "gradient")
MEASURES = ("extension", "growth", "twist")


def solve():
    results = dict(example="43_section_reference_hygrothermal", tube=dict(rc.TUBE), alpha=rc.ALPHA, h=H, h_fine=H_FINE,
                   states=dict(heated="delta_temperature = 50 K", moist="delta_moisture = 0.005",
                               gradient="50 K across the wall, mid-plane unchanged"),
                   theory={}, response={}, coarse={}, curved={})
    for wall in WALLS:
        for state in STATES:
            if wall == "aluminium" and state == "moist":
                continue                                         # the aluminium card takes up no moisture
            t0 = time.perf_counter()
            key = f"{wall}/{state}"
            results["theory"][key] = rc.tube_hygrothermal_theory(wall, rc.TUBE_STATES[state])
            results["coarse"][key] = rc.tube_hygrothermal(wall, state, H)
            results["response"][key] = fine = rc.tube_hygrothermal(wall, state, H_FINE)
            print(f"{wall:<10}{state:<9}" + "  ".join(f"{k} {fine[k]:12.5e} / {results['theory'][key][k]:12.5e}" for k in MEASURES)
                  + f"   ({time.perf_counter() - t0:.0f} s)", flush=True)
    results["curved"]["aluminium/heated"] = rc.tube_hygrothermal("aluminium", "heated", H, flat=False)
    return results


def figure(results):
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 3.6))
    x = np.arange(len(WALLS))
    ax = axes[0]
    for j, measure in enumerate(("extension", "growth")):
        ratios = [results["response"][f"{w}/heated"][measure] / results["theory"][f"{w}/heated"][measure] for w in WALLS]
        ax.bar(x + 0.4 * j, ratios, 0.4, color=SERIES[j], label=measure)
    ax.axhline(1.0, color="0.4", lw=0.8)
    ax.set_ylim(0.95, 1.05)
    ax.set_xticks(x + 0.2)
    ax.set_xticklabels([w.replace("_", "-") for w in WALLS], fontsize=8)
    ax.set_title("Heated by 50 K: shell over the wall's free strain", loc="left")
    ax.legend(frameon=False)
    ax = axes[1]
    flat, curved = results["coarse"]["aluminium/heated"], results["curved"]["aluminium/heated"]
    free = results["theory"]["aluminium/heated"]["growth"]
    for j, (label, row) in enumerate((("flat Quad4 facets", flat), ("curved Quad8", curved))):
        mean = row["growth"] / free
        ax.bar([j], [row["distortion"] / free], 0.5, color=SERIES[2 + j], label=f"{label}: growth {mean:.3f}")
    ax.axhline(0.0, color="0.4", lw=0.8)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["flat", "curved"])
    ax.set_ylabel("growth along y less along x, over alpha dT")
    ax.set_title("Heated aluminium: distortion of the section", loc="left")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    save(fig, __file__, "section_reference_hygrothermal.png")


def main():
    warnings.simplefilter("ignore")
    start = time.perf_counter()
    path = HERE / "results.json"
    if "--replot" in sys.argv:
        results = json.loads(path.read_text(encoding="utf-8"))
    else:
        results = solve()
        path.write_text(json.dumps(results, indent=1) + "\n", encoding="utf-8")
    for key, fine in results["response"].items():
        theory, coarse = results["theory"][key], results["coarse"][key]
        if key.endswith("gradient"):
            continue
        print(f"{key:<20}" + "  ".join(
            f"{m} {fine[m] / theory[m]:.4f} (h = {H}: {coarse[m] / theory[m]:.4f})" for m in MEASURES if abs(theory[m]) > 1e-12))
    figure(results)
    print(f"({time.perf_counter() - start:.0f} s)")


if __name__ == "__main__":
    main()
