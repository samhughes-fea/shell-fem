"""Reference case R3 for the section model: tapered and cored closed tubes.

The elliptical kernel tube of Example 41 (chord 0.4 m, 8 mm wall, 2 m long, clamped at
the root), straight and with its chord tapering linearly to half at the tip, with an
aluminium wall and a sandwich wall (two [0/90] carbon faces of 1 mm on 6 mm of PVC
foam). Each takes a uniform force per span along x, y and z and a uniform torque as a
Bredt shear flow; the tip translation and twist are read. The cases live in
``shell_fem.verification.section_reference_cases``.

Every tube runs on two meshes, and the aluminium ones are set beside beam theory
integrated along the tapering section. Writes results.json (every number of the README
and of V12) and figures/section_reference_taper_core.png; ``--replot`` redraws.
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
H, H_FINE = 0.2, 0.1
SHAPES = ("straight", "tapered")
WALLS = ("aluminium", "sandwich")
LABELS = {"fx": "u under fx", "fy": "v under fy", "fz": "w under fz", "mz": "twist under mz"}


def solve():
    results = dict(example="42_section_reference_taper_core", tube=dict(rc.TUBE), taper=rc.TUBE_VARIANTS["tapered"]["taper"],
                   sandwich=dict(rc.SANDWICH), load=rc.TUBE_LOAD, h=H, h_fine=H_FINE,
                   beam_theory={"straight": rc.tube_beam_theory(), "tapered": rc.tube_beam_theory(taper=0.5)},
                   response={}, mesh_change={})
    for wall in WALLS:
        for shape in SHAPES:
            t0 = time.perf_counter()
            coarse, fine = rc.tube_response(shape, wall, H), rc.tube_response(shape, wall, H_FINE)
            key = f"{wall}/{shape}"
            results["response"][key] = {k: [float(x) for x in v] for k, v in fine.items()}
            results["mesh_change"][key] = rc.tube_mesh_change(coarse, fine)
            line = "  ".join(f"{1e6 * fine[name][k]:11.3f}" for k, name in enumerate(rc.TUBE_LOADS))
            print(f"{wall:<10}{shape:<10}{line}   change from h = {H}: {100 * results['mesh_change'][key]:.3f}%"
                  f"   ({time.perf_counter() - t0:.0f} s)", flush=True)
    return results


def figure(results):
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 3.6))
    x = np.arange(len(rc.TUBE_LOADS))
    ax = axes[0]
    for j, shape in enumerate(SHAPES):
        ratios = [results["response"][f"aluminium/{shape}"][name][k] / results["beam_theory"][shape][name]
                  for k, name in enumerate(rc.TUBE_LOADS)]
        ax.bar(x + 0.4 * j, ratios, 0.4, color=SERIES[j], label=shape)
    ax.axhline(1.0, color="0.4", lw=0.8)
    ax.set_ylim(0.95, 1.03)
    ax.set_xticks(x + 0.2)
    ax.set_xticklabels([LABELS[n] for n in rc.TUBE_LOADS], fontsize=8)
    ax.set_title("Aluminium: shell over beam theory", loc="left")
    ax.legend(frameon=False)
    ax = axes[1]
    for j, wall in enumerate(WALLS):
        ratios = [results["response"][f"{wall}/tapered"][name][k] / results["response"][f"{wall}/straight"][name][k]
                  for k, name in enumerate(rc.TUBE_LOADS)]
        ax.bar(x + 0.4 * j, ratios, 0.4, color=SERIES[2 + j], label=wall)
    ax.axhline(1.0, color="0.4", lw=0.8)
    ax.set_xticks(x + 0.2)
    ax.set_xticklabels([LABELS[n] for n in rc.TUBE_LOADS], fontsize=8)
    ax.set_title("Tapered over straight", loc="left")
    ax.legend(frameon=False)
    fig.tight_layout()
    save(fig, __file__, "section_reference_taper_core.png")


def main():
    warnings.simplefilter("ignore")
    start = time.perf_counter()
    path = HERE / "results.json"
    if "--replot" in sys.argv:
        results = json.loads(path.read_text(encoding="utf-8"))
    else:
        results = solve()
        path.write_text(json.dumps(results, indent=1) + "\n", encoding="utf-8")
    for shape in SHAPES:
        print(f"aluminium {shape} over beam theory: " + ", ".join(
            f"{name} {results['response'][f'aluminium/{shape}'][name][k] / results['beam_theory'][shape][name]:.4f}"
            for k, name in enumerate(rc.TUBE_LOADS)))
    figure(results)
    print(f"({time.perf_counter() - start:.0f} s)")


if __name__ == "__main__":
    main()
