#!/usr/bin/env python3
"""Run every example in order and report which ones succeeded.

Usage: python examples/run_all.py

With ``EXAMPLES_LANE=fast`` (CI's pull request fast lane) the examples in ``SLOW``,
which take over about a minute each, are left out; ``full`` or unset runs them all.
CI's examples job runs as parallel shards: with ``EXAMPLES_SHARDS`` above 1 only share
``EXAMPLES_SHARD`` (from 1) runs, balanced by ``RUN_TIMES``, so every example runs in one shard.
"""

import os
import runpy
import sys
import time
import traceback
from pathlib import Path

HERE = Path(__file__).resolve().parent

# Over about a minute each on a CI runner (whole blades, convergence ladders, element sweeps).
SLOW = {
    "08_open_hole_gmsh",
    "17_pagano_benchmark",
    "18_element_comparison",
    "20_blade_beam_properties",
    "21_spar_cap_ply_drops",
    "23_blade_segment",
    "27_shell_obstacle_course",
    "28_linear_buckling",
    "29_full_blade_loading",
    "30_mesh_convergence",
    "31_ply_failure",
    "32_full_blade_calculix",
    "33_geometric_nonlinearity",
    "34_isogeometric_blade",
    "36_blade_element_comparison",
    "38_free_vibration",
    "39_curvature_matrix",
    "40_section_reference_boxes",
    "41_section_reference_tubes",
    "42_section_reference_taper_core",
    "43_section_reference_hygrothermal",
    "45_fibre_rule_tube",
    "46_spinning_structures",
    "48_blade_dkt_triangles",
}

# Too long for any CI job, so CI (EXAMPLES_LANE set) never runs them: the collapse study takes
# about 5 hours on one core. Run them by hand after a change that touches them.
BY_HAND = {"35_blade_collapse"}

# Rough seconds of an example on a CI runner, used only to balance the shards. One not listed
# counts as SLOW_TIME or QUICK_TIME; refresh the table when the shards drift apart.
RUN_TIMES = {
    "08": 390, "15": 65, "17": 135, "18": 865, "20": 205, "21": 315, "23": 130, "27": 635, "28": 215, "29": 110,
    "30": 910, "31": 170, "32": 240, "33": 225, "34": 325, "36": 465, "38": 395, "39": 4185, "40": 165, "41": 575,
    "42": 100, "43": 240, "45": 530, "46": 400, "47": 60, "48": 2400, "49": 60,
}
SLOW_TIME, QUICK_TIME = 150, 10


def run_time(script: Path) -> float:
    return RUN_TIMES.get(script.parent.name[:2], SLOW_TIME if script.parent.name in SLOW else QUICK_TIME)


def shard_of(scripts: list[Path], shard: int, shards: int) -> list[Path]:
    """The scripts of one shard (1-based) of ``shards``: longest first onto the least loaded."""
    if not 1 <= shard <= shards:
        raise SystemExit(f"EXAMPLES_SHARD {shard} is not between 1 and {shards}")
    load = [0.0] * shards
    owner = {}
    for script in sorted(scripts, key=lambda s: (-run_time(s), str(s))):
        i = min(range(shards), key=lambda k: (load[k], k))
        load[i] += run_time(script)
        owner[script] = i
    return [s for s in scripts if owner[s] == shard - 1]


def main() -> int:
    scripts = sorted(p for p in HERE.glob("[0-9][0-9]_*/*.py"))
    if os.environ.get("EXAMPLES_LANE"):
        scripts = [p for p in scripts if p.parent.name not in BY_HAND]
        print(f"Run by hand only: {', '.join(sorted(BY_HAND))}")
    if os.environ.get("EXAMPLES_LANE") == "fast":
        skipped = sorted({p.parent.name for p in scripts} & SLOW)
        scripts = [p for p in scripts if p.parent.name not in SLOW]
        print(f"Fast lane: leaving out {len(skipped)} slow examples: {', '.join(skipped)}")
    shards = int(os.environ.get("EXAMPLES_SHARDS") or 1)
    if shards > 1:
        shard = int(os.environ.get("EXAMPLES_SHARD") or 0)
        scripts = shard_of(scripts, shard, shards)
        print(f"Shard {shard} of {shards}: {', '.join(s.parent.name[:2] for s in scripts) or 'no examples'}")
    failures = []
    for script in scripts:
        print(f"\n=== {script.parent.name} ===", flush=True)
        start = time.perf_counter()
        try:
            runpy.run_path(str(script), run_name="__main__")
        except SystemExit as exc:  # a clean exit (e.g. an example skipped without private data) is not a failure
            if exc.code not in (0, None):
                failures.append(script.parent.name)
        except Exception:  # keep going so one broken example does not hide the rest
            traceback.print_exc()
            failures.append(script.parent.name)
        print(f"({time.perf_counter() - start:.1f} s)", flush=True)
    print(f"\n{len(scripts) - len(failures)} of {len(scripts)} examples ran" + (f"; failed: {', '.join(failures)}" if failures else ""))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
