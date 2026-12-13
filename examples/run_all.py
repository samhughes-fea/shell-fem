#!/usr/bin/env python3
"""Run every example in order and report which ones succeeded.

Usage: python examples/run_all.py

With ``EXAMPLES_LANE=fast`` (CI's pull request fast lane) the examples in ``SLOW``,
which take over about a minute each, are left out; ``full`` or unset runs them all.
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
    "33_geometric_nonlinearity",
    "34_isogeometric_blade",
    "35_blade_collapse",
    "36_blade_element_comparison",
    "38_free_vibration",
}


def main() -> int:
    scripts = sorted(p for p in HERE.glob("[0-9][0-9]_*/*.py"))
    if os.environ.get("EXAMPLES_LANE") == "fast":
        skipped = sorted({p.parent.name for p in scripts} & SLOW)
        scripts = [p for p in scripts if p.parent.name not in SLOW]
        print(f"Fast lane: leaving out {len(skipped)} slow examples: {', '.join(skipped)}")
    failures = []
    for script in scripts:
        print(f"\n=== {script.parent.name} ===")
        start = time.perf_counter()
        try:
            runpy.run_path(str(script), run_name="__main__")
        except SystemExit as exc:  # a clean exit (e.g. an example skipped without private data) is not a failure
            if exc.code not in (0, None):
                failures.append(script.parent.name)
        except Exception:  # keep going so one broken example does not hide the rest
            traceback.print_exc()
            failures.append(script.parent.name)
        print(f"({time.perf_counter() - start:.1f} s)")
    print(f"\n{len(scripts) - len(failures)} of {len(scripts)} examples ran" + (f"; failed: {', '.join(failures)}" if failures else ""))
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
