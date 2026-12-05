#!/usr/bin/env python3
"""Run every example in order and report which ones succeeded.

Usage: python examples/run_all.py

With ``EXAMPLES_LANE=fast`` (CI's pull request fast lane) the examples in ``SLOW``
are left out; ``main``, the nightly run and ``full-ci`` run them all.
"""

import os
import runpy
import sys
import time
import traceback
from pathlib import Path

HERE = Path(__file__).resolve().parent

# Examples that take over about a minute on CI (the run's timings); update the
# list when timings move.
SLOW = {
    "08_open_hole_gmsh",  # 211 s
    "17_pagano_benchmark",  # 100 s
    "18_element_comparison",  # 459 s
    "20_blade_beam_properties",  # 161 s
    "21_spar_cap_ply_drops",  # 221 s
    "23_blade_segment",  # 115 s
}


def main() -> int:
    scripts = sorted(p for p in HERE.glob("[0-9][0-9]_*/*.py"))
    if os.environ.get("EXAMPLES_LANE") == "fast":
        left_out = sorted({s.parent.name for s in scripts} & SLOW)
        scripts = [s for s in scripts if s.parent.name not in SLOW]
        print(f"Fast lane: {len(left_out)} slow examples left out ({', '.join(left_out)}).")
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
