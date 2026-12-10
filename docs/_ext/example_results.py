"""Write the V-manual tables of a worked example from its saved results.

A worked example that checks against a reference saves every run in its
``results.json``. At each build this extension reads that file, works out each
row's error on the finest mesh again from the saved frequencies and references,
compares it with the tolerance and writes the table that the V page includes from
``docs/v/measured/``. A row outside its tolerance is a build warning, so ``-W``
fails the build; nothing on the page is typed by hand.

Only Example 38 (V9) uses it so far. Another example joins by adding a writer to
``TABLES``.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Callable, Dict, List

from sphinx.util import logging

LOG = logging.getLogger(__name__)

VIBRATION_PROBLEMS = {
    "plate_simply_supported": "SS plate",
    "plate_clamped": "Clamped plate",
    "plate_cantilever": "Cantilever plate",
    "cross_ply_plate": "[0/90]s plate",
    "cylinder": "Cylinder",
}


def _worst(run: dict) -> float:
    return max(abs(f / r - 1.0) for f, r in zip(run["frequencies_hz"], run["reference_hz"]))


def vibration_table(results: dict) -> tuple[str, List[str]]:
    """V9: worst error of the first six modes, finest mesh, consistent mass, per element and problem."""
    runs = [r for r in results["runs"] if r["mass"] == "consistent"]
    elements = list(dict.fromkeys(r["element"] for r in runs))
    failures = []
    header = "| Element | Mesh n | " + " | ".join(VIBRATION_PROBLEMS.values()) + " | Tolerance | Result |"
    note = ("<!-- Written by docs/_ext/example_results.py from examples/38_free_vibration/results.json; "
            "do not edit by hand. -->")
    lines = [note, "", header, "|" + "---|" * (len(VIBRATION_PROBLEMS) + 4)]
    for element in elements:
        cells, n, passed = [], None, 0
        for problem in VIBRATION_PROBLEMS:
            ladder = [r for r in runs if r["element"] == element and r["problem"] == problem]
            finest = max(ladder, key=lambda r: r["n"])
            n = finest["n"]
            tolerance = results["tolerance"][finest["family"]]
            error = _worst(finest)
            if error <= tolerance:
                passed += 1
            else:
                failures.append(f"Example 38 {problem} {element}: {error:.2%} > {tolerance:.0%}")
            cells.append(f"{error * 100:.2f} %")
        verdict = "pass" if passed == len(VIBRATION_PROBLEMS) else f"**{len(VIBRATION_PROBLEMS) - passed} fail**"
        lines.append(f"| {element} | {n} | " + " | ".join(cells) + f" | {tolerance * 100:.0f} % | {verdict} |")
    return "\n".join(lines) + "\n", failures


TABLES: Dict[str, tuple[str, Callable[[dict], tuple[str, List[str]]]]] = {
    "V9.md": ("examples/38_free_vibration/results.json", vibration_table),
}


def write_tables(app) -> None:
    root = Path(app.confdir).parent
    out = Path(app.confdir) / "v" / "measured"
    out.mkdir(parents=True, exist_ok=True)
    for name, (source, writer) in TABLES.items():
        text, failures = writer(json.loads((root / source).read_text(encoding="utf-8")))
        target = out / name
        if not target.exists() or target.read_text(encoding="utf-8") != text:
            target.write_text(text, encoding="utf-8")
        for failure in failures:
            LOG.warning("V-manual check outside its tolerance: %s", failure)


def setup(app):
    app.connect("builder-inited", write_tables)
    return {"version": "1.0", "parallel_read_safe": True, "parallel_write_safe": True}
