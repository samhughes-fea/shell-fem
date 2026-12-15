"""Write the V-manual tables of a worked example from its saved results.

A worked example that checks against a reference saves every run in its
``results.json``. At each build this extension reads that file, works out each
row's error on the finest mesh again from the saved frequencies and references,
compares it with the tolerance and writes the table that the V page includes from
``docs/v/measured/``. A row outside its tolerance is a build warning, so ``-W``
fails the build; nothing on the page is typed by hand.

Example 38 (V9) and Example 39 (V11) use it. Another example joins by adding a
writer to ``TABLES``. A writer may return several files (a dict of name to text).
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


CURVATURE_LEVELS = {"flat": "Flat", "single": "Singly curved", "double": "Doubly curved"}
CURVATURE_PROBLEMS = {
    "simply_supported_plate": ("flat", "SS plate, Navier"),
    "scordelis_lo": ("single", "Scordelis-Lo"),
    "pinched_cylinder": ("single", "Pinched cylinder"),
    "pinched_hemisphere": ("double", "Pinched hemisphere"),
    "hyperboloid_free": ("double", "Hyperboloid, free"),
    "hyperboloid_clamped": ("double", "Hyperboloid, clamped"),
}
CURVATURE_NOTE = ("<!-- Written by docs/_ext/example_results.py from examples/39_curvature_matrix/results.json; "
                  "do not edit by hand. -->")


def _curvature_claims() -> Dict[str, List[str]]:
    from shell_fem.verification.curvature_matrix import CLAIMS

    return {k: list(v) for k, v in CLAIMS.items()}


def curvature_tables(results: dict) -> tuple[Dict[str, str], List[str]]:
    """V11: coverage per element and curvature, the fine-mesh ratios, and the theory gap."""
    tol = results["tolerance"]
    runs = [r for r in results["runs"]]
    for r in runs:
        r["ratio"] = r["value"] / r["reference"]
    claims = _curvature_claims()
    failures: List[str] = []
    slender = sorted({r["slenderness"] for r in runs})
    rt = " / ".join(f"{s:g}" for s in slender)

    lines = [CURVATURE_NOTE, "", "| Element | Theory | Fine mesh | OpenSG, flat element | "
             + " | ".join(CURVATURE_LEVELS.values()) + " |", "|" + "---|" * (4 + len(CURVATURE_LEVELS))]
    for e in results["elements"]:
        cells = []
        for level in CURVATURE_LEVELS:
            fine = [r for r in runs if r["element"] == e["key"] and r["curvature"] == level and r["level"] == "fine"]
            worst = max(fine, key=lambda r: abs(r["ratio"] - 1.0))
            covered = abs(worst["ratio"] - 1.0) <= tol
            claimed = level in claims.get(e["key"], [])
            if covered != claimed:
                failures.append(f"Example 39 {e['key']} {level}: data say {'covered' if covered else 'not covered'} "
                                f"(worst {worst['ratio']:.3f}), CLAIMS say {'covered' if claimed else 'not covered'}")
            mark = "**yes**" if covered else "no"
            cells.append(f"{mark}, worst {worst['ratio']:.3f}")
        osg = results.get("opensg", {}).get(e["key"])
        osg_cell = f"{osg:.0e}" if osg is not None else "—"
        theory = "Kirchhoff-Love" if e["theory"] == "kirchhoff_love" else "Reissner-Mindlin"
        density = f"{e['meshes'][1]} × {e['meshes'][1]}" + (" spans" if e["theory"] == "kirchhoff_love" else "")
        lines.append(f"| {e['label']} | {theory} | {density} | {osg_cell} | " + " | ".join(cells) + " |")
    summary = "\n".join(lines) + "\n"

    detail = [CURVATURE_NOTE, "", "| Element | Mesh | " + " | ".join(t for _, t in CURVATURE_PROBLEMS.values()) + " |",
              "|" + "---|" * (2 + len(CURVATURE_PROBLEMS))]
    for e in results["elements"]:
        for mesh in ("regular", "distorted"):
            cells = []
            for problem in CURVATURE_PROBLEMS:
                values = []
                for s in slender:
                    r = next(r for r in runs if r["element"] == e["key"] and r["problem"] == problem
                             and r["slenderness"] == s and r["mesh"] == mesh and r["level"] == "fine")
                    text = f"{r['ratio']:.3f}"
                    values.append(text if abs(r["ratio"] - 1.0) <= tol else f"**{text}**")
                cells.append(" / ".join(values))
            detail.append(f"| {e['label']} | {mesh} | " + " | ".join(cells) + " |")
    detail_text = "\n".join(detail) + "\n"

    coarse = [CURVATURE_NOTE, "", "| Element | Mesh | " + " | ".join(t for _, t in CURVATURE_PROBLEMS.values()) + " |",
              "|" + "---|" * (2 + len(CURVATURE_PROBLEMS))]
    for e in results["elements"]:
        for mesh in ("regular", "distorted"):
            cells = []
            for problem in CURVATURE_PROBLEMS:
                values = [next(r for r in runs if r["element"] == e["key"] and r["problem"] == problem
                               and r["slenderness"] == s and r["mesh"] == mesh and r["level"] == "coarse")["ratio"]
                          for s in slender]
                cells.append(" / ".join(f"{v:.3f}" for v in values))
            coarse.append(f"| {e['label']} ({e['meshes'][0]} × {e['meshes'][0]}) | {mesh} | " + " | ".join(cells) + " |")
    coarse_text = "\n".join(coarse) + "\n"

    gap = [CURVATURE_NOTE, "", f"| Problem | Kirchhoff-Love over Reissner-Mindlin, R/t = {rt} |", "|---|---|"]
    for problem, (_, title) in CURVATURE_PROBLEMS.items():
        gap.append(f"| {title} | " + " / ".join(f"{results['theory_gap'][f'{problem}@{s:g}']:.3f}" for s in slender)
                   + " |")
    gap_text = "\n".join(gap) + "\n"
    return {"V11_summary.md": summary, "V11_fine.md": detail_text, "V11_coarse.md": coarse_text,
            "V11_theory_gap.md": gap_text}, failures


TABLES: Dict[str, tuple[str, Callable[[dict], tuple]]] = {
    "V9.md": ("examples/38_free_vibration/results.json", vibration_table),
    "V11": ("examples/39_curvature_matrix/results.json", curvature_tables),
}


def write_tables(app) -> None:
    root = Path(app.confdir).parent
    out = Path(app.confdir) / "v" / "measured"
    out.mkdir(parents=True, exist_ok=True)
    for name, (source, writer) in TABLES.items():
        written, failures = writer(json.loads((root / source).read_text(encoding="utf-8")))
        files = written if isinstance(written, dict) else {name: written}
        for file_name, text in files.items():
            target = out / file_name
            if not target.exists() or target.read_text(encoding="utf-8") != text:
                target.write_text(text, encoding="utf-8")
        for failure in failures:
            LOG.warning("V-manual check outside its tolerance: %s", failure)


def setup(app):
    app.connect("builder-inited", write_tables)
    return {"version": "1.0", "parallel_read_safe": True, "parallel_write_safe": True}
