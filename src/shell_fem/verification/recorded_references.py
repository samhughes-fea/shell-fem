"""Recorded CalculiX numbers for the benchmark plate, so CI checks against them without ``ccx``.

The plate is the one of example 07 and ``shell-fem-benchmarks``
(``verification.solver_benchmarks.build_model``, 10 x 10 Quad4, 1 kPa and a
50 K cool-down). :func:`record_calculix_plate` runs it through
:class:`~shell_fem.CalculiXKernelAdapter` and returns the numbers compared (every node's
translations and the centre element's ply stresses in fibre axes) with their provenance:
program and version, date, command and a hash of the deck the adapter wrote. Only these
numbers are kept; CalculiX's own input and output files are not.

``scripts/record_calculix_reference.py`` writes them to ``tests/golden/calculix_plate.json``;
it is the only way that file changes.
"""

from __future__ import annotations

import datetime as _dt
import hashlib
import tempfile
from pathlib import Path
from typing import Any, Dict, Mapping, Optional

import numpy as np

PLATE = {"n": 10, "pressure": 1.0e3, "delta_t": -50.0}
PROFILE_COMPONENTS = ("s11", "s22", "t12")
COMMAND = "python scripts/record_calculix_reference.py"


def plate_model():
    """The benchmark plate as an ``AnalysisModel``."""
    from shell_fem.verification.solver_benchmarks import build_model

    return build_model(int(PLATE["n"]), float(PLATE["pressure"]), float(PLATE["delta_t"]))


def calculix_deck_sha256(model=None) -> str:
    """SHA-256 of the CalculiX deck the adapter writes for ``model`` (the plate by default)."""
    from shell_fem.simulation_runner.backends import CalculiXDeckWriter

    model = model if model is not None else plate_model()
    with tempfile.TemporaryDirectory() as tmp:
        deck = CalculiXDeckWriter().write(model, Path(tmp), "asymmetric_plate")
        return hashlib.sha256(deck.path.read_bytes()).hexdigest()


def record_calculix_plate(adapter=None) -> Dict[str, Any]:
    """Run the plate through CalculiX and return the numbers to record, with provenance."""
    from shell_fem.simulation_runner.backends import CalculiXKernelAdapter

    model = plate_model()
    adapter = adapter if adapter is not None else CalculiXKernelAdapter()
    result = adapter.run(model)
    if not result.ok:
        raise RuntimeError(f"CalculiX did not run: {result.message}")
    element = model.monitor_elements[0]
    profile = result.profile(element, "material")
    return {
        "program": "CalculiX",
        "version": result.program_version,
        "recorded": _dt.date.today().isoformat(),
        "command": COMMAND,
        "input_sha256": calculix_deck_sha256(model),
        "model": dict(PLATE, title=model.title),
        "displacements": {str(n): [float(v) for v in u[:3]] for n, u in sorted(result.displacements.items())},
        "profile": {
            "element": int(element),
            "z": [float(z) for z in profile.z],
            **{c: [float(v) for v in profile.component(c)] for c in PROFILE_COMPONENTS},
        },
    }


def recorded_displacements(record: Mapping[str, Any]) -> Dict[int, np.ndarray]:
    """The recorded translations as ``{node: array([ux, uy, uz])}``."""
    return {int(n): np.asarray(u, dtype=float) for n, u in record["displacements"].items()}


def recorded_profile(record: Mapping[str, Any], source: Optional[str] = "calculix"):
    """The recorded centre-element ply stresses as a ``ThicknessProfile`` in fibre axes."""
    from shell_fem.verification.benchmark_stress import ThicknessProfile

    data = record["profile"]
    values = np.column_stack([data[c] for c in PROFILE_COMPONENTS])
    return ThicknessProfile(int(data["element"]), np.asarray(data["z"]), values,
                            PROFILE_COMPONENTS, "material", source or "")
