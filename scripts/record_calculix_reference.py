"""Record CalculiX's numbers for the benchmark plate in tests/golden/calculix_plate.json.

    python scripts/record_calculix_reference.py

Needs ``ccx`` on PATH. Commit the regenerated file in a pull request labelled
``golden-change``, with the reason in the changelog. See
``shell_fem.verification.recorded_references`` and the V7 manual page.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

from shell_fem.verification.recorded_references import record_calculix_plate

OUT = Path(__file__).resolve().parents[1] / "tests" / "golden" / "calculix_plate.json"


def main() -> None:
    record = record_calculix_plate()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(record, indent=1)
    # one line per list of numbers, so the file diffs node by node
    text = re.sub(r"\[\s+([^\[\]{}]*?)\s+\]", lambda m: "[" + re.sub(r"\s*\n\s*", " ", m.group(1)) + "]", text)
    OUT.write_text(text + "\n", encoding="utf-8")
    print(f"wrote {OUT} (CalculiX {record['version']})")


if __name__ == "__main__":
    main()
