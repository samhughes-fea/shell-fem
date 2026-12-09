"""The native solver against CalculiX's recorded numbers for the benchmark plate (V7).

``tests/golden/calculix_plate.json`` holds what CalculiX printed for the plate of
example 07, with its version and the hash of the deck it was given. These tests run
without CalculiX; the ``external`` one regenerates the numbers where ``ccx`` is installed.
"""

import json
import shutil
from pathlib import Path

import pytest

from shell_fem import CalculiXKernelAdapter, NativePythonKernelAdapter, StressDistributionVerifier
from shell_fem.verification.recorded_references import (
    calculix_deck_sha256,
    plate_model,
    record_calculix_plate,
    recorded_displacements,
    recorded_profile,
)

GOLDEN = Path(__file__).resolve().parent / "golden" / "calculix_plate.json"


@pytest.fixture(scope="module")
def record():
    return json.loads(GOLDEN.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def native():
    result = NativePythonKernelAdapter().run(plate_model())
    assert result.ok, result.message
    return result


def test_recorded_file_carries_its_provenance(record):
    assert record["program"] == "CalculiX" and record["version"]
    assert record["recorded"] and record["command"].startswith("python scripts/")


def test_recorded_numbers_match_the_deck_written_today(record):
    # A changed deck writer means the recorded numbers no longer describe this model:
    # regenerate them with scripts/record_calculix_reference.py (golden-change).
    assert calculix_deck_sha256() == record["input_sha256"]


def test_native_solver_agrees_with_recorded_calculix(record, native):
    verifier = StressDistributionVerifier()
    stats = verifier.compare_displacements(native.displacements, recorded_displacements(record))
    # V7: CalculiX is about 1% more flexible (UX 0.49%, UY 0.58%, UZ 1.12% of the peak).
    for name in ("UX", "UY", "UZ"):
        assert stats[name].normalized_max_error < 0.02, (name, stats[name])
    profile = recorded_profile(record)
    ply = verifier.compare_profiles(native.profile(profile.element_id, "material"), profile, ("s11", "s22"))
    # V7: sigma_11 1.64%, sigma_22 0.36% at the centre element. t12 is recorded but not
    # gated, as in V7: its peak is 1% of sigma_11's and the two codes sample it at
    # different points of the element.
    assert ply["s11"].normalized_max_error < 0.03, ply["s11"]
    assert ply["s22"].normalized_max_error < 0.03, ply["s22"]


@pytest.mark.external
@pytest.mark.skipif(shutil.which("ccx") is None, reason="CalculiX (ccx) is not installed")
def test_calculix_reproduces_its_recorded_numbers(record, tmp_path):
    fresh = record_calculix_plate(CalculiXKernelAdapter(work_dir=tmp_path))
    if fresh["version"] != record["version"]:
        pytest.skip(f"installed CalculiX {fresh['version']} differs from the recorded {record['version']}")
    stats = StressDistributionVerifier().compare_displacements(recorded_displacements(record),
                                                                recorded_displacements(fresh))
    for name, stat in stats.items():
        assert stat.normalized_max_error < 1e-5, (name, stat)
