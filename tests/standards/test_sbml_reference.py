"""The published reference model, pinned and runnable.

Everything the slice claims about reproducing Dalla Man 2007 rests on this
file being the exact bytes that were validated, and on roadrunner being able
to run them. Both are asserted here.
"""

import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from backend.simulation.standards.sbml_reference import (
    ReferenceDrift,
    load_golden,
    load_reference,
    save_golden,
    verify_checksum,
)

REPO = Path(__file__).resolve().parents[2]
MODEL = REPO / "models" / "published" / "BIOMD0000000379.xml"
MANIFEST = REPO / "models" / "published" / "manifest.json"


def test_checksum_matches_manifest():
    verify_checksum(MODEL, MANIFEST)


def test_checksum_mismatch_raises(tmp_path):
    corrupted = tmp_path / "BIOMD0000000379.xml"
    shutil.copy(MODEL, corrupted)
    data = bytearray(corrupted.read_bytes())
    data[-2] ^= 0x01  # flip one bit in one byte
    corrupted.write_bytes(bytes(data))

    with pytest.raises(ReferenceDrift) as excinfo:
        verify_checksum(corrupted, MANIFEST)

    assert "BIOMD0000000379.xml" in str(excinfo.value)


def test_reference_exposes_glucose_and_insulin():
    species_map = json.loads(MANIFEST.read_text())["species_map"]
    model = load_reference(MODEL)

    available = model.available_ids()
    assert species_map["plasma_glucose"] in available
    assert species_map["plasma_insulin"] in available


def test_postprandial_glucose_peaks_then_returns():
    model = load_reference(MODEL)
    traj = model.simulate(t_end_min=420.0, n_points=421, rtol=1e-9, atol=1e-11)

    glucose = traj.plasma_glucose
    basal = glucose[0]
    peak_index = int(glucose.argmax())

    assert glucose.max() > basal, "glucose must rise after the meal"
    assert traj.time[peak_index] < 120.0, (
        f"glucose peaks at t={traj.time[peak_index]} min, expected before 120"
    )
    assert abs(glucose[-1] - basal) / basal < 0.15, (
        f"glucose at 420 min ({glucose[-1]:.2f}) is not within 15% of "
        f"basal ({basal:.2f})"
    )


@pytest.mark.parametrize(
    "relative_path",
    ["models/published/BIOMD0000000379.xml", "tests/fixtures/reference_trajectory.npz"],
)
def test_pinned_artifacts_are_exempt_from_line_ending_conversion(relative_path):
    """Git must not rewrite the artifacts the reproducibility claim rests on.

    If `text` is left at `auto`, a fresh clone on Windows checks the SBML out
    with CRLF, its SHA-256 no longer matches the manifest, and every test
    fails with ReferenceDrift on a machine where nothing is actually wrong.
    Git applies the LAST matching .gitattributes line, so a trailing
    `* text=auto` silently overrides the specific rules above it.
    """
    result = subprocess.run(
        ["git", "check-attr", "text", "--", relative_path],
        cwd=REPO,
        capture_output=True,
        text=True,
        check=True,
    )
    assert result.stdout.strip().endswith(("unset", "unspecified")), (
        f"{relative_path} would be line-ending converted: {result.stdout.strip()}"
    )


def test_lockfile_is_pinned_to_one_line_ending():
    """`uv lock --check` must give the same answer on every platform.

    Under a bare `* text=auto` the lockfile checks out CRLF on Windows and LF
    elsewhere. uv rewrites it with LF, so the same unmodified tree reports a
    dirty lockfile on one platform and a clean one on another -- and CI runs
    both. Pinning the file to LF makes the check platform-independent.
    """
    result = subprocess.run(
        ["git", "check-attr", "eol", "--", "uv.lock"],
        cwd=REPO,
        capture_output=True,
        text=True,
        check=True,
    )
    assert result.stdout.strip().endswith("lf"), (
        f"uv.lock is not pinned to LF: {result.stdout.strip()}"
    )


def test_golden_trajectory_round_trips(tmp_path):
    """Task 10 compares against the saved fixture, not a live roadrunner run.

    If the fixture does not reload exactly, the equivalence test is measuring
    serialisation error instead of model agreement.
    """
    model = load_reference(MODEL)
    original = model.simulate(t_end_min=60.0, n_points=13, rtol=1e-9, atol=1e-11)

    path = tmp_path / "golden.npz"
    save_golden(original, path)
    restored = load_golden(path)

    np.testing.assert_array_equal(restored.time, original.time)
    np.testing.assert_array_equal(restored.plasma_glucose, original.plasma_glucose)
    np.testing.assert_array_equal(restored.plasma_insulin, original.plasma_insulin)
    assert set(restored.species) == set(original.species)
    for name, values in original.species.items():
        np.testing.assert_array_equal(restored.species[name], values)
