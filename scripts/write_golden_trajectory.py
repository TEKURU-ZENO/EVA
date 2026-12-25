"""Regenerate the committed golden trajectory of the reference model.

The equivalence test in Task 10 compares EVA's partitioned organ system
against this fixture rather than re-running roadrunner, so the fixture is the
reference's recorded answer. Regenerate it only when the reference model or
the recorded tolerances change, and re-run the equivalence test afterwards.

    uv run python scripts/write_golden_trajectory.py
"""

from __future__ import annotations

import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))

from backend.simulation.standards.sbml_reference import (  # noqa: E402
    load_reference,
    save_golden,
)

MODEL = REPO_ROOT / "models" / "published" / "BIOMD0000000379.xml"
GOLDEN = REPO_ROOT / "tests" / "fixtures" / "reference_trajectory.npz"

T_END_MIN = 420.0
N_POINTS = 421
RTOL = 1e-9
ATOL = 1e-11


def main() -> int:
    model = load_reference(MODEL)
    traj = model.simulate(
        t_end_min=T_END_MIN, n_points=N_POINTS, rtol=RTOL, atol=ATOL
    )
    save_golden(traj, GOLDEN)

    glucose = traj.plasma_glucose
    insulin = traj.plasma_insulin
    print(f"wrote {GOLDEN} ({GOLDEN.stat().st_size} bytes)")
    print(f"  grid       : 0..{T_END_MIN:.0f} min, {N_POINTS} points")
    print(f"  tolerances : rtol={RTOL}, atol={ATOL}")
    print(f"  variables  : {len(traj.species)}")
    print(
        f"  glucose    : basal {glucose[0]:.4f}, peak {glucose.max():.4f} "
        f"at t={traj.time[int(glucose.argmax())]:.0f}, final {glucose[-1]:.4f}"
    )
    print(
        f"  insulin    : basal {insulin[0]:.4f}, peak {insulin.max():.4f} "
        f"at t={traj.time[int(insulin.argmax())]:.0f}, final {insulin[-1]:.4f}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
