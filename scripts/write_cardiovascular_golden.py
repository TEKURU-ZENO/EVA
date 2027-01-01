"""Record the monolithic cardiovascular reference as a committed fixture.

Run this, not the equivalence test, when the reference or the pinned
tolerance changes. The test reads the fixture, so a change to the claim is a
visible change to a committed file rather than a silently different number
on someone else's machine.

    python -m uv run python scripts/write_cardiovascular_golden.py
"""

from __future__ import annotations

from pathlib import Path

from backend.simulation.standards.cardiovascular_reference import (
    save_trace,
    simulate_cardiovascular_reference,
)

#: Six seconds covers eight cardiac cycles at the reference's resting rate,
#: enough for every one of its ten events to have fired several times, and
#: short enough that the fixture stays small and the test stays quick.
T_END = 6.0
SAMPLES = 241
GOLDEN = Path("tests/fixtures/cardiovascular_trajectory.npz")


def main() -> None:
    trace = simulate_cardiovascular_reference(T_END, SAMPLES)
    save_trace(trace, GOLDEN)
    print(
        f"wrote {GOLDEN}: {len(trace) - 1} variables, "
        f"{len(trace['time'])} samples over {T_END} s"
    )


if __name__ == "__main__":
    main()
