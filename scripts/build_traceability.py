"""Regenerate the WP-01 traceability tables.

Run after any change to the reference model, the parameter sets, or which
module owns which quantity:

    uv run python scripts/build_traceability.py

`tests/registry/test_traceability.py` fails when the checked-in tables and
the current code disagree, so this is the fix for that failure rather than
something to remember.
"""

from __future__ import annotations

import sys

from backend.registry.traceability import (
    EQUATION_TABLE,
    PARAMETER_TABLE,
    equation_rows,
    parameter_rows,
    render_csv,
)


def main() -> int:
    for path, rows in (
        (EQUATION_TABLE, equation_rows()),
        (PARAMETER_TABLE, parameter_rows()),
    ):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(render_csv(rows), encoding="utf-8", newline="")
        print(f"wrote {path} ({len(rows)} rows)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
