"""Regenerate the WP-01 traceability tables.

Covers both references -- the glucose slice's BIOMD0000000379 and the
cardiovascular MODEL2202160001. Run after any change to either model, to the
parameter sets, or to which module owns which quantity:

    uv run python scripts/build_traceability.py

`tests/registry/test_traceability.py` fails when the checked-in tables and
the current code disagree, so this is the fix for that failure rather than
something to remember.
"""

from __future__ import annotations

import sys
from pathlib import Path

from backend.registry import cardiovascular_traceability as cardiovascular
from backend.registry import control_traceability as control
from backend.registry import endocrine_traceability as endocrine
from backend.registry import metabolic_traceability as metabolic
from backend.registry import renal_traceability as renal
from backend.registry import respiratory_traceability as respiratory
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
        (cardiovascular.EQUATION_TABLE, cardiovascular.equation_rows()),
        (cardiovascular.PARAMETER_TABLE, cardiovascular.parameter_rows()),
        (cardiovascular.FROZEN_TABLE, cardiovascular.frozen_rows()),
        (cardiovascular.EVENT_TABLE, cardiovascular.event_rows()),
    ):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(render_csv(rows), encoding="utf-8", newline="")
        print(f"wrote {path} ({len(rows)} rows)")

    # The respiratory tables carry their own renderer: their rows are
    # positional tuples with a header row, because they are generated from
    # libcellml's own arrays rather than from SBML rules, and those have no
    # stable per-row field names to key a dict on.
    for path, table in (
        (respiratory.EQUATION_TABLE, respiratory.equation_rows()),
        (respiratory.PARAMETER_TABLE, respiratory.parameter_rows()),
        (respiratory.MODULE_TABLE, respiratory.module_rows()),
    ):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(respiratory.render_csv(table), encoding="utf-8", newline="")
        print(f"wrote {path} ({len(table) - 1} rows)")

    # The restored renal equations, each measured against the constant the
    # SBML export froze it at. Its own renderer again: the rows are the
    # reference's formula text, which has no field names to key on.
    renal_path = Path("research/literature/renal_equation_traceability.csv")
    renal_rows = renal.equation_rows()
    renal_path.parent.mkdir(parents=True, exist_ok=True)
    renal_path.write_text(
        renal.render_csv(renal.EQUATION_HEADER, renal_rows),
        encoding="utf-8",
        newline="",
    )
    print(f"wrote {renal_path} ({len(renal_rows)} rows)")

    # The three endocrine axes: one row per rule for the two rule-based
    # deposits, one per reaction for the calcium network, each naming the
    # organ that evaluates it.
    endocrine_path = Path("research/literature/endocrine_equation_traceability.csv")
    endocrine_rows = endocrine.equation_rows()
    endocrine_path.parent.mkdir(parents=True, exist_ok=True)
    endocrine_path.write_text(
        endocrine.render_csv(endocrine.EQUATION_HEADER, endocrine_rows),
        encoding="utf-8",
        newline="",
    )
    print(f"wrote {endocrine_path} ({len(endocrine_rows)} rows)")

    # The control layer: one row per assignment and rate rule across the
    # seventeen Guyton submodels, naming the organ that carries it and
    # whether the quantity leaves that organ.
    control_path = Path("research/literature/control_equation_traceability.csv")
    control_rows = control.equation_rows()
    control_path.parent.mkdir(parents=True, exist_ok=True)
    control_path.write_text(
        control.render_csv(control.EQUATION_HEADER, control_rows),
        encoding="utf-8",
        newline="",
    )
    print(f"wrote {control_path} ({len(control_rows)} rows)")

    # The lipid half of Sips 2015 and the two arms it reaches the glucose
    # organs with.
    metabolic_path = Path("research/literature/metabolic_equation_traceability.csv")
    metabolic_rows = metabolic.equation_rows()
    metabolic_path.parent.mkdir(parents=True, exist_ok=True)
    metabolic_path.write_text(
        metabolic.render_csv(metabolic.EQUATION_HEADER, metabolic_rows),
        encoding="utf-8",
        newline="",
    )
    print(f"wrote {metabolic_path} ({len(metabolic_rows)} rows)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
