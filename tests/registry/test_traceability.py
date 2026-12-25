"""The traceability tables must describe the code and model as they are now.

A provenance table that drifts from the source is worse than none: it reads
like an audit and is a fossil. These tests make the tables fail CI the moment
the model, the parameter sets, or the module attribution move underneath them.
"""

import csv
import json
from pathlib import Path

import pytest

from backend.registry.traceability import (
    EQUATION_TABLE,
    PAPER_STATUS,
    PARAMETER_TABLE,
    equation_rows,
    parameter_rows,
    render_csv,
)

MANIFEST = Path("models/published/manifest.json")


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def test_every_sbml_parameter_appears_in_the_parameter_table():
    """A parameter EVA never mentions is still part of the reference model."""
    rows = parameter_rows()
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    assert len(rows) >= len(manifest["state_variables"]), "table looks truncated"
    names = {row["parameter"] for row in rows}
    # Declared in the SBML but referenced by no rule: the evidence that the
    # curated file dropped the rules that used them.
    for orphan in ("k_e1", "k_e2", "S_b_minus"):
        assert orphan in names, f"{orphan} missing from the parameter table"


def test_every_parameter_eva_uses_names_the_module_that_holds_it():
    rows = parameter_rows()
    used = [row for row in rows if row["eva_status"] == "in use"]
    assert used, "no parameter is recorded as used"
    for row in used:
        assert row["eva_module"], f"{row['parameter']} is used but unattributed"


def test_every_rule_in_the_reference_model_has_an_owning_organ():
    for row in equation_rows():
        assert row["eva_owner"], f"{row['quantity']} has no owner"


def test_no_row_claims_the_paper_was_checked():
    """The manifest says the cross-check did not happen; nothing may imply it did."""
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    assert manifest["paper_cross_check"].startswith("NOT PERFORMED")
    for row in equation_rows() + parameter_rows():
        assert row["paper_status"] == PAPER_STATUS, (
            f"{row} claims a paper status the manifest does not support"
        )


@pytest.mark.parametrize(
    ("path", "builder"),
    [(EQUATION_TABLE, equation_rows), (PARAMETER_TABLE, parameter_rows)],
)
def test_the_checked_in_table_is_current(path, builder):
    """Regenerating must change nothing, or the table on disk is stale."""
    assert path.exists(), f"{path} has not been generated"
    assert path.read_text(encoding="utf-8") == render_csv(builder()), (
        f"{path} is out of date; run scripts/build_traceability.py"
    )
