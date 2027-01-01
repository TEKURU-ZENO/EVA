"""The respiratory tables must describe the reference as it is.

Unlike the cardiovascular tables, these are generated from the Python
libcellml produces, not from the encoding's XML. That is deliberate: EVA
composes the reference itself, so a table built from the module files alone
would not show what a connection or a boundary condition did to the system.
The cost is that the tables move if the composition moves, which is exactly
what these tests are for.
"""

from __future__ import annotations

import csv
from pathlib import Path

import pytest

from backend.registry.respiratory_traceability import (
    EQUATION_TABLE,
    MODULE_TABLE,
    PARAMETER_TABLE,
    equation_rows,
    module_rows,
    named_equations,
    parameter_rows,
    render_csv,
)


def _read(path: Path) -> list[list[str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.reader(handle))


@pytest.mark.parametrize(
    ("path", "builder"),
    [
        (EQUATION_TABLE, equation_rows),
        (PARAMETER_TABLE, parameter_rows),
        (MODULE_TABLE, module_rows),
    ],
    ids=["equations", "parameters", "modules"],
)
def test_the_checked_in_table_matches_what_the_reference_says_now(
    path: Path, builder: object
) -> None:
    assert path.exists(), f"{path.name} is not checked in; run build_traceability"

    expected = builder()  # type: ignore[operator]
    assert _read(path) == [list(row) for row in expected]


def test_every_equation_is_attributed_to_a_component() -> None:
    """An unqualified name would be a row that cannot be traced."""
    for target, _expression in named_equations("rig"):
        assert "." in target, target
        component, name = target.rsplit(".", 1)
        assert component
        assert name


def test_the_table_covers_the_whole_generated_system() -> None:
    """Not a sample: every equation the reference computes has a row."""
    rows = equation_rows()

    assert len(rows) - 1 == len(named_equations("rig"))
    assert len(rows) - 1 > 200


def test_no_module_is_recorded_as_reviewed() -> None:
    """The library marks every one of its modules `reviewed: false`.

    Asserted because it is the fact a reader is most likely to miss: these
    equations run, reproduce their targets, and have not been checked by
    anyone against the paper they come from.
    """
    rows = module_rows()
    header = list(rows[0])
    reviewed = header.index("reviewed_by_library")

    assert len(rows) - 1 == 11
    assert all(row[reviewed] == "false" for row in rows[1:])


def test_the_module_eva_cannot_run_is_marked_as_such() -> None:
    rows = module_rows()
    header = list(rows[0])
    name, runs = header.index("module_and_version"), header.index("runs_in_eva")

    blocked = [row[name] for row in rows[1:] if row[runs] == "false"]

    assert blocked == ["GE_capillary_merge/Albanese2016_v01"]


def test_the_renderer_writes_unix_line_endings() -> None:
    """So the drift test compares content, not the platform it ran on."""
    rendered = render_csv((("a", "b"), ("1", "2")))

    assert rendered == "a,b\n1,2\n"
