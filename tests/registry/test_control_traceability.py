"""The control layer's rules are all accounted for, and none has moved."""

from __future__ import annotations

from pathlib import Path

from backend.registry import control_traceability as traceability
from backend.simulation.standards import control_network as network
from backend.simulation.standards import control_reference as reference

CSV_PATH = Path("research/literature/control_equation_traceability.csv")


def test_every_rule_of_the_reference_has_a_row() -> None:
    rows = traceability.equation_rows()
    net = network._network()
    assert len(rows) == len(net.assignments) + len(net.rates) == 209


def test_the_kinds_split_as_the_reference_does() -> None:
    rows = traceability.equation_rows()
    kinds = [row[3] for row in rows]
    assert kinds.count("assignment") == 176
    assert kinds.count("rate") == 33


def test_every_row_names_a_pinned_non_curated_file() -> None:
    pinned = {reference.submodel(key).model_id for key in reference.SUBMODELS}
    for row in traceability.equation_rows():
        assert row[1] in pinned, row
        assert row[2] == "NON_CURATED", row


def test_every_row_names_one_of_the_nine_organs() -> None:
    from backend.organs.control.partition import control_modules

    names = set(control_modules())
    for row in traceability.equation_rows():
        assert row[5] in names, row


def test_only_three_quantities_cross_an_organ_boundary() -> None:
    # Seventeen of the reference's twenty-one cross-links stay inside the
    # body-fluid organ. That is what makes it irreducible rather than large.
    crossing = [row for row in traceability.equation_rows() if row[6] != "no"]
    assert {row[4] for row in crossing} == {"ANM", "AUR", "HMD"}


def test_the_switch_break_is_recorded_as_internal() -> None:
    # PA1's readers -- the antidiuretic hormone and the autonomic drive --
    # are both inside body-fluid control, so the break the deposit carries
    # is internal to one organ and is repaired there.
    rows = {row[4]: row for row in traceability.equation_rows()}
    assert rows["PA1"][5] == "body_fluid_control"
    assert rows["PA1"][6] == "no"


def test_the_generated_table_is_on_disk_and_has_not_drifted() -> None:
    assert CSV_PATH.exists(), (
        f"{CSV_PATH} is missing; run scripts/build_traceability.py"
    )
    expected = traceability.render_csv(
        traceability.EQUATION_HEADER, traceability.equation_rows()
    )
    assert CSV_PATH.read_text(encoding="utf-8") == expected, (
        "the committed table no longer matches the code; "
        "run scripts/build_traceability.py"
    )
