"""The endocrine traceability table is complete, accurate, and not stale."""

from __future__ import annotations

from pathlib import Path

import libsbml

from backend.organs.endocrine import calcium
from backend.organs.endocrine.system import endocrine_modules
from backend.registry import endocrine_traceability as traceability
from backend.simulation.standards import calcium_network, endocrine_reference

TABLE = Path("research/literature/endocrine_equation_traceability.csv")


def _rules_of(axis: str) -> set[str]:
    model = libsbml.readSBML(str(endocrine_reference.axis(axis).path)).getModel()
    return {model.getRule(index).getVariable() for index in range(model.getNumRules())}


def test_every_reference_rule_of_both_rule_based_axes_has_an_owner() -> None:
    # A rule with no organ is a gap in the partition, and the table is where
    # a reader would look for it.
    for axis in ("hpa", "growth_hormone"):
        claimed = {symbol for key, symbol in traceability.RULE_OWNERS if key == axis}
        assert claimed == _rules_of(axis), axis


def test_every_calcium_reaction_appears_exactly_once() -> None:
    rows = traceability.equation_rows()
    reactions = [row[4] for row in rows if row[0] == "calcium"]
    assert len(reactions) == 58
    assert set(reactions) == {r.identifier for r in calcium_network.reactions()}
    assert len(reactions) == len(set(reactions))


def test_the_table_has_a_row_for_every_equation_of_every_axis() -> None:
    rows = traceability.equation_rows()
    assert len(rows) == 72  # 5 HPA rules, 9 growth-hormone rules, 58 reactions
    assert {row[0] for row in rows} == {"hpa", "growth_hormone", "calcium"}


def test_every_organ_the_table_names_exists() -> None:
    # A stale table naming an organ that has been renamed would read as
    # traceability while tracing nothing.
    organs = set(endocrine_modules())
    for row in traceability.equation_rows():
        assert row[5] in organs, row


def test_every_pool_the_table_names_exists() -> None:
    pools = set(calcium.SYMBOLS)
    from backend.organs.endocrine import growth_hormone, hpa

    pools |= set(hpa.INITIAL_POOLS) | set(growth_hormone.INITIAL_POOLS)
    # Plus the two things that are not pools: a module state and a signal.
    pools |= {hpa.RECEPTOR_STATE, hpa.PSYCHOSOCIAL_STRESS}
    for row in traceability.equation_rows():
        for name in row[6].split():
            assert name in pools, row


def test_each_row_records_whether_its_deposit_was_curated() -> None:
    # The difference between "BioModels certified that this reproduces its
    # paper" and "nobody has checked", on every row rather than once in a
    # manifest.
    expected = {
        key: endocrine_reference.axis(key).curation_status
        for key in endocrine_reference.AXES
    }
    for row in traceability.equation_rows():
        assert row[2] == expected[row[0]], row
    assert set(expected.values()) == {"CURATED", "NON_CURATED"}


def test_the_committed_table_matches_what_the_generator_writes() -> None:
    # The drift test. `scripts/build_traceability.py` writes this file; if a
    # reaction changes hands or a rule gains an owner, the committed CSV has
    # to change with it.
    expected = traceability.render_csv(
        traceability.EQUATION_HEADER, traceability.equation_rows()
    )
    assert TABLE.read_text(encoding="utf-8") == expected, (
        "research/literature/endocrine_equation_traceability.csv is stale; "
        "run scripts/build_traceability.py"
    )
