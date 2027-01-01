"""The cardiovascular tables must describe the model and code as they are.

A provenance table that drifts from its source reads like an audit and is a
fossil. These tests fail the moment the reference, the claim maps, or the
module partition move underneath the checked-in files.

They also encode the three findings the tables exist to make legible: that
every rule is accounted for, that every event is reproduced, and that the
reference freezes a large part of its own paper. The last is the one a reader
is most likely to disbelieve, so it is asserted by name.
"""

import csv
from pathlib import Path

import pytest

from backend.registry.cardiovascular_traceability import (
    EQUATION_TABLE,
    EVENT_TABLE,
    FROZEN_TABLE,
    PARAMETER_TABLE,
    equation_rows,
    event_rows,
    frozen_rows,
    parameter_rows,
    render_csv,
)


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


@pytest.mark.parametrize(
    ("path", "builder"),
    [
        (EQUATION_TABLE, equation_rows),
        (PARAMETER_TABLE, parameter_rows),
        (FROZEN_TABLE, frozen_rows),
        (EVENT_TABLE, event_rows),
    ],
    ids=["equations", "parameters", "frozen", "events"],
)
def test_the_checked_in_table_matches_what_the_code_generates(path, builder) -> None:
    """Regenerate with `scripts/build_traceability.py` when this fails."""
    assert path.exists(), f"{path} is missing; run scripts/build_traceability.py"
    assert _read(path) == builder(), (
        f"{path} is stale; regenerate it with scripts/build_traceability.py"
    )


def test_the_rendered_csv_is_byte_identical_to_the_file() -> None:
    """Not just equal as records: equal as bytes, so no line-ending drift."""
    for path, builder in (
        (EQUATION_TABLE, equation_rows),
        (EVENT_TABLE, event_rows),
    ):
        with path.open(newline="", encoding="utf-8") as handle:
            assert handle.read() == render_csv(builder())


def test_every_rule_in_the_reference_has_a_row_and_a_verdict() -> None:
    """109 rules, each either implemented or explained."""
    rows = equation_rows()

    assert len(rows) == 109
    assert len(rows) == len({row["reference_quantity"] for row in rows})
    for row in rows:
        assert row["eva_status"], f"{row['reference_quantity']} has no verdict"
    compared = [
        r for r in rows if r["eva_status"].startswith("implemented - published")
    ]
    internal = [r for r in rows if r["eva_status"].endswith("intermediate")]
    dead = [r for r in rows if r["eva_status"].startswith("diagnostic")]
    assert len(compared) + len(internal) + len(dead) == 109
    # Everything a test compares by name must name the module that owns it.
    for row in compared:
        assert row["eva_owner"], f"{row['reference_quantity']} is unattributed"


def test_the_only_rules_nothing_reads_are_the_two_unit_conversions() -> None:
    """A dead rule is a finding, so the set of them is pinned.

    `R_a_dyne` and `R_e_dyne` restate the afferent and efferent resistances in
    dyne-s-cm^-5 and no rule, trigger or effect reads either. Reproduced
    anyway, because the claim is about the reference's model and not a
    tidied-up version of it; pinned here so that a rule becoming dead in
    future is noticed rather than absorbed.
    """
    dead = {
        row["reference_quantity"]
        for row in equation_rows()
        if row["eva_status"].startswith("diagnostic")
    }

    assert dead == {
        "Glomerular_filtration__R_a_dyne",
        "Glomerular_filtration__R_e_dyne",
    }


def test_every_event_is_reproduced_and_the_gated_pair_is_marked() -> None:
    """Ten events, all claimed, with the two gated ones flagged as such."""
    rows = event_rows()

    assert len(rows) == 10
    unreproduced = [
        r["reference_event"] for r in rows if r["eva_status"] == "NOT REPRODUCED"
    ]
    assert not unreproduced, f"not reproduced: {unreproduced}"
    gated = [r for r in rows if "gated" in r["eva_status"]]
    assert len(gated) == 2
    assert {r["eva_event"] for r in gated} == {
        "peak_aortic_flow",
        "peak_pulmonary_flow",
    }


def test_the_reference_freezes_whole_subsystems_of_its_own_paper() -> None:
    """The finding most worth stating plainly, asserted rather than claimed.

    These variables are declared in the SBML as *non-constant* -- the
    encoding says they vary -- and then given no rule and no event
    assignment, so they never move. That is a stronger statement than
    "has no rule": a genuine constant of the model, like aldosterone's
    potassium concentration or its time constant, carries `constant=true`
    and is excluded here. What is left is the reference declaring something
    dynamic and then freezing it.

    EVA reproduces the encoding. Writing the paper's equations in would make
    the renal and endocrine modules something this reference can no longer
    check, so the gap is recorded, not repaired.
    """
    frozen = {row["reference_quantity"] for row in frozen_rows()}

    assert len(frozen) == 41
    # Six of aldosterone's nine variables, the other three being real
    # constants: the reference's downstream RAAS arm does not run at all.
    assert len([name for name in frozen if name.startswith("Aldosterone__")]) == 6
    assert "Aldosterone__C_al" in frozen
    # Renin secretion and its three gains: the upstream arm is open-loop too.
    assert "Renin__R_sec" in frozen
    # The whole distal tubular regulatory layer: every sodium reabsorption
    # fraction and every gain that modulates it is a constant, so the
    # kidney's sodium handling does not respond to anything.
    assert {
        "Sodium__Fi_pt_sodreab",
        "Sodium__Fi_dt_sodreab",
        "Sodium__Fi_cd_sodreab",
        "Sodium__eta_pt_sodreab",
        "Sodium__gamma_at",
        "Sodium__psi_al",
        "Diuresis__Fi_t_wreab",
    } <= frozen
    # The thirst arm and plasma osmolality.
    assert {"Hormonal_system__C_adh", "Hormonal_system__osmolality"} <= frozen


def test_every_name_the_claim_maps_use_exists_in_the_reference() -> None:
    """A typo in either map would compare against nothing, and pass.

    `trajectory[eva]` and `reference[ref]` both resolve by name; a reference
    name that is not in the model would raise in the equivalence test, but a
    name that is in the model under a *different role* -- a formula token
    rather than a rule target, say -- would not. So every claimed name is
    checked to be something the model actually defines: a rule target, a
    variable an event writes, or a parameter.

    Haematocrit is the case that makes this worth testing. EVA publishes it
    as a signal and the reference declares it non-constant with no rule, so
    it is in the observable map and in the frozen table at once. That is
    correct, and it is only legible because both tables are generated.
    """
    from backend.registry.cardiovascular_traceability import (
        _eva_name_for_reference_name,
        _event_assigned,
        _model,
    )

    model = _model()
    defined = {
        model.getRule(index).getVariable() for index in range(model.getNumRules())
    }
    defined |= _event_assigned()
    defined |= {
        model.getParameter(index).getId() for index in range(model.getNumParameters())
    }

    claimed = set(_eva_name_for_reference_name())
    assert claimed <= defined, f"not in the reference: {sorted(claimed - defined)}"


def test_no_reference_variable_is_claimed_by_two_eva_names() -> None:
    """A duplicate would make one of the two comparisons vacuous.

    Easy to introduce by copying a row in either claim map, and invisible
    afterwards: the comparison still passes, against the wrong variable.
    """
    from backend.registry.cardiovascular_traceability import (
        _eva_name_for_reference_name,
    )

    inverted = _eva_name_for_reference_name()

    assert len(inverted) == 40 + 71
