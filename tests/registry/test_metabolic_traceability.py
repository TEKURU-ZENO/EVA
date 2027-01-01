"""The metabolic traceability table is generated, and it has not drifted."""

from __future__ import annotations

from pathlib import Path

from backend.registry import metabolic_traceability as traceability
from backend.simulation.standards import lipid_network

CSV = Path("research/literature/metabolic_equation_traceability.csv")


def test_the_committed_table_matches_what_the_code_generates() -> None:
    # The drift gate: regenerate and compare. A rule that moved in the
    # deposit, or an organ that stopped owning one, fails here.
    expected = traceability.render_csv(
        traceability.EQUATION_HEADER, traceability.equation_rows()
    )
    assert CSV.read_text(encoding="utf-8") == expected, (
        "run `python scripts/build_traceability.py` -- the committed table "
        "no longer matches the deposit"
    )


def test_every_lipid_state_has_a_row() -> None:
    rows = traceability.equation_rows()
    rated = {row[4] for row in rows if row[3] == "rate"}
    assert rated == set(lipid_network.LIPID_STATES)


def test_every_assignment_the_organ_needs_has_a_row() -> None:
    rows = traceability.equation_rows()
    assigned = {row[4] for row in rows if row[3] == "assignment"}
    assert assigned == set(lipid_network.assignments())


def test_both_coupling_arms_are_traced_to_their_organ() -> None:
    rows = {row[4]: row for row in traceability.equation_rows() if row[3] == "coupling"}
    assert rows["EGP"][6] == "liver"
    assert rows["V_mmax"][6] == "periphery"


def test_the_fatty_acid_signal_is_traced_to_the_published_signal_name() -> None:
    # species_5 is the one lipid state that leaves the organ, and the table
    # records it under the name the engine carries rather than the
    # deposit's id.
    rows = {row[4]: row for row in traceability.equation_rows()}
    assert rows["species_5"][7] == "nefa_delayed_signal"
    assert rows["species_4"][7] == "adipose_tissue.species_4"


def test_the_real_names_come_from_the_deposit() -> None:
    # The deposit carries them only as SBML name attributes; the ids say
    # nothing. A table of species_N would trace to nothing a reader could
    # check against the paper.
    rows = {row[4]: row for row in traceability.equation_rows()}
    assert rows["species_4"][5] == "NEFA"
    assert rows["species_5"][5] == "N_d1"
