"""The lipid half of Sips 2015, rule by rule, traced to its organ.

Fifteen rules -- six rate rules and the nine assignments they need -- plus
the two places the reference reaches back into the glucose half. Derived
from the committed SBML rather than retyped, so a rule that moved changes
the table and the drift test in
`tests/registry/test_metabolic_traceability.py` fails.

The table is small enough to read, which is the point: WP-09's adipose work
is nine deposits wide but one deposit deep, and this is the depth.
"""

from __future__ import annotations

from collections.abc import Sequence

from backend.organs.adipose.tissue import NEFA_DELAYED_SIGNAL
from backend.simulation.standards import lipid_network
from backend.simulation.standards import metabolic_reference as reference

__all__ = [
    "EQUATION_HEADER",
    "equation_rows",
    "render_csv",
]

EQUATION_HEADER = (
    "deposit",
    "biomodels_id",
    "curation_status",
    "kind",
    "reference_symbol",
    "reference_name",
    "eva_organ",
    "eva_state_or_signal",
)


def equation_rows() -> list[tuple[str, ...]]:
    """One row per lipid rule, then one per coupling point."""
    entry = reference.deposit("glucose_nefa")
    named = reference.lipid_state_names()
    assignments = lipid_network.assignments()

    rows: list[tuple[str, ...]] = []
    for symbol in lipid_network.LIPID_STATES:
        signal = (
            NEFA_DELAYED_SIGNAL if symbol == "species_5" else f"adipose_tissue.{symbol}"
        )
        rows.append(
            (
                "glucose_nefa",
                entry.model_id,
                entry.curation_status,
                "rate",
                symbol,
                named.get(symbol, symbol),
                "adipose_tissue",
                signal,
            )
        )

    for symbol in sorted(assignments):
        rows.append(
            (
                "glucose_nefa",
                entry.model_id,
                entry.curation_status,
                "assignment",
                symbol,
                named.get(symbol, symbol),
                "adipose_tissue",
                "internal to the organ",
            )
        )

    # The two arms WP-09 asks for. Both are assignments in the glucose half
    # of the same deposit, carried by organs that already existed.
    for symbol, organ in sorted(lipid_network.GLUCOSE_COUPLING.items()):
        rows.append(
            (
                "glucose_nefa",
                entry.model_id,
                entry.curation_status,
                "coupling",
                symbol,
                "reads the delayed fatty-acid signal",
                organ,
                NEFA_DELAYED_SIGNAL,
            )
        )
    return rows


def render_csv(header: Sequence[str], rows: Sequence[Sequence[str]]) -> str:
    """The table as CSV, newline-terminated, in the order given."""
    lines = [",".join(header)]
    for row in rows:
        lines.append(",".join(f'"{field}"' if "," in field else field for field in row))
    return "\n".join(lines) + "\n"
