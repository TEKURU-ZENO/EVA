"""Equation and parameter traceability for the reference model.

WP-01 asks for a table linking every published equation and parameter to the
SBML that encodes it and the EVA code that implements it. Two of those three
columns can be filled from the repository itself; the third cannot, because
the source paper has not been obtained. Rather than leave the paper column
blank and let a reader assume it was checked, every row carries
`PAPER_STATUS` saying in words that it was not.

The tables are generated, never typed. A hand-written provenance table drifts
from the code within a release and then reads like an audit while being a
fossil; `tests/registry/test_traceability.py` fails as soon as the generated
content and the checked-in files disagree.
"""

from __future__ import annotations

import csv
import io
import json
from pathlib import Path
from typing import Any

from libsbml import readSBMLFromFile

__all__ = [
    "EQUATION_TABLE",
    "PAPER_STATUS",
    "PARAMETER_TABLE",
    "equation_rows",
    "parameter_rows",
    "render_csv",
]

REFERENCE_MODEL = Path("models/published/BIOMD0000000379.xml")
REFERENCE_MANIFEST = Path("models/published/manifest.json")
EQUATION_TABLE = Path("research/literature/equation_traceability.csv")
PARAMETER_TABLE = Path("research/literature/parameter_traceability.csv")

PAPER_STATUS = "UNVERIFIED - source paper not obtained (IEEE paywall)"

# The reference model's species names for the quantities EVA holds as shared
# pools. Everything else in the model is state local to one organ module, and
# EVA keeps the published name for it, so no further mapping is needed.
_POOL_FOR_SPECIES = {
    "G_p": "plasma_glucose",
    "G_t": "tissue_glucose",
    "I_l": "liver_insulin",
    "I_p": "plasma_insulin",
    "I_po": "portal_insulin",
}

# Where each organ's published parameters live in the tree. Listed rather than
# discovered, because a parameter set that stopped being imported anywhere
# should show up as a change here, not quietly vanish from the table.
_PARAMETER_SOURCES: tuple[tuple[str, str, str], ...] = (
    ("gut", "backend.organs.gastrointestinal.gut", "GUT_PARAMETERS"),
    (
        "circulatory",
        "backend.organs.circulatory.distribution",
        "GLUCOSE_DISTRIBUTION_PARAMETERS",
    ),
    (
        "circulatory",
        "backend.organs.circulatory.distribution",
        "INSULIN_DISTRIBUTION_PARAMETERS",
    ),
    ("liver", "backend.organs.hepatic.liver", "LIVER_PARAMETERS"),
    ("pancreas", "backend.organs.endocrine.pancreas", "PANCREAS_PARAMETERS"),
    ("kidney", "backend.organs.renal.kidney", "KIDNEY_PARAMETERS"),
    ("periphery", "backend.organs.periphery.periphery", "PERIPHERY_PARAMETERS"),
)


def _manifest() -> dict[str, Any]:
    return json.loads(REFERENCE_MANIFEST.read_text(encoding="utf-8"))


def _model() -> Any:
    document = readSBMLFromFile(str(REFERENCE_MODEL))
    model = document.getModel()
    if model is None:
        raise RuntimeError(f"{REFERENCE_MODEL} holds no SBML model")
    return model


def _owner_of_derived_quantity() -> dict[str, str]:
    """Reverse the manifest's organ attribution of the assignment rules."""
    owners: dict[str, str] = {}
    for organ, quantities in _manifest()["organ_attribution"].items():
        if organ == "comment":
            continue
        label = {
            "coupling_pools": "coupling engine (shared pool)",
            "unattributed": "none - reference-model intermediate",
        }.get(organ, organ)
        for quantity in quantities:
            owners[quantity] = label
    return owners


def _owner_of_state_variable() -> dict[str, tuple[str, str]]:
    """Which EVA module holds each state variable, read from the assembled run.

    Taken from a built engine rather than a list, so an organ that gains or
    loses a state variable moves the table with it.
    """
    from backend.experiments.config import BASELINE_CONFIG, build_baseline

    engine = build_baseline(BASELINE_CONFIG)
    owners: dict[str, tuple[str, str]] = {}
    for species, pool in _POOL_FOR_SPECIES.items():
        owners[species] = ("coupling engine (shared pool)", pool)
    for key in engine.evaluation_order():
        module = engine.module(key)
        for variable in module.initial_state().variables:
            owners.setdefault(variable, (key, variable))
    return owners


def equation_rows() -> list[dict[str, str]]:
    """One row per rule in the reference model, with the code that implements it."""
    model = _model()
    derived = _owner_of_derived_quantity()
    state = _owner_of_state_variable()

    rows: list[dict[str, str]] = []
    for rule in (model.getRule(i) for i in range(model.getNumRules())):
        quantity = rule.getVariable()
        if rule.isRate():
            kind = "rate rule"
            owner, symbol = state.get(quantity, ("", ""))
        else:
            kind = "assignment rule"
            owner, symbol = derived.get(quantity, ""), ""
        rows.append(
            {
                "quantity": quantity,
                "kind": kind,
                "sbml_formula": rule.getFormula(),
                "eva_owner": owner,
                "eva_symbol": symbol,
                "paper_equation": "",
                "paper_status": PAPER_STATUS,
            }
        )
    rows.sort(key=lambda row: (row["kind"], row["quantity"]))
    return rows


def parameter_rows() -> list[dict[str, str]]:
    """One row per parameter declared in the reference model."""
    from importlib import import_module

    from backend.simulation.parameters.sets import NORMAL_SUBJECT

    holders: dict[str, list[str]] = {}
    for organ, module_path, constant in _PARAMETER_SOURCES:
        parameters = getattr(import_module(module_path), constant)
        for name in parameters.values:
            holders.setdefault(name, []).append(f"{organ} ({constant})")

    model = _model()
    # SBML Level 2 declares an assignment rule's target as a <parameter>. Those
    # are equations, not constants, and already have rows in the equation
    # table; listing them here too would inflate the count and invite the
    # reading that EVA left 17 published parameters unimplemented.
    derived = {
        model.getRule(i).getVariable()
        for i in range(model.getNumRules())
        if model.getRule(i).isAssignment()
    }

    rows: list[dict[str, str]] = []
    for parameter in (model.getParameter(i) for i in range(model.getNumParameters())):
        name = parameter.getId()
        if name in derived:
            continue
        in_use = name in NORMAL_SUBJECT.values
        rows.append(
            {
                "parameter": name,
                "sbml_value": repr(parameter.getValue()),
                "units": NORMAL_SUBJECT.units.get(name, ""),
                "eva_module": "; ".join(sorted(holders.get(name, []))),
                "eva_status": "in use" if in_use else "declared in SBML, unused",
                "paper_value": "",
                "paper_status": PAPER_STATUS,
            }
        )
    rows.sort(key=lambda row: row["parameter"])
    return rows


def render_csv(rows: list[dict[str, str]]) -> str:
    """Deterministic CSV: fixed field order, LF endings, no platform drift."""
    if not rows:
        raise ValueError("refusing to render an empty traceability table")
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue()
