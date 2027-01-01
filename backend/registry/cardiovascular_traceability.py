"""Rule-by-rule traceability for the cardiovascular reference.

The glucose slice's tables answer "where did this number come from?". These
answer a sharper question, because the cardiovascular reference is large
enough that a partition can lose a rule without anyone noticing: for every
one of the reference's 109 rules, which EVA module implements it, and if
none, why not.

That makes the equation table a coverage check rather than documentation.
Three outcomes are legitimate and each is named in the `eva_status` column:

* implemented -- a module publishes the signal or owns the state.
* module-internal -- computed inside one module and read only by that
  module's other equations, so EVA never publishes it as a signal and no
  test compares it by name. Thirteen of the glomerulus's resistance chain
  are this.
* diagnostic only -- computed and read by nothing at all. Six of the
  reference's ten events write variables of this kind, two of which are the
  gated peak flows the manifest excludes from any pointwise criterion.
* frozen in the reference -- declared in the SBML with no rule and no event
  assignment, so it is a constant in this encoding whatever the paper says.

The third column is the one worth reading. The reference freezes a large part
of its own paper's dynamics -- all of aldosterone, the renin secretion
gains, the distal tubular regulatory layer, the thirst arm -- and EVA
reproduces the encoding, not the paper. Writing the paper's equations in
would make the renal modules something this reference can no longer check.
`frozen_rows` is that list, generated rather than asserted, so it cannot
drift from what the file actually contains.
"""

from __future__ import annotations

import csv
import io
from pathlib import Path
from typing import Any

from libsbml import formulaToL3String, readSBMLFromFile

from backend.simulation.standards.cardiovascular_reference import (
    CARDIOVASCULAR_OBSERVABLE_MAP,
    CARDIOVASCULAR_STATE_MAP,
    GATED_OBSERVABLES,
    REFERENCE_PATH,
)

__all__ = [
    "EQUATION_TABLE",
    "EVENT_TABLE",
    "FROZEN_TABLE",
    "PARAMETER_TABLE",
    "equation_rows",
    "event_rows",
    "frozen_rows",
    "parameter_rows",
    "render_csv",
]

EQUATION_TABLE = Path("research/literature/cardiovascular_equation_traceability.csv")
PARAMETER_TABLE = Path("research/literature/cardiovascular_parameter_traceability.csv")
FROZEN_TABLE = Path("research/literature/cardiovascular_frozen_variables.csv")
EVENT_TABLE = Path("research/literature/cardiovascular_event_traceability.csv")

PAPER_STATUS = (
    "Kutumova 2021 Front Physiol 12:746300 (open access); "
    "BioModels entry is NON_CURATED"
)


def _model() -> Any:
    document = readSBMLFromFile(str(REFERENCE_PATH))
    if document.getNumErrors() > 0:
        raise ValueError(
            f"{REFERENCE_PATH} failed to parse: {document.getError(0).getMessage()}"
        )
    return document.getModel()


def _eva_name_for_reference_name() -> dict[str, str]:
    """Invert both claim maps at once, and refuse a name claimed twice.

    A reference variable mapped to two EVA names would make one of the two
    comparisons vacuous, and the duplicate is easy to introduce by copying a
    row. Cheaper to catch here than to debug as a test that passes for the
    wrong reason.
    """
    inverted: dict[str, str] = {}
    for mapping in (CARDIOVASCULAR_STATE_MAP, CARDIOVASCULAR_OBSERVABLE_MAP):
        for eva, reference in mapping.items():
            if reference in inverted:
                raise ValueError(
                    f"{reference!r} is claimed by both {inverted[reference]!r} "
                    f"and {eva!r}"
                )
            inverted[reference] = eva
    return inverted


def _owners() -> dict[str, str]:
    """Which assembled module owns each EVA name.

    Read off a built engine rather than a hand-kept list: a module that gains
    or loses a signal moves the table with it, and a partition that drops a
    quantity shows up as an empty owner instead of a silently missing row.
    """
    from backend.organs.cardiovascular.system import cardiovascular_system

    engine = cardiovascular_system()
    owners: dict[str, str] = {}
    for key in engine.evaluation_order():
        module = engine.module(key)
        for signal in module.provided_signals():
            owners[signal] = key
        for variable in module.initial_state().variables:
            owners[f"{key}.{variable}"] = key
    for pool in engine.pool_names():
        owners[pool] = "coupling engine (shared pool)"
    return owners


def _referenced_names() -> set[str]:
    """Every identifier some rule, event trigger or event effect reads.

    Walked over the MathML abstract syntax trees rather than matched in the
    formula text, because `R_a` occurs inside `R_aa` and a substring test
    would call an unread variable read. The difference decides whether a
    rule is a module-internal intermediate or dead weight the reference
    computes for nobody, and that distinction is the point of the table.
    """
    model = _model()

    def walk(node: Any, into: set[str]) -> None:
        if node is None:
            return
        if node.isName():
            into.add(node.getName())
        for child in range(node.getNumChildren()):
            walk(node.getChild(child), into)

    seen: set[str] = set()
    for index in range(model.getNumRules()):
        walk(model.getRule(index).getMath(), seen)
    for index in range(model.getNumEvents()):
        event = model.getEvent(index)
        if event.isSetTrigger():
            walk(event.getTrigger().getMath(), seen)
        for slot in range(event.getNumEventAssignments()):
            walk(event.getEventAssignment(slot).getMath(), seen)
    return seen


def _event_assigned() -> set[str]:
    """Every variable some event writes, across all ten of them."""
    model = _model()
    written: set[str] = set()
    for index in range(model.getNumEvents()):
        event = model.getEvent(index)
        for slot in range(event.getNumEventAssignments()):
            written.add(event.getEventAssignment(slot).getVariable())
    return written


def equation_rows() -> list[dict[str, str]]:
    """One row per rule in the reference, with the module that implements it."""
    model = _model()
    eva_names = _eva_name_for_reference_name()
    owners = _owners()
    referenced = _referenced_names()

    rows: list[dict[str, str]] = []
    for index in range(model.getNumRules()):
        rule = model.getRule(index)
        quantity = rule.getVariable()
        reference_module, _, local = quantity.partition("__")
        eva_name = eva_names.get(quantity, "")
        if eva_name:
            status = "implemented - published and compared by name"
        elif quantity in referenced:
            status = "implemented - module-internal intermediate"
        else:
            status = "diagnostic only - no rule or event reads it"
        rows.append(
            {
                "reference_quantity": quantity,
                "reference_module": reference_module,
                "reference_symbol": local,
                "kind": "rate rule" if rule.isRate() else "assignment rule",
                "sbml_formula": rule.getFormula(),
                "eva_name": eva_name,
                "eva_owner": owners.get(eva_name, ""),
                "eva_status": status,
                "paper_status": PAPER_STATUS,
            }
        )
    rows.sort(key=lambda row: (row["kind"], row["reference_quantity"]))
    return rows


def frozen_rows() -> list[dict[str, str]]:
    """Variables the reference declares and never changes.

    A parameter with no rule and no event assignment is a constant in this
    encoding. Where the paper gives it dynamics, that is the reference
    freezing part of its own model, and EVA reproduces the encoding. Each row
    says which of the paper's subsystems the frozen variable belongs to, so
    the gap is legible rather than buried in a module docstring.
    """
    model = _model()
    ruled = {model.getRule(index).getVariable() for index in range(model.getNumRules())}
    written = _event_assigned()

    rows: list[dict[str, str]] = []
    for index in range(model.getNumParameters()):
        parameter = model.getParameter(index)
        name = parameter.getId()
        if name in ruled or name in written:
            continue
        if parameter.getConstant():
            continue
        reference_module, _, local = name.partition("__")
        rows.append(
            {
                "reference_quantity": name,
                "reference_module": reference_module,
                "reference_symbol": local,
                "sbml_value": repr(parameter.getValue()),
                "eva_status": "frozen in the reference - reproduced as a constant",
                "paper_status": PAPER_STATUS,
            }
        )
    rows.sort(key=lambda row: row["reference_quantity"])
    return rows


def event_rows() -> list[dict[str, str]]:
    """One row per event, joined to the EVA event that declares it.

    A hybrid model's events are as much of its content as its rules, and
    nothing else in these tables covers them: a variable an event writes has
    no rule, so it appears in neither the equation table nor the frozen one.
    Two of the ten write the gated peak flows that no pointwise criterion may
    include, and this is where that exclusion is visible beside the event
    that causes it.

    The join is on `StateEvent.reproduces`, which each EVA event declares.
    `tests/standards/test_cardiovascular_reference.py` holds those claims to
    a bijection, so an unclaimed reference event fails there rather than
    appearing here as a row nobody reads.
    """
    from backend.organs.cardiovascular.system import cardiovascular_modules

    model = _model()
    declared: dict[str, tuple[str, str]] = {}
    for key, module in cardiovascular_modules().items():
        for event in module.events():
            if event.reproduces:
                declared[event.reproduces] = (key, event.name)

    rows: list[dict[str, str]] = []
    for index in range(model.getNumEvents()):
        event = model.getEvent(index)
        identifier = event.getId() or f"event_{index}"
        written = sorted(
            event.getEventAssignment(slot).getVariable()
            for slot in range(event.getNumEventAssignments())
        )
        owner, eva_event = declared.get(identifier, ("", ""))
        gated = [name for name in written if name in GATED_OBSERVABLES]
        rows.append(
            {
                "reference_event": identifier,
                "trigger": (
                    formulaToL3String(event.getTrigger().getMath())
                    if event.isSetTrigger()
                    else ""
                ),
                "writes": "; ".join(written),
                "eva_owner": owner,
                "eva_event": eva_event,
                "eva_status": (
                    "NOT REPRODUCED"
                    if not owner
                    else "reproduced - writes a gated observable, excluded "
                    "from the pointwise criterion"
                    if gated
                    else "reproduced"
                ),
                "paper_status": PAPER_STATUS,
            }
        )
    rows.sort(key=lambda row: row["reference_event"])
    return rows


def parameter_rows() -> list[dict[str, str]]:
    """One row per genuine constant the reference declares.

    Rule targets are equations and have rows in the equation table; variables
    an event writes are state and belong to a module. Listing either here
    would inflate the count and invite the reading that EVA left hundreds of
    published parameters unimplemented.
    """
    model = _model()
    ruled = {model.getRule(index).getVariable() for index in range(model.getNumRules())}
    written = _event_assigned()

    rows: list[dict[str, str]] = []
    for index in range(model.getNumParameters()):
        parameter = model.getParameter(index)
        name = parameter.getId()
        if name in ruled or name in written or not parameter.getConstant():
            continue
        reference_module, _, local = name.partition("__")
        rows.append(
            {
                "reference_quantity": name,
                "reference_module": reference_module,
                "reference_symbol": local,
                "sbml_value": repr(parameter.getValue()),
                "paper_status": PAPER_STATUS,
            }
        )
    rows.sort(key=lambda row: row["reference_quantity"])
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
