"""The equations the SBML export of the cardiovascular reference left out.

`models/published/cardiovascular/biouml_equations.json` is written by
`scripts/fetch_blood_pressure_model.py` from the authors' own repository at a
pinned commit. This module reads it, and evaluates the formulas in the
notation they are written in rather than translating them into Python by hand.

**Why evaluate the reference's own text.** A formula retyped as Python is a
transcription, and a transcription can be wrong in a way no test of EVA
against itself will find. Evaluating the pinned string means the restored
equation *is* the reference's equation, and the only thing that can be wrong
is the notation -- which has one entry per construct below and a test each.

The notation is small: infix arithmetic, `^` for exponentiation, `&&` and
`||`, comparison operators, the functions `exp`, `log` (base ten), `ln`
(natural), `min`, `max`, `abs`, `sqrt`, and `piecewise`, whose clauses are
`condition => value` separated by semicolons with an optional bare default
last.
"""

from __future__ import annotations

import json
import math
import re
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any

from backend.simulation.standards.cardiovascular_reference import REFERENCE_PATH

MANIFEST_PATH = Path("models/published/cardiovascular/biouml_equations.json")

FROZEN_LEDGER_PATH = Path("research/literature/cardiovascular_frozen_variables.csv")

#: Re-exported so a caller checking provenance does not have to open the
#: manifest, and so the fetch script and this reader cannot disagree.
PINNED_COMMIT = "8bc280307a715d4ca767c676c66430cdfa30672a"

SBML_NAMESPACE = "{http://www.sbml.org/sbml/level3/version2/core}"


@dataclass(frozen=True)
class Equation:
    """One equation, as the reference writes it."""

    module: str
    variable: str
    #: `scalar` for an assignment, `rate` for a derivative.
    kind: str
    formula: str
    source_file: str

    @property
    def qualified(self) -> str:
        """The name this quantity has in the flattened SBML export."""
        return f"{self.module}__{self.variable}"


@lru_cache(maxsize=1)
def load_manifest() -> dict[str, Any]:
    """The pinned equation table, with its provenance."""
    manifest: dict[str, Any] = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    if manifest["commit"] != PINNED_COMMIT:
        raise ValueError(
            f"{MANIFEST_PATH} was built from {manifest['commit']}, "
            f"not the pinned {PINNED_COMMIT}"
        )
    return manifest


@lru_cache(maxsize=1)
def _equations() -> dict[tuple[str, str], Equation]:
    table: dict[tuple[str, str], Equation] = {}
    for row in load_manifest()["equations"]:
        equation = Equation(
            module=row["module"],
            variable=row["variable"],
            kind=row["kind"],
            formula=row["formula"],
            source_file=row["source_file"],
        )
        table[(equation.module, equation.variable)] = equation
    return table


def equation(module: str, variable: str) -> Equation:
    """The reference's equation for `module.variable`."""
    try:
        return _equations()[(module, variable)]
    except KeyError:
        raise KeyError(
            f"{module}.{variable} has no equation in {MANIFEST_PATH} "
            f"at commit {PINNED_COMMIT}"
        ) from None


def has_equation(module: str, variable: str) -> bool:
    """Whether the reference defines `module.variable` with a formula."""
    return (module, variable) in _equations()


# --- the notation -----------------------------------------------------------

#: What the formulas may call. `log` is base ten: the model writes natural
#: logarithms as `ln`, and reading `log` as natural moves `psi_al` 8.7e-02 and
#: `ksi_at` 1.0e+00 away from the constants the SBML export froze them at.
_FUNCTIONS: dict[str, Any] = {
    "exp": math.exp,
    "log": math.log10,
    "ln": math.log,
    "sqrt": math.sqrt,
    "abs": abs,
    "min": min,
    "max": max,
}

_IDENTIFIER = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")


class _Names(dict[str, float]):
    """The values a formula may read, and an error for any it may not."""

    def __missing__(self, key: str) -> float:  # pragma: no cover - see below
        raise KeyError(key)


def _split_clauses(body: str) -> list[str]:
    """Split a piecewise body on its top-level semicolons."""
    clauses: list[str] = []
    depth = 0
    current: list[str] = []
    for character in body:
        if character == "(":
            depth += 1
        elif character == ")":
            depth -= 1
        if character == ";" and depth == 0:
            clauses.append("".join(current))
            current = []
            continue
        current.append(character)
    clauses.append("".join(current))
    return [clause.strip() for clause in clauses if clause.strip()]


def _translate_piecewise(body: str) -> str:
    """`cond => value; ...; default` as a nested Python conditional.

    Nested rather than a function call so that an untaken branch is never
    evaluated: a branch can divide by a quantity that is only non-zero when
    its own condition holds.
    """
    clauses = _split_clauses(body)
    default = "float('nan')"
    branches: list[tuple[str, str]] = []
    for clause in clauses:
        if "=>" in clause:
            condition, _, value = clause.partition("=>")
            branches.append((condition.strip(), value.strip()))
        else:
            default = clause
    expression = f"({default})"
    for condition, value in reversed(branches):
        expression = f"(({value}) if ({condition}) else {expression})"
    return expression


def _expand_piecewise(formula: str) -> str:
    """Rewrite every `piecewise(...)` call, innermost first."""
    while True:
        start = formula.find("piecewise(")
        if start == -1:
            return formula
        depth = 0
        for index in range(start + len("piecewise"), len(formula)):
            if formula[index] == "(":
                depth += 1
            elif formula[index] == ")":
                depth -= 1
                if depth == 0:
                    body = formula[start + len("piecewise(") : index]
                    formula = (
                        formula[:start]
                        + _translate_piecewise(body)
                        + formula[index + 1 :]
                    )
                    break
        else:  # pragma: no cover - unbalanced parentheses in a pinned file
            raise ValueError(f"unbalanced piecewise in {formula!r}")


def translate(formula: str) -> str:
    """The formula as a Python expression, with the notation mapped across."""
    expression = _expand_piecewise(formula)
    expression = expression.replace("&&", " and ").replace("||", " or ")
    # `^` is exponentiation here, not Python's exclusive or.
    expression = expression.replace("^", "**")
    return expression


#: A quoted string in the translated expression. Identifiers inside one are
#: not names the formula reads -- a piecewise with no default branch
#: translates to `float('nan')`, whose `nan` is text, not a quantity.
_STRING_LITERAL = re.compile(r"'[^']*'|\"[^\"]*\"")


@lru_cache(maxsize=512)
def free_names(formula: str) -> frozenset[str]:
    """The quantities a formula reads, excluding the functions it calls."""
    expression = _STRING_LITERAL.sub("", translate(formula))
    found = set(_IDENTIFIER.findall(expression))
    return frozenset(found - set(_FUNCTIONS) - {"if", "else", "and", "or", "float"})


def evaluate(formula: str, names: dict[str, float]) -> float:
    """Evaluate a pinned formula against `names`.

    Every name the formula reads must be supplied. Defaulting an absent input
    to zero would make a restored equation agree with nothing in particular,
    and the whole point of restoring it is to compare it with something.
    """
    required = free_names(formula)
    absent = sorted(name for name in required if name not in names)
    if absent:
        raise KeyError(
            f"{formula!r} reads {', '.join(absent)}, which the caller did not supply"
        )
    scope = _Names({name: names[name] for name in required})
    # The text is the pinned reference's own, checksummed per diagram, and it
    # is evaluated with no builtins and only the reference's functions in
    # scope. Nothing the caller supplies reaches this as source.
    value = eval(
        _compiled(formula),
        {"__builtins__": {}, **_FUNCTIONS},
        scope,
    )
    return float(value)


@lru_cache(maxsize=512)
def _compiled(formula: str) -> Any:
    """The translated formula, compiled once.

    A regulated module evaluates its equations on every right-hand side, and
    the engine evaluates the right-hand side thousands of times in a run.
    Translating and parsing the text each time made that the dominant cost.
    """
    return compile(translate(formula), "<biouml>", "eval")


# --- the reference's own operating point ------------------------------------


@lru_cache(maxsize=1)
def reference_steady_state() -> dict[str, float]:
    """Every parameter value in the committed SBML export.

    This is the operating point the export was deposited at, and it is what
    makes the restored equations checkable: a variable the export froze was
    frozen *at the value its equation takes here*, so recomputing it from the
    equation must return the constant.
    """
    import xml.etree.ElementTree as ET

    values: dict[str, float] = {}
    root = ET.parse(REFERENCE_PATH).getroot()
    for parameter in root.iter(f"{SBML_NAMESPACE}parameter"):
        name = parameter.attrib.get("id")
        raw = parameter.attrib.get("value")
        if name is not None and raw is not None:
            values[name] = float(raw)
    return values


@lru_cache(maxsize=1)
def frozen_variable_split() -> tuple[frozenset[str], frozenset[str]]:
    """The frozen ledger, split by whether this reference restores it.

    Returns `(restored, constant)`. A ledger entry is *restored* when the
    authors' repository carries an equation for it, and *constant* when it
    does not -- which, for all thirteen of them, is because the quantity is a
    model parameter rather than a lost equation.
    """
    import csv

    restored: set[str] = set()
    constant: set[str] = set()
    with FROZEN_LEDGER_PATH.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            module = row["reference_module"]
            symbol = row["reference_symbol"]
            target = restored if has_equation(module, symbol) else constant
            target.add(f"{module}__{symbol}")
    return frozenset(restored), frozenset(constant)
