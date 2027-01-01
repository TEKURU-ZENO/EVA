"""The lipid half of Sips 2015, compiled from the pinned file.

Sips 2015 is Dalla Man 2007 plus six states, and EVA already reproduces
Dalla Man: five organs carry those twelve states under the same symbols.
So WP-09's adipose work does not need a second glucose model -- it needs
the six equations Sips adds, evaluated exactly as the deposit writes them,
and the two places where they reach back into the glucose half.

**What the six are.** `species_1` to `species_3` are a three-stage insulin
delay chain driven by the plasma insulin concentration; `species_6` is a
second, slower insulin state; `species_4` is the plasma non-esterified
fatty-acid pool, with insulin-independent clearance, insulin-dependent
clearance, constant basal lipolysis and a meal appearance term; and
`species_5` is the delayed fatty-acid signal through which the pool acts on
the rest of the body. The deposit gives these ids and carries the real
names only as SBML `name` attributes, which is why
`metabolic_reference.lipid_state_names` exists.

**Where the return arm is.** Two assignments in the glucose half read
`species_5`, and they are what makes this deposit answer WP-09's ask rather
than merely sit beside it:

* ``EGP = ... + parameter_3 * species_5`` -- the fatty-acid signal adds to
  endogenous glucose production. Adipose to liver.
* ``V_mmax = (1 - part) * (V_m0 + parameter_4 * X / species_5)`` -- it
  divides into the maximal insulin-dependent glucose uptake. Adipose to
  muscle.

Nothing else in the glucose half reads a lipid state, and the check that
establishes that walks the whole dependency closure rather than looking for
direct mentions: `species_4` is read only by its own clearance terms, and a
reader who stopped there would conclude the coupling runs one way.

**The meal term is a polynomial in time.** `parameter_28` is a quartic in
`time`, so this half is explicitly time-dependent and cannot be evaluated
at a state alone. That is the deposit's own fit to measured postprandial
fatty-acid appearance, not a mechanism, and nothing here pretends it is.

The formulas are read from the committed SBML and compiled. None is
retyped.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from functools import lru_cache
from typing import Any

import libsbml

from backend.simulation.standards import metabolic_reference as reference

__all__ = [
    "GLUCOSE_COUPLING",
    "LIPID_STATES",
    "PLASMA_INSULIN_INPUT",
    "assignments",
    "constants",
    "derivatives",
    "initial_state",
    "reads",
]

#: The six states Sips adds, in the deposit's own ids.
LIPID_STATES: tuple[str, ...] = (
    "species_1",
    "species_2",
    "species_3",
    "species_4",
    "species_5",
    "species_6",
)

#: The one quantity the lipid half reads from the glucose half.
PLASMA_INSULIN_INPUT = "I_p"

#: The two assignments in the glucose half that read the lipid signal, and
#: the organ each belongs to in EVA's existing partition.
GLUCOSE_COUPLING: dict[str, str] = {
    "EGP": "liver",
    "V_mmax": "periphery",
}

_NAME = re.compile(r"[A-Za-z_]\w*")
_RESERVED = frozenset({"piecewise", "pow", "abs", "exp", "log", "ln", "time"})


def _piecewise(*args: float) -> float:
    """SBML `piecewise(value, condition, ..., default)`, value first."""
    pairs = list(args)
    while len(pairs) >= 2:
        value, condition = pairs[0], pairs[1]
        if condition:
            return float(value)
        pairs = pairs[2:]
    return float(pairs[0]) if pairs else 0.0


_FUNCTIONS: dict[str, Any] = {
    "piecewise": _piecewise,
    "pow": pow,
    "abs": abs,
}


def _translate(formula: str) -> str:
    """SBML infix to Python infix."""
    return formula.replace("^", "**").replace("&&", " and ").replace("||", " or ")


@lru_cache(maxsize=256)
def _compiled(formula: str) -> Any:
    return compile(_translate(formula), "<lipid>", "eval")


def _evaluate(formula: str, scope: dict[str, float]) -> float:
    return float(eval(_compiled(formula), {"__builtins__": {}, **_FUNCTIONS}, scope))


@dataclass(frozen=True)
class _Half:
    rates: dict[str, str]
    assignments: dict[str, str]
    constants: dict[str, float]
    order: tuple[str, ...]


@lru_cache(maxsize=1)
def _half() -> _Half:
    """Read the lipid half out of the pinned deposit, once."""
    entry = reference.deposit("glucose_nefa")
    reference.verify("glucose_nefa")
    document = libsbml.readSBMLFromString(entry.path.read_text(encoding="utf-8"))
    model = document.getModel()
    if model is None:
        raise ValueError(f"{entry.path} does not parse as SBML")

    every_rate: dict[str, str] = {}
    every_assignment: dict[str, str] = {}
    for index in range(model.getNumRules()):
        rule = model.getRule(index)
        formula = libsbml.formulaToL3String(rule.getMath())
        if rule.isRate():
            every_rate[rule.getVariable()] = formula
        elif rule.isAssignment():
            every_assignment[rule.getVariable()] = formula

    rates = {name: every_rate[name] for name in LIPID_STATES}

    # Only the assignments the six actually need, found by closure rather
    # than by listing, so a deposit that grows a term does not silently
    # lose it here.
    needed: set[str] = set()
    frontier: list[str] = []
    for formula in rates.values():
        frontier.extend(_NAME.findall(formula))
    while frontier:
        token = frontier.pop()
        if token in needed:
            continue
        needed.add(token)
        if token in every_assignment:
            frontier.extend(_NAME.findall(every_assignment[token]))
    wanted = {
        name: every_assignment[name] for name in needed if name in every_assignment
    }

    values: dict[str, float] = {}
    for index in range(model.getNumParameters()):
        parameter = model.getParameter(index)
        if parameter.isSetValue():
            values[parameter.getId()] = float(parameter.getValue())
    # The states and the insulin input are supplied per call, never frozen.
    for name in (*LIPID_STATES, PLASMA_INSULIN_INPUT):
        values.pop(name, None)

    order = _order(wanted)
    return _Half(rates=rates, assignments=wanted, constants=values, order=order)


def _order(wanted: dict[str, str]) -> tuple[str, ...]:
    """A dependency order for the assignments, refusing a cycle."""
    resolved: list[str] = []
    state = dict.fromkeys(wanted, 0)

    def visit(name: str, trail: tuple[str, ...]) -> None:
        if state.get(name, 2) == 2:
            return
        if state[name] == 1:
            cycle = (*trail[trail.index(name) :], name)
            raise ValueError(
                f"the lipid half has an algebraic cycle: {' -> '.join(cycle)}"
            )
        state[name] = 1
        for token in _NAME.findall(wanted[name]):
            if token in wanted:
                visit(token, (*trail, name))
        state[name] = 2
        resolved.append(name)

    for name in sorted(wanted):
        visit(name, ())
    return tuple(resolved)


def assignments() -> dict[str, str]:
    """The assignment rules the six states need, as the file writes them."""
    return dict(_half().assignments)


def constants() -> dict[str, float]:
    """Every parameter the lipid half reads, from the file."""
    return dict(_half().constants)


def reads(name: str) -> frozenset[str]:
    """The names one rule mentions."""
    half = _half()
    if name in half.rates:
        return frozenset(_NAME.findall(half.rates[name])) - _RESERVED
    if name in half.assignments:
        return frozenset(_NAME.findall(half.assignments[name])) - _RESERVED
    raise KeyError(f"the lipid half has no rule for {name!r}")


def initial_state() -> dict[str, float]:
    """The six states at the values the deposit's own file sets."""
    start = reference.initial_values("glucose_nefa")
    return {name: start[name] for name in LIPID_STATES}


def derivatives(
    state: dict[str, float], t: float, plasma_insulin: float
) -> dict[str, float]:
    """The six derivatives at a state, a time, and a plasma insulin mass.

    `plasma_insulin` is Sips's `I_p`, the same quantity EVA already carries
    as the `plasma_insulin` pool, in the same unit: the deposit divides it
    by `V_I` itself to get a concentration, so nothing is converted here.
    """
    half = _half()
    scope: dict[str, float] = dict(half.constants)
    scope[PLASMA_INSULIN_INPUT] = plasma_insulin
    scope.update({name: state[name] for name in LIPID_STATES})
    scope["time"] = t
    for name in half.order:
        scope[name] = _evaluate(half.assignments[name], scope)
    return {name: _evaluate(half.rates[name], scope) for name in LIPID_STATES}
