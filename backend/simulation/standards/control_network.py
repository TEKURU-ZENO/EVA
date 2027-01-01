"""The Guyton 1972 control network, read from the pinned files.

Seventeen files, 176 assignment rules, 33 rate rules, 406 parameters.
Transcribing that would be 176 chances to mistype a subscript, and the
mistyped one would still integrate. So this reads the formulas from the
committed files and compiles them, the way `calcium_network` does for the
pinned calcium deposit and `biouml_reference` for the cardiovascular
equations.

**Two modes, and the difference between them is WP-08's whole point.**

- `frozen_derivatives(key)` evaluates one submodel with its cross-links left
  exactly as the file has them: constants. This is how EVA claims
  equivalence with the pinned reference, and it is checked against
  roadrunner submodel by submodel.
- `restored_derivatives(...)` evaluates the union with those cross-links
  live. Twenty-one parameters in these files are another submodel's output,
  frozen at an operating point: aldosterone cannot reach the electrolytes it
  regulates, the electrolytes cannot reach the aldosterone they stimulate,
  thirst cannot reach body water, and the autonomic drive cannot reach the
  antidiuretic hormone. Reproduced faithfully, the seventeen are seventeen
  open loops. Restored, they are a control system.

This is the same two-layer shape WP-06 used for the renal regulation the
SBML export lost: the modules that reproduce the export are not changed,
because the equivalence claim is about a file which has these as constants.

**What makes the merge safe, each checked rather than assumed.** No
quantity is computed by two submodels, so there is exactly one owner for
every name. The eleven constants that appear in more than one file agree on
their value. And the union's 176 assignment rules admit a topological order,
so the loops in this reference are state-to-state -- ordinary ODE coupling
-- and not algebraic loops needing a solver.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from functools import lru_cache
from typing import Any

from backend.simulation.standards import control_reference as reference

__all__ = [
    "SWITCH_REPAIR",
    "assignments",
    "clock_knob_reach",
    "component_order",
    "components",
    "consistency",
    "constants",
    "cross_links",
    "evaluation_order",
    "frozen_derivatives",
    "initial_state",
    "owners",
    "plant_variables",
    "reads",
    "restored_derivatives",
    "shared_constants",
    "states",
]

_NAME = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")

#: Names in a formula that are operators or functions rather than
#: quantities. `piecewise` is SBML's, and its arguments are value-first.
_RESERVED = frozenset(
    {
        "abs",
        "and",
        "ceil",
        "eq",
        "exp",
        "floor",
        "geq",
        "gt",
        "leq",
        "lt",
        "ln",
        "log",
        "max",
        "min",
        "neq",
        "not",
        "or",
        "piecewise",
        "pow",
        "sqrt",
        "time",
        "xor",
    }
)


def _piecewise(*arguments: float) -> float:
    """SBML's piecewise, which is value-first: (value, condition, ..., other)."""
    pairs = list(arguments)
    default = pairs.pop() if len(pairs) % 2 else None
    for index in range(0, len(pairs) - 1, 2):
        if pairs[index + 1]:
            return float(pairs[index])
    if default is None:
        raise ValueError("piecewise with no matching condition and no default")
    return float(default)


_FUNCTIONS: dict[str, Any] = {
    "exp": math.exp,
    "ln": math.log,
    "log": math.log10,
    "sqrt": math.sqrt,
    "abs": abs,
    "pow": pow,
    "floor": math.floor,
    "ceil": math.ceil,
    "max": max,
    "min": min,
    "piecewise": _piecewise,
}


def _translate(formula: str) -> str:
    """libsbml's L3 text as a Python expression."""
    return formula.replace("^", "**").replace("&&", " and ").replace("||", " or ")


@dataclass(frozen=True)
class _Network:
    assignments: dict[str, str]
    rates: dict[str, str]
    owner: dict[str, str]
    constants: dict[str, float]
    shared: dict[str, dict[str, float]]
    frozen_by: dict[str, dict[str, float]]
    submodel_of: dict[str, str]
    order: tuple[str, ...]


@lru_cache(maxsize=1)
def _network() -> _Network:
    """Read, merge and order the seventeen. Refuses anything ambiguous."""
    import libsbml

    assignments_: dict[str, str] = {}
    rates_: dict[str, str] = {}
    owner: dict[str, str] = {}
    merged: dict[str, float] = {}
    per_file: dict[str, dict[str, float]] = {}
    frozen_by: dict[str, dict[str, float]] = {}

    for key in reference.SUBMODELS:
        this = reference.submodel(key)
        reference.verify(key)
        model = libsbml.readSBML(str(this.path)).getModel()
        name = model.getId().replace("Guyton1972_", "")

        ruled: set[str] = set()
        for index in range(model.getNumRules()):
            rule = model.getRule(index)
            variable = rule.getVariable()
            ruled.add(variable)
            if variable in owner:
                raise ValueError(
                    f"{variable!r} is computed by both {owner[variable]!r} and "
                    f"{name!r}; the merge would be ambiguous"
                )
            owner[variable] = name
            formula = libsbml.formulaToL3String(rule.getMath())
            if formula is None:
                raise ValueError(f"{name}: rule for {variable!r} carries no formula")
            if rule.isAssignment():
                assignments_[variable] = formula
            elif rule.isRate():
                rates_[variable] = formula
            else:
                raise ValueError(
                    f"{name}: rule for {variable!r} is neither assignment nor rate"
                )

        own: dict[str, float] = {}
        for index in range(model.getNumParameters()):
            parameter = model.getParameter(index)
            if parameter.getId() in ruled:
                continue
            own[parameter.getId()] = float(parameter.getValue())
        per_file[name] = own
        frozen_by[name] = dict(own)
        merged.update(own)

    # A constant that several files carry must carry the same value in each.
    appearances: dict[str, dict[str, float]] = {}
    for name, own in per_file.items():
        for constant, value in own.items():
            appearances.setdefault(constant, {})[name] = value
    shared = {k: v for k, v in appearances.items() if len(v) > 1}
    for constant, values in shared.items():
        if len(set(values.values())) > 1:
            raise ValueError(
                f"constant {constant!r} disagrees across files: {values}; "
                "the merged parameter set would be ambiguous"
            )

    submodel_of = {state: owner[state] for state in rates_}
    return _Network(
        assignments=assignments_,
        rates=rates_,
        owner=owner,
        constants=merged,
        shared=shared,
        frozen_by=frozen_by,
        submodel_of=submodel_of,
        order=_order(assignments_),
    )


def _order(assignments_: dict[str, str]) -> tuple[str, ...]:
    """The assignment rules in dependency order, refusing an algebraic cycle."""
    depends = {
        name: {
            token
            for token in _NAME.findall(formula)
            if token in assignments_ and token != name and token not in _RESERVED
        }
        for name, formula in assignments_.items()
    }
    ordered: list[str] = []
    settled: set[str] = set()
    active: set[str] = set()

    def visit(name: str, trail: tuple[str, ...]) -> None:
        if name in settled:
            return
        if name in active:
            cycle = (*trail[trail.index(name) :], name)
            raise ValueError(
                f"algebraic cycle among assignment rules: {' -> '.join(cycle)}"
            )
        active.add(name)
        for dependency in sorted(depends[name]):
            visit(dependency, (*trail, name))
        active.discard(name)
        settled.add(name)
        ordered.append(name)

    for name in sorted(assignments_):
        visit(name, ())
    return tuple(ordered)


def assignments() -> dict[str, str]:
    """Every assignment rule in the union, by the quantity it computes."""
    return dict(_network().assignments)


def states() -> dict[str, str]:
    """Every rate rule in the union, by the state it advances."""
    return dict(_network().rates)


def owners() -> list[str]:
    """The submodel that owns each computed quantity, one entry per name."""
    return [_network().owner[name] for name in sorted(_network().owner)]


def constants() -> dict[str, float]:
    """The merged parameter set: every constant of every submodel."""
    return dict(_network().constants)


def shared_constants() -> dict[str, dict[str, float]]:
    """Constants carried by more than one file, with each file's value."""
    return {name: dict(values) for name, values in _network().shared.items()}


def evaluation_order() -> tuple[str, ...]:
    """The assignment rules in an order where each one's inputs are ready."""
    return _network().order


def reads(name: str) -> frozenset[str]:
    """The quantities a rule reads, refusing a name this reference has not."""
    net = _network()
    formula = net.assignments.get(name) or net.rates.get(name)
    if formula is None:
        raise KeyError(f"unknown quantity {name!r} in the control reference")
    return frozenset(
        token
        for token in _NAME.findall(formula)
        if token not in _RESERVED and token != name
    )


def cross_links() -> tuple[tuple[str, str, str], ...]:
    """Every constant that is really another submodel's output.

    Returns (consumer, quantity, producer). These are the cut control loops:
    frozen in the reference, live once restored.
    """
    net = _network()
    found: list[tuple[str, str, str]] = []
    for consumer, own in net.frozen_by.items():
        for quantity in sorted(own):
            producer = net.owner.get(quantity)
            if producer is not None and producer != consumer:
                found.append((consumer, quantity, producer))
    return tuple(found)


@lru_cache(maxsize=1)
def components() -> tuple[tuple[str, ...], ...]:
    """The submodels grouped into strongly-connected components.

    A component is the smallest set that cannot be split without cutting a
    loop. Eight are single submodels; one is the body-fluid loop, which nine
    submodels mutually determine.
    """
    edges: dict[str, set[str]] = {name: set() for name in _network().frozen_by}
    for consumer, _, producer in cross_links():
        edges[consumer].add(producer)

    index: dict[str, int] = {}
    low: dict[str, int] = {}
    stack: list[str] = []
    on_stack: set[str] = set()
    found: list[tuple[str, ...]] = []
    counter = [0]

    def strong(node: str) -> None:
        index[node] = low[node] = counter[0]
        counter[0] += 1
        stack.append(node)
        on_stack.add(node)
        for neighbour in sorted(edges[node]):
            if neighbour not in index:
                strong(neighbour)
                low[node] = min(low[node], low[neighbour])
            elif neighbour in on_stack:
                low[node] = min(low[node], index[neighbour])
        if low[node] == index[node]:
            group: list[str] = []
            while True:
                member = stack.pop()
                on_stack.discard(member)
                group.append(member)
                if member == node:
                    break
            found.append(tuple(sorted(group)))

    for node in sorted(edges):
        if node not in index:
            strong(node)
    return tuple(sorted(found, key=lambda group: (-len(group), group)))


def component_order() -> tuple[tuple[str, ...], ...]:
    """The components in an order where each one's producers come first.

    Acyclic by construction -- condensing a graph by its strongly-connected
    components always is -- which is what lets these assemble as EVA organs
    at all, since the engine refuses a cycle in the signal graph.
    """
    groups = components()
    belongs = {name: group for group in groups for name in group}
    needs: dict[tuple[str, ...], set[tuple[str, ...]]] = {g: set() for g in groups}
    for consumer, _, producer in cross_links():
        here, there = belongs[consumer], belongs[producer]
        if here != there:
            needs[here].add(there)

    ordered: list[tuple[str, ...]] = []
    settled: set[tuple[str, ...]] = set()

    def visit(group: tuple[str, ...], trail: tuple[tuple[str, ...], ...]) -> None:
        if group in settled:
            return
        if group in trail:
            raise ValueError(f"cycle between components: {trail}")
        for dependency in sorted(needs[group]):
            visit(dependency, (*trail, group))
        settled.add(group)
        ordered.append(group)

    for group in groups:
        visit(group, ())
    return tuple(ordered)


#: The one structural break in the deposited set, and its repair.
#:
#: `PA1 = piecewise(PA - EXE, CRRFLX > 1e-7, CRRFLX)`. The autonomics file
#: leaves `CRRFLX` at zero, so `PA1` -- the pressure the baroreceptors see,
#: read by `ADHPA`, `AUB`, `AUC` and `AUN` -- is zero too. As deposited,
#: that submodel's baroreflex sees no pressure at all.
#:
#: The repair is not a guess. The antidiuretic-hormone file, frozen at the
#: same operating point, carries `PA1 = 103.525`, and `PA - EXE` in the
#: merged set is 103.525 exactly, to every digit. So the reference itself
#: says which branch was intended, and one flag is moved above its own
#: threshold to take it. Nothing else is changed.
SWITCH_REPAIR: dict[str, float] = {"CRRFLX": 1.0}


def consistency() -> tuple[dict[str, object], ...]:
    """Every cross-link, with what each side of it says the value is.

    A submodel was frozen at its own operating point, and the seventeen were
    not equilibrated together, so a link can disagree with its producer
    without either being wrong. This reports the disagreement rather than
    hiding it: nine links agree to the last digit, the rest differ by the
    distance between two operating points.

    `agrees` is judged on the quantity's own scale. Judged relatively, a
    near-zero pulmonary driving pressure looks catastrophically wrong when
    it is off by five ten-thousandths of a millimetre of mercury, which is
    the `worst_deviation` lesson from the endocrine axes.
    """
    net = _network()
    scope: dict[str, float] = dict(net.constants)
    scope.update(initial_state())
    scope["time"] = 0.0
    _resolve(scope)

    found: list[dict[str, object]] = []
    for consumer, quantity, producer in cross_links():
        frozen = float(net.frozen_by[consumer][quantity])
        restored = float(scope[quantity])
        gap = abs(restored - frozen)
        scale = max(abs(frozen), abs(restored))
        found.append(
            {
                "consumer": consumer,
                "quantity": quantity,
                "producer": producer,
                "frozen": frozen,
                "restored": restored,
                "absolute_gap": gap,
                "relative_gap": gap / scale if scale else 0.0,
                "agrees": gap <= 1e-6 * max(scale, 1e-12),
            }
        )
    return tuple(found)


def plant_variables() -> dict[str, dict[str, object]]:
    """Quantities the control layer reads that no submodel computes.

    The reason the restored loops cannot be closed on their own. These
    seventeen files are Guyton's control layer; the circulation it controls
    was never deposited as a submodel, so every pressure the loops act on --
    systemic arterial, right atrial, left atrial, pulmonary arterial -- is
    pinned by hand. The control layer regulates constants.

    EVA has that plant: the cardiovascular partition computes these
    pressures. Joining them is real work and is not done here, because the
    two references do not agree on a clock (see `clock_knob_reach`).
    """
    net = _network()
    counts: dict[str, int] = {}
    for name in list(net.assignments) + list(net.rates):
        for token in reads(name):
            if (
                token not in net.assignments
                and token not in net.rates
                and token in net.constants
            ):
                counts[token] = counts.get(token, 0) + 1
    return {
        name: {
            "frozen_at": net.constants[name],
            "read_by_rules": count,
            "held_in_files": sorted(
                holder for holder, own in net.frozen_by.items() if name in own
            ),
        }
        for name, count in sorted(counts.items(), key=lambda item: -item[1])
    }


def clock_knob_reach() -> dict[str, tuple[str, ...]]:
    """Which rate rules the reference's `tu` scale factor actually reaches.

    `tu` is frozen at 1 in eleven files and divides a time constant in
    seventeen rate rules, which makes it look like the knob that would move
    this model on to another clock. It is not one: sixteen rate rules never
    touch it, even through an assignment. Setting `tu` would rescale half
    the system's time constants and leave the rest, and the result would
    integrate without complaint while no longer being the reference.
    """
    net = _network()
    reached: list[str] = []
    for state in net.rates:
        seen: set[str] = set()
        frontier = list(reads(state))
        hit = False
        while frontier:
            token = frontier.pop()
            if token in seen:
                continue
            seen.add(token)
            if token == "tu":
                hit = True
                break
            if token in net.assignments:
                frontier.extend(reads(token))
        if hit:
            reached.append(state)
    return {
        "scaled": tuple(sorted(reached)),
        "unscaled": tuple(sorted(set(net.rates) - set(reached))),
    }


@lru_cache(maxsize=1)
def _initial_state() -> tuple[tuple[str, float], ...]:
    """Read once: every `initial_values` call builds a fresh RoadRunner.

    A fresh runtime per submodel is the project's pinned hazard, but sixteen
    of them is a quarter of a second, and every organ asks for its own start.
    Uncached, building the nine organs cost a hundred and forty-four runtime
    constructions.
    """
    start: dict[str, float] = {}
    for key in reference.SUBMODELS:
        if reference.submodel(key).states:
            start.update(reference.initial_values(key))
    return tuple(sorted(start.items()))


def initial_state() -> dict[str, float]:
    """Each of the 33 states at the value its own file sets."""
    return dict(_initial_state())


def _evaluate(formula: str, scope: dict[str, float]) -> float:
    return float(eval(_compiled(formula), {"__builtins__": {}, **_FUNCTIONS}, scope))


@lru_cache(maxsize=4096)
def _compiled(formula: str) -> Any:
    return compile(_translate(formula), "<control>", "eval")


def _resolve(scope: dict[str, float], wanted: frozenset[str] | None = None) -> None:
    """Run the assignment rules in order, filling `scope` in place."""
    net = _network()
    for name in net.order:
        if wanted is not None and name not in wanted:
            continue
        scope[name] = _evaluate(net.assignments[name], scope)


def _needed_within(names: frozenset[str], allowed: frozenset[str]) -> frozenset[str]:
    """The rules a formula set needs, staying inside one submodel's own.

    The closure stops at a name the submodel does not own: in the pinned
    file that name is a constant, so there is nothing further to resolve.
    """
    net = _network()
    wanted: set[str] = set()
    frontier = [name for name in names if name in allowed]
    while frontier:
        name = frontier.pop()
        if name in wanted:
            continue
        wanted.add(name)
        frontier.extend(
            token
            for token in _NAME.findall(net.assignments[name])
            if token in allowed and token not in _RESERVED
        )
    return frozenset(wanted)


def _needed_for(names: frozenset[str]) -> frozenset[str]:
    """The assignment rules a set of formulas needs, transitively."""
    net = _network()
    wanted: set[str] = set()
    frontier = list(names)
    while frontier:
        name = frontier.pop()
        if name in wanted or name not in net.assignments:
            continue
        wanted.add(name)
        frontier.extend(
            token
            for token in _NAME.findall(net.assignments[name])
            if token not in _RESERVED
        )
    return frozenset(wanted)


def frozen_derivatives(key: str) -> dict[str, float]:
    """One submodel's derivatives with its cross-links left frozen.

    Exactly what the pinned file computes, which is what
    `tests/standards/test_control_network.py` checks against roadrunner.
    """
    net = _network()
    own_name = _submodel_name(key)
    own_states = [
        state for state, holder in net.submodel_of.items() if holder == own_name
    ]
    if not own_states:
        return {}

    scope: dict[str, float] = dict(net.frozen_by[own_name])
    scope.update(reference.initial_values(key))
    scope["time"] = 0.0

    # Only the rules this submodel owns. Everything else its formulas
    # mention, the file holds as a constant -- which is what being frozen
    # means, and pulling in the real producer's rule here would give the
    # restored network, not the pinned one.
    own_rules = frozenset(
        name
        for name, holder in net.owner.items()
        if holder == own_name and name in net.assignments
    )
    wanted = _needed_within(
        frozenset().union(*(reads(state) for state in own_states)), own_rules
    )
    _resolve(scope, wanted)
    return {state: _evaluate(net.rates[state], scope) for state in own_states}


@lru_cache(maxsize=32)
def _submodel_name(key: str) -> str:
    """The file's own model id for a manifest key, e.g. 'Electrolytes'."""
    import libsbml

    path = reference.submodel(key).path
    model = libsbml.readSBML(str(path)).getModel()
    return str(model.getId()).replace("Guyton1972_", "")


def restored_derivatives(
    state: dict[str, float], t: float = 0.0, *, repair: bool = True
) -> dict[str, float]:
    """Every state's derivative with the twenty-one cross-links live.

    The control system WP-08 asks for: aldosterone reaching the electrolytes
    it regulates and the electrolytes reaching back, thirst reaching body
    water, and the baroreceptors reaching both the autonomic drive and the
    antidiuretic hormone.

    `repair` applies `SWITCH_REPAIR`, the single flag that the deposited
    autonomics file leaves in a branch where the baroreceptor pressure is
    zero. Pass `repair=False` to evaluate the set exactly as deposited,
    which is what `consistency` reports on.
    """
    net = _network()
    scope: dict[str, float] = dict(net.constants)
    if repair:
        scope.update(SWITCH_REPAIR)
    scope.update(state)
    scope["time"] = t
    _resolve(scope)
    return {name: _evaluate(formula, scope) for name, formula in net.rates.items()}
