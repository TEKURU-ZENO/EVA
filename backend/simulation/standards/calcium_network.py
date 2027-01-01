"""The pinned calcium network, read from the deposit and evaluated.

Peterson and Riggs 2010 is not four rate rules like the other two endocrine
axes. It is a reaction network: 31 species across 7 named compartments, 58
reactions, 141 assignment rules, 25 initial assignments and 268 parameters,
with the dynamics carried entirely by kinetic laws rather than by rate
rules. Transcribing that by hand into Python would be 141 chances to mistype
a subscript, and the mistyped one would still integrate.

So it is read from the committed file instead, the way the cardiovascular
reference's equations are in `biouml_reference`: the formulas are data,
compiled once and evaluated. What EVA adds on top is the partition -- which
organ owns which reactions -- and the deposit answers that itself, because
every species is already declared in an anatomical compartment.

**Why this can be evaluated simply.** Checked, not assumed: every
compartment has size 1.0, no species has `hasOnlySubstanceUnits`, there are
no algebraic rules, and no kinetic law declares a local parameter. So a
species' derivative is the plain stoichiometric sum of its reactions' rates,
with no volume conversion anywhere. `tests/standards/test_calcium_network.py`
holds those four facts as assertions, so a future reference that breaks one
of them fails rather than being quietly mis-evaluated.

**The vocabulary is small.** Across all 224 formulas the only functions are
`exp`, `ln` and `piecewise`, and the only relational operators are `<` and
`>`. `ln` is the natural logarithm here and no `log` appears, which matters
because the cardiovascular reference's `log` is base ten; the mapping is
written out in `_FUNCTIONS` either way.

**The deposit is a drug experiment.** Its one event is a teriparatide
dosing schedule, and `DOSES` reports it rather than leaving a reader to
discover that a "baseline" run has a 427 pg/mL spike in it.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from functools import lru_cache
from typing import Any

from backend.simulation.standards import endocrine_reference

__all__ = [
    "AXIS",
    "COMPARTMENTS",
    "Dose",
    "Reaction",
    "compartment_of",
    "constants",
    "derivatives",
    "doses",
    "free_names",
    "initial_species",
    "rates_of",
    "reaction",
    "reaction_rates",
    "reactions",
    "species_names",
    "species_read_by",
    "translate",
]

AXIS = "calcium"

#: The deposit's own compartments, in the order it declares them. These are
#: the partition: every species names one.
COMPARTMENTS: tuple[str, ...] = (
    "Gut",
    "Vasculature",
    "Bone",
    "PTH_Gland",
    "Kidney",
    "Intracellular",
    "Osteoblast_Intracellular",
)


def _piecewise(*args: float) -> float:
    """SBML's `piecewise(value, condition, ..., default)`.

    Value first, condition second -- the opposite order from the BioUML
    encoding the cardiovascular reference uses, which is why this is spelled
    out rather than shared.
    """
    for index in range(0, len(args) - 1, 2):
        if args[index + 1]:
            return float(args[index])
    return float(args[-1]) if len(args) % 2 else 0.0


_FUNCTIONS: dict[str, Any] = {
    "exp": math.exp,
    "ln": math.log,
    # Base ten, as in SBML's MathML: no formula in this deposit uses it, and
    # it is mapped rather than omitted so that a later one cannot silently
    # fall through to Python's natural `log`.
    "log": math.log10,
    "sqrt": math.sqrt,
    "abs": abs,
    "piecewise": _piecewise,
}

_NAME = re.compile(r"(?<![A-Za-z0-9_.])([A-Za-z_][A-Za-z0-9_]*)")


def translate(formula: str) -> str:
    """The deposit's formula as a Python expression."""
    return formula.replace("^", "**").replace("&&", " and ").replace("||", " or ")


@lru_cache(maxsize=4096)
def _compiled(formula: str) -> Any:
    return compile(translate(formula), "<calcium>", "eval")


@lru_cache(maxsize=4096)
def free_names(formula: str) -> frozenset[str]:
    """Every name a formula reads, functions excluded."""
    return frozenset(
        name for name in _NAME.findall(translate(formula)) if name not in _FUNCTIONS
    ) - {"and", "or", "not", "True", "False"}


def _evaluate(formula: str, scope: dict[str, float]) -> float:
    # The formulas come from a checksummed file in this repository, not from
    # input: `endocrine_reference.verify` refuses a changed one before any of
    # this is read. Builtins are stripped and only the functions above are in
    # scope, so a formula can reach nothing else.
    return float(eval(_compiled(formula), {"__builtins__": {}, **_FUNCTIONS}, scope))


@dataclass(frozen=True)
class Reaction:
    """One reaction: what it consumes, what it makes, and at what rate."""

    identifier: str
    reactants: tuple[tuple[str, float], ...]
    products: tuple[tuple[str, float], ...]
    law: str
    #: The compartment of the species it touches, where they agree on one.
    #: `None` where a reaction crosses a boundary, which is what transport is.
    compartment: str | None

    @property
    def touches(self) -> frozenset[str]:
        return frozenset(
            [name for name, _ in self.reactants] + [name for name, _ in self.products]
        )


@dataclass(frozen=True)
class Dose:
    """One scheduled administration, from the deposit's dosing event."""

    at_hours: float
    micrograms: float
    #: Picomoles per litre the event assigns, the dose over PTH(1-34)'s
    #: 4117.8 g/mol as the deposit itself converts it.
    subcutaneous: float


@dataclass(frozen=True)
class _Network:
    parameters: dict[str, float]
    species: dict[str, str]
    initial_concentrations: dict[str, float]
    initial_assignments: tuple[tuple[str, str], ...]
    assignment_rules: tuple[tuple[str, str], ...]
    reactions: tuple[Reaction, ...]
    doses: tuple[Dose, ...]
    sizes: dict[str, float]


def _order_assignments(
    rules: list[tuple[str, str]], known: set[str]
) -> tuple[tuple[str, str], ...]:
    """Assignment rules sorted so each one's inputs are resolved before it.

    SBML requires the assignment graph to be acyclic but says nothing about
    document order, so evaluating 141 rules as written can read a value that
    a later rule has yet to produce. Measured here, this deposit's rules do
    happen to be in dependency order already -- so this sort changes nothing
    today, and the test that proves the order valid is what would catch a
    revision that reordered them.
    """
    remaining = dict(rules)
    resolved: set[str] = set(known)
    ordered: list[tuple[str, str]] = []
    while remaining:
        ready = [
            name
            for name, formula in remaining.items()
            if not (free_names(formula) & set(remaining) - {name})
        ]
        if not ready:
            raise ValueError(
                "the deposit's assignment rules contain a cycle, which SBML "
                f"forbids: {sorted(remaining)}"
            )
        for name in sorted(ready):
            ordered.append((name, remaining.pop(name)))
            resolved.add(name)
    return tuple(ordered)


@lru_cache(maxsize=1)
def _network() -> _Network:
    """The deposit, parsed once. Refuses a file that no longer checksums."""
    import libsbml

    axis = endocrine_reference.axis(AXIS)
    endocrine_reference.verify(AXIS)
    model = libsbml.readSBML(str(axis.path)).getModel()

    parameters = {
        model.getParameter(i).getId(): float(model.getParameter(i).getValue())
        for i in range(model.getNumParameters())
        if model.getParameter(i).isSetValue()
    }
    species: dict[str, str] = {}
    initial: dict[str, float] = {}
    for index in range(model.getNumSpecies()):
        entry = model.getSpecies(index)
        species[entry.getId()] = entry.getCompartment()
        initial[entry.getId()] = (
            float(entry.getInitialConcentration())
            if entry.isSetInitialConcentration()
            else 0.0
        )

    initial_assignments = tuple(
        (
            model.getInitialAssignment(i).getSymbol(),
            libsbml.formulaToL3String(model.getInitialAssignment(i).getMath()),
        )
        for i in range(model.getNumInitialAssignments())
    )

    rules: list[tuple[str, str]] = []
    for index in range(model.getNumRules()):
        rule = model.getRule(index)
        if not rule.isAssignment():
            raise ValueError(
                f"{axis.path}: rule for {rule.getVariable()!r} is not an "
                "assignment; this loader evaluates assignment rules only"
            )
        rules.append((rule.getVariable(), libsbml.formulaToL3String(rule.getMath())))

    built: list[Reaction] = []
    for index in range(model.getNumReactions()):
        entry = model.getReaction(index)
        law = entry.getKineticLaw()
        if law is None:
            raise ValueError(f"{axis.path}: reaction {entry.getId()!r} has no law")
        reactants = tuple(
            (
                entry.getReactant(j).getSpecies(),
                float(entry.getReactant(j).getStoichiometry()),
            )
            for j in range(entry.getNumReactants())
        )
        products = tuple(
            (
                entry.getProduct(j).getSpecies(),
                float(entry.getProduct(j).getStoichiometry()),
            )
            for j in range(entry.getNumProducts())
        )
        touched = {name for name, _ in reactants} | {name for name, _ in products}
        homes = {species[name] for name in touched if name in species}
        built.append(
            Reaction(
                identifier=entry.getId(),
                reactants=reactants,
                products=products,
                law=libsbml.formulaToL3String(law.getMath()),
                compartment=homes.pop() if len(homes) == 1 else None,
            )
        )

    sizes = {
        model.getCompartment(i).getId(): float(model.getCompartment(i).getSize())
        for i in range(model.getNumCompartments())
    }

    # The dosing event, read rather than assumed. Its parameters are the
    # schedule; the assignment is the conversion to pmol/L.
    count = int(parameters.get("teri_number_of_doses", 0.0))
    first = parameters.get("teri_times_initial", 0.0)
    every = parameters.get("teri_times_interval", 0.0)
    micrograms = parameters.get("teri_dose_mcg", 0.0)
    schedule = tuple(
        Dose(
            at_hours=first + every * step,
            micrograms=micrograms,
            subcutaneous=micrograms * 1.0e6 / 4117.8,
        )
        for step in range(count)
    )

    known = set(parameters) | set(species) | {"time"}
    return _Network(
        parameters=parameters,
        species=species,
        initial_concentrations=initial,
        initial_assignments=initial_assignments,
        assignment_rules=_order_assignments(rules, known),
        reactions=tuple(built),
        doses=schedule,
        sizes=sizes,
    )


def species_names() -> tuple[str, ...]:
    """Every species, in the deposit's own order."""
    return tuple(_network().species)


def compartment_of(name: str) -> str:
    """The compartment the deposit declares this species in."""
    try:
        return _network().species[name]
    except KeyError:
        raise KeyError(
            f"{name!r} is not a species of the calcium network. "
            f"Available: {sorted(_network().species)}"
        ) from None


def reactions(compartment: str | None = None) -> tuple[Reaction, ...]:
    """Every reaction, or those whose species all sit in one compartment."""
    if compartment is None:
        return _network().reactions
    if compartment not in COMPARTMENTS:
        raise KeyError(
            f"{compartment!r} is not a compartment of this deposit. "
            f"Available: {list(COMPARTMENTS)}"
        )
    return tuple(r for r in _network().reactions if r.compartment == compartment)


@lru_cache(maxsize=1)
def _rule_reads() -> dict[str, frozenset[str]]:
    """Every assignment rule's transitive species dependencies.

    An assignment rule may read another rule, which reads another, and the
    leaves of that chain are species and constants. A module that evaluates
    a kinetic law therefore reads far more species than the law mentions,
    and this is how it finds out which -- so `required_pools` is computed
    from the deposit rather than guessed by a reader of the formulas.
    """
    net = _network()
    species = set(net.species)
    reads: dict[str, frozenset[str]] = {}
    for name, formula in net.assignment_rules:
        found: set[str] = set()
        for leaf in free_names(formula):
            if leaf in species:
                found.add(leaf)
            elif leaf in reads:
                found |= reads[leaf]
        reads[name] = frozenset(found)
    return reads


def species_read_by(formula: str) -> frozenset[str]:
    """Which species a formula depends on, following the assignment rules."""
    rules = _rule_reads()
    species = set(_network().species)
    found: set[str] = set()
    for leaf in free_names(formula):
        if leaf in species:
            found.add(leaf)
        elif leaf in rules:
            found |= rules[leaf]
    return frozenset(found)


def doses() -> tuple[Dose, ...]:
    """The teriparatide schedule the deposit's event encodes."""
    return _network().doses


@lru_cache(maxsize=1)
def _resolved_initials() -> tuple[dict[str, float], dict[str, float]]:
    """Constants and species values after the 25 initial assignments."""
    net = _network()
    scope: dict[str, float] = {
        **net.parameters,
        **net.initial_concentrations,
        "time": 0.0,
    }
    # Initial assignments may read each other, so they are ordered too.
    for name, formula in _order_assignments(list(net.initial_assignments), set(scope)):
        scope[name] = _evaluate(formula, scope)

    species = {name: scope[name] for name in net.species}
    constants = {
        name: value
        for name, value in scope.items()
        if name not in net.species and name != "time"
    }
    return constants, species


def constants() -> dict[str, float]:
    """Parameters and derived constants, after the initial assignments."""
    return dict(_resolved_initials()[0])


def initial_species() -> dict[str, float]:
    """Species values at time zero, after the initial assignments."""
    return dict(_resolved_initials()[1])


@lru_cache(maxsize=256)
def _rules_for(formulas: tuple[str, ...]) -> tuple[tuple[str, str], ...]:
    """The assignment rules these formulas need, in evaluation order.

    An organ module owns a handful of the 58 reactions and should evaluate
    only the rules they reach, not all 141 -- both because seven modules
    re-resolving the whole rule set every right-hand side is seven times the
    work, and because a module's declared interface should be what it
    actually reads.
    """
    ordered = _network().assignment_rules
    by_name = dict(ordered)
    wanted: set[str] = set()
    frontier = [leaf for formula in formulas for leaf in free_names(formula)]
    while frontier:
        name = frontier.pop()
        if name in by_name and name not in wanted:
            wanted.add(name)
            frontier.extend(free_names(by_name[name]))
    return tuple((name, formula) for name, formula in ordered if name in wanted)


def rates_of(
    identifiers: tuple[str, ...], t: float, species: dict[str, float]
) -> dict[str, float]:
    """The rates of named reactions, resolving only the rules they need."""
    chosen = tuple(_by_identifier()[name] for name in identifiers)
    scope: dict[str, float] = {**constants(), **species, "time": t}
    for name, formula in _rules_for(tuple(r.law for r in chosen)):
        scope[name] = _evaluate(formula, scope)
    return {r.identifier: _evaluate(r.law, scope) for r in chosen}


@lru_cache(maxsize=1)
def _by_identifier() -> dict[str, Reaction]:
    return {r.identifier: r for r in _network().reactions}


def reaction(identifier: str) -> Reaction:
    """One reaction by its identifier."""
    try:
        return _by_identifier()[identifier]
    except KeyError:
        raise KeyError(
            f"{identifier!r} is not a reaction of the calcium network"
        ) from None


def _scope(t: float, species: dict[str, float]) -> dict[str, float]:
    scope: dict[str, float] = {**constants(), **species, "time": t}
    for name, formula in _network().assignment_rules:
        scope[name] = _evaluate(formula, scope)
    return scope


def reaction_rates(t: float, species: dict[str, float]) -> dict[str, float]:
    """Every reaction's rate at this time and state, keyed by reaction id."""
    scope = _scope(t, species)
    return {r.identifier: _evaluate(r.law, scope) for r in _network().reactions}


def derivatives(t: float, species: dict[str, float]) -> dict[str, float]:
    """Every species' derivative, per hour, as the deposit defines it.

    A plain stoichiometric sum: every compartment is size 1.0 and no species
    carries substance units, both checked in this module's tests, so there is
    no volume conversion to apply.
    """
    rates = reaction_rates(t, species)
    out = dict.fromkeys(_network().species, 0.0)
    for reaction in _network().reactions:
        rate = rates[reaction.identifier]
        for name, stoichiometry in reaction.reactants:
            if name in out:
                out[name] -= stoichiometry * rate
        for name, stoichiometry in reaction.products:
            if name in out:
                out[name] += stoichiometry * rate
    return out
