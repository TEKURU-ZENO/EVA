"""The endocrine subsystem, and its assembly alongside the other simulators.

Three pinned axes -- hypothalamic-pituitary-adrenal, growth hormone, and
calcium with phosphate and bone -- partitioned into nineteen organs over
thirty-nine pools. They run as one endocrine system, and they run inside the
same engine as the cardiovascular and regulated renal systems.

**What "integrates with" is shown to mean here.** That the systems compose:
one engine holding all of them at once, with no pool claimed by two
producers, no signal produced twice or consumed unpublished, no unit
mismatch at a boundary and no cycle in the signal graph. The engine refuses
every one of those, so assembling the union is itself the test, and each
axis is then checked to still reproduce its own reference *inside* the
union -- which is the part that would break if composition perturbed
anything.

**What it is not shown to mean.** No hormone from these three axes is wired
into the cardiovascular, renal or metabolic equations, because none of the
pinned deposits carries a coefficient for it. Cortisol raises blood pressure
and opposes insulin; parathyroid hormone acts on the renal tubule; growth
hormone is diabetogenic. All three are real, none is quantified by anything
committed here, and writing a gain for them would be inventing the number
this project exists to avoid inventing. Those gaps are recorded as absences
in the registry rather than filled.

**Four partitions, in one engine.** WP-07's acceptance names the
cardiovascular, renal and metabolic simulators, so `integrated_system` holds
all three beside the endocrine axes: the cardiovascular partition with
WP-06's regulated nephron, the three endocrine axes, and the glucose-insulin
organs of Reference Experiment 001. Forty-nine organs, sixty-eight pools,
ninety-nine state variables.

**The respiratory partition is not in it, and that is a finding.** Its
`pulmonary_gas_exchange` publishes `arterial_oxygen_content`, and so does
the cardiovascular partition's `tissue_metabolism`. The engine refuses a
signal with two producers, correctly: the two models compute the same
quantity by different routes, one from alveolar gas and one from the
cardiovascular reference's own equation, and deciding which is authoritative
is a modelling judgement with evidence behind it -- the same kind of swap
WP-06 made for the nephron, not a merge. It is recorded as an absence
rather than resolved by picking one.

**Fluid-regulatory hormones are already elsewhere.** WP-07 lists them, and
they are not in these three axes: renin, angiotensin, aldosterone and the
antidiuretic hormone live in `backend.organs.endocrine.raas`,
`backend.organs.endocrine.hormonal` and `backend.organs.body.fluids`, inside
the cardiovascular and renal partition, where the reference that sources
them puts them. `integrated_system` is where the two meet.
"""

from __future__ import annotations

from backend.digital_human.state.schema import Pool
from backend.experiments.config import BASELINE_CONFIG, build_baseline
from backend.organs.endocrine import calcium, growth_hormone, hpa
from backend.organs.renal.regulated_system import regulated_renal_modules
from backend.simulation.core.contracts import OrganSimulator
from backend.simulation.coupling.blood import DEFAULT_POOL_UNITS, BloodCompartment
from backend.simulation.coupling.circulation import cardiovascular_compartment
from backend.simulation.coupling.engine import CouplingEngine

__all__ = [
    "AXES",
    "endocrine_compartment",
    "endocrine_modules",
    "endocrine_pool_units",
    "endocrine_system",
    "integrated_modules",
    "integrated_system",
    "metabolic_modules",
    "metabolic_pools",
]

#: The three pinned axes, with the builders that make each one's organs.
AXES: tuple[str, ...] = ("hpa", "growth_hormone", "calcium")


def endocrine_pool_units() -> dict[str, str]:
    """Every endocrine pool with its unit, across the three axes.

    Raises if two axes ever claim the same pool name: the three are
    independent encodings and a shared name would silently merge two
    quantities into one balance.
    """
    units: dict[str, str] = {}
    for axis_units in (hpa.POOL_UNITS, growth_hormone.POOL_UNITS, _calcium_units()):
        clashing = sorted(set(axis_units) & set(units))
        if clashing:
            raise ValueError(
                f"two endocrine axes claim the same pools: {clashing}. "
                "Each axis is a separate encoding; a shared name would merge "
                "two quantities into one balance."
            )
        units.update(axis_units)
    return units


def _calcium_units() -> dict[str, str]:
    compartment = calcium.calcium_compartment()
    return {name: compartment.unit(name) for name in compartment.pool_names()}


def endocrine_modules() -> dict[str, OrganSimulator]:
    """All nineteen organs of the three axes, keyed by name."""
    modules: dict[str, OrganSimulator] = {}
    for built in (
        hpa.hpa_modules(),
        growth_hormone.growth_hormone_modules(),
        calcium.calcium_modules(),
    ):
        clashing = sorted(set(built) & set(modules))
        if clashing:
            raise ValueError(f"two endocrine axes define the same organ: {clashing}")
        modules.update(built)
    return modules


def endocrine_compartment(
    values: dict[str, float] | None = None,
) -> BloodCompartment:
    """The thirty-nine endocrine pools, each at its own deposit's start."""
    values = values or {}
    units = endocrine_pool_units()
    unknown = sorted(set(values) - set(units))
    if unknown:
        raise KeyError(f"not endocrine pools: {unknown}. Available: {sorted(units)}")
    initial: dict[str, float] = {
        **hpa.INITIAL_POOLS,
        **growth_hormone.INITIAL_POOLS,
        **{
            calcium.POOL_NAMES[symbol]: value
            for symbol, value in calcium.initial_species_by_symbol().items()
        },
    }
    return BloodCompartment(
        pools={
            name: Pool(name=name, value=values.get(name, initial[name]), unit=unit)
            for name, unit in units.items()
        }
    )


def endocrine_system(pools: dict[str, float] | None = None) -> CouplingEngine:
    """The three axes in one engine, each at its own reference's start."""
    return CouplingEngine(
        modules=endocrine_modules(), blood=endocrine_compartment(pools)
    )


def metabolic_modules() -> dict[str, OrganSimulator]:
    """The glucose-insulin partition, at its baseline scenario.

    Taken from `build_baseline` rather than rebuilt here, so the union holds
    the same seven organs Reference Experiment 001 reproduces and not a
    second, drifting copy of them.
    """
    baseline = build_baseline(BASELINE_CONFIG)
    return {key: baseline.module(key) for key in baseline.evaluation_order()}


def metabolic_pools() -> dict[str, Pool]:
    """The five glucose-insulin pools, at the baseline scenario's start.

    Built from the same two public sources `build_baseline` uses -- the
    decomposition's pool units and the scenario's initial pools -- rather
    than read off the baseline engine, whose compartment is private.
    """
    return {
        name: Pool(
            name=name,
            value=BASELINE_CONFIG.initial_pools.get(name, 0.0),
            unit=unit,
        )
        for name, unit in DEFAULT_POOL_UNITS.items()
    }


def integrated_modules() -> dict[str, OrganSimulator]:
    """The endocrine organs alongside the cardiovascular, renal and metabolic.

    `regulated_renal_modules` already returns the whole cardiovascular
    partition with WP-06's five nephron swaps applied, so this adds the
    endocrine axes to that rather than merging two partitions -- merging
    them leaves both the pinned and the regulated glomerulus publishing the
    efferent arteriolar resistance, and the engine refuses a signal with two
    producers.
    """
    modules: dict[str, OrganSimulator] = dict(regulated_renal_modules())
    for partition, built in (
        ("endocrine", endocrine_modules()),
        ("metabolic", metabolic_modules()),
    ):
        for name, module in built.items():
            if name in modules:
                raise ValueError(
                    f"the {partition} organ {name!r} collides with an organ "
                    "already in the union"
                )
            modules[name] = module
    return modules


def integrated_system() -> CouplingEngine:
    """The cardiovascular, renal, endocrine and metabolic organs in one engine.

    Assembling this is the claim: the engine refuses a pool with two
    producers, a signal with none, a unit mismatch across a boundary and a
    cycle in the signal graph, so a union that builds is a union whose
    interfaces agree. It does not assert that any endocrine hormone acts on
    the circulation; see this module's docstring for why not.
    """
    pools = {
        **_pools_of(cardiovascular_compartment()),
        **_pools_of(endocrine_compartment()),
        **metabolic_pools(),
    }
    return CouplingEngine(
        modules=integrated_modules(), blood=BloodCompartment(pools=pools)
    )


def _pools_of(compartment: BloodCompartment) -> dict[str, Pool]:
    return {
        name: Pool(name=name, value=value, unit=compartment.unit(name))
        for name, value in zip(
            compartment.pool_names(), compartment.initial_values(), strict=True
        )
    }
