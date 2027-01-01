"""Calcium and phosphate homeostasis, partitioned by the deposit's own anatomy.

Peterson and Riggs 2010 is a reaction network, not a handful of rate rules,
and it already knows where each of its 31 species lives: every one is
declared in one of seven named compartments -- gut, vasculature, bone, the
parathyroid gland, kidney, a generic intracellular space and the osteoblast
interior. Those compartments are the partition. This module does not invent
one.

Eight organs result. Six own the reactions whose species all sit in one
compartment; two more own reactions that cross a boundary, which is what
transport is: the gut absorbs calcium and phosphate into the blood, bone
exchanges calcium with it, and an intracellular pool exchanges phosphate.
The eighth is the teriparatide dose, kept apart from the physiology because
it is an intervention rather than a mechanism.

**The formulas are not retyped.** 141 assignment rules and 58 kinetic laws
are read from the committed file by `calcium_network`, which checks itself
against roadrunner to the last bit. Each organ here names the reactions it
owns and evaluates only those, resolving only the assignment rules they
reach -- the parathyroid gland needs 12 of the 141, bone 66 -- so a
module's declared interface is what it actually reads.

**Pool names.** The deposit declares no name for any species, only symbols.
Where a reaction name settles what a symbol means -- `Ca_absorption` for
`P`, `PO4_absorption` for `ECCPhos`, `alpha_hydroxylase_production` for `A`
-- the pool gets a readable name. Everything else keeps the deposit's own
symbol behind a `calcium_` prefix, because inventing a meaning for `SC` or
`ROB1` would put a guess where the evidence is silent. The readable ones are
also the coupling surface: plasma calcium and phosphate are what the renal
and cardiovascular simulators meet.

**What this reproduces.** The deposit's own experiment: three 20 microgram
subcutaneous teriparatide doses, at hours 12, 36 and 60, on an otherwise
resting system. Parathyroid hormone peaks about 21 minutes after each dose.
It is not a homeostatic baseline, and `endocrine_reference`'s caveats for
this axis say so.

**Provenance.** Transcribed by reference, not by hand, from the committed
`models/published/endocrine/calcium/BIOMD0000000613.xml`.
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import ClassVar

import numpy as np

from backend.digital_human.state.schema import OrganState, ParameterSet, Pool
from backend.organs.endocrine.partition import (
    TIME_SCALE,
    EndocrinePartition,
    hourly_parameters,
)
from backend.simulation.core.capability import Capability
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.core.events import EventEffect, StateEvent
from backend.simulation.coupling.blood import BloodCompartment
from backend.simulation.coupling.engine import CouplingEngine
from backend.simulation.standards import calcium_network as network
from backend.simulation.standards import endocrine_reference

__all__ = [
    "DOSE_PARAMETERS",
    "OWNED_REACTIONS",
    "POOL_NAMES",
    "BoneRemodelling",
    "CalciumGut",
    "CalciumVasculature",
    "IntracellularPhosphate",
    "OsteoblastSignalling",
    "ParathyroidGland",
    "RenalCalcitriol",
    "TeriparatideDose",
    "calcium_compartment",
    "calcium_modules",
    "calcium_system",
    "initial_derivatives",
    "initial_species_by_symbol",
    "run_calcium_axis",
]

AXIS = "calcium"
CITATION = endocrine_reference.axis(AXIS).citation

#: The deposit's symbol against EVA's pool name. Readable where a reaction
#: name settles the meaning; the symbol behind a prefix where it does not.
POOL_NAMES: dict[str, str] = {
    "PTH": "plasma_parathyroid_hormone",
    "P": "plasma_calcium",
    "ECCPhos": "extracellular_phosphate",
    "B": "plasma_calcitriol",
    "OB": "osteoblasts",
    "OC": "osteoclasts",
    "HAp": "bone_hydroxyapatite",
    "TERISC": "subcutaneous_teriparatide",
    "A": "renal_alpha_hydroxylase",
    "T": "gut_calcium",
    "PhosGut": "gut_phosphate",
    "IntraPO": "intracellular_phosphate",
    **{
        symbol: f"calcium_{symbol}"
        for symbol in (
            "S",
            "PTmax",
            "SC",
            "R",
            "ROB1",
            "L",
            "RNK",
            "O",
            "Q",
            "Qbone",
            "RX2",
            "CREB",
            "BCL2",
            "TGFB",
            "TGFBact",
            "OBfast",
            "OBslow",
            "M",
            "N",
        )
    },
}

#: The reverse, for turning EVA's pools back into the deposit's scope.
SYMBOLS: dict[str, str] = {pool: symbol for symbol, pool in POOL_NAMES.items()}

#: The drug's arrival and absorption, kept out of the physiology.
_DOSE_REACTIONS = ("PTH_administration",)
_GUT_TRANSPORT = ("Ca_absorption", "PO4_absorption")
_BONE_TRANSPORT = ("Ca_flux_from_Bone", "Ca_flux_to_Bone")
_INTRACELLULAR_TRANSPORT = (
    "PO4_flux_from_intracellular",
    "PO4_flux_to_intracellular",
)


def _compartment_reactions(
    compartment: str, *, without: tuple[str, ...] = ()
) -> tuple[str, ...]:
    return tuple(
        reaction.identifier
        for reaction in network.reactions(compartment)
        if reaction.identifier not in without
    )


#: Which organ owns which reactions. Every one of the 58 appears exactly
#: once, which `tests/organs/test_calcium_axis.py` holds as an assertion:
#: a reaction owned twice double-counts a flux and one owned by nobody
#: silently vanishes from the balance.
OWNED_REACTIONS: dict[str, tuple[str, ...]] = {
    "parathyroid_gland": _compartment_reactions("PTH_Gland"),
    "calcium_vasculature": _compartment_reactions(
        "Vasculature", without=_DOSE_REACTIONS
    ),
    "calcium_gut": _compartment_reactions("Gut") + _GUT_TRANSPORT,
    "bone_remodelling": _compartment_reactions("Bone") + _BONE_TRANSPORT,
    "osteoblast_signalling": _compartment_reactions("Osteoblast_Intracellular"),
    "renal_calcitriol": _compartment_reactions("Kidney"),
    "intracellular_phosphate": _INTRACELLULAR_TRANSPORT,
    "teriparatide_dose": _DOSE_REACTIONS,
}

DOSE_PARAMETERS = hourly_parameters(AXIS, {})


class _CalciumOrgan(EndocrinePartition):
    """An organ owning a named set of the deposit's reactions.

    Everything below is derived from those names: which pools it reads, which
    it changes, and what its fluxes are. No organ restates a formula.
    """

    axis = AXIS
    #: The reactions this organ is responsible for.
    owns: ClassVar[tuple[str, ...]] = ()

    @classmethod
    def _laws(cls) -> tuple[str, ...]:
        return tuple(network.reaction(name).law for name in cls.owns)

    @classmethod
    def _reads(cls) -> frozenset[str]:
        """Every species its laws reach, following the assignment rules."""
        found: set[str] = set()
        for law in cls._laws():
            found |= network.species_read_by(law)
        return frozenset(found)

    @classmethod
    def _writes(cls) -> frozenset[str]:
        found: set[str] = set()
        for name in cls.owns:
            found |= network.reaction(name).touches
        return frozenset(found)

    def required_pools(self) -> frozenset[str]:
        return frozenset(
            POOL_NAMES[symbol] for symbol in self._reads() | self._writes()
        )

    def contributed_pools(self) -> frozenset[str]:
        return frozenset(POOL_NAMES[symbol] for symbol in self._writes())

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        species = {
            SYMBOLS[pool]: value for pool, value in inputs.items() if pool in SYMBOLS
        }
        rates = network.rates_of(self.owns, t / TIME_SCALE, species)
        scale = self.parameters.require("time_scale")

        fluxes: dict[str, float] = {
            POOL_NAMES[symbol]: 0.0 for symbol in self._writes()
        }
        for name in self.owns:
            reaction = network.reaction(name)
            rate = rates[name]
            for symbol, stoichiometry in reaction.reactants:
                fluxes[POOL_NAMES[symbol]] -= stoichiometry * rate / scale
            for symbol, stoichiometry in reaction.products:
                fluxes[POOL_NAMES[symbol]] += stoichiometry * rate / scale
        return OrganDerivatives(derivatives={}, fluxes=fluxes)


class ParathyroidGland(_CalciumOrgan):
    """The gland: a releasable hormone pool and the capacity that holds it.

    Its secretion is calcium-sensing -- the law `(1 - S) * T76` names neither
    calcium nor calcitriol, and reaches both through the assignment rules,
    which is why a module's read set is computed and not eyeballed.
    """

    name = "parathyroid_gland"
    owns = OWNED_REACTIONS["parathyroid_gland"]


class CalciumVasculature(_CalciumOrgan):
    """The blood: hormone, calcium and phosphate in circulation.

    Endogenous parathyroid hormone only. The injected drug's arrival is
    `TeriparatideDose`, so that a run without the intervention is a change of
    modules rather than a change of parameters.
    """

    name = "calcium_vasculature"
    owns = OWNED_REACTIONS["calcium_vasculature"]


class CalciumGut(_CalciumOrgan):
    """Intake and intestinal absorption of calcium and phosphate.

    Two of its reactions cross into the blood, and absorption is calcitriol
    driven: `Intestinal_calcium_in` reads the plasma hormone.
    """

    name = "calcium_gut"
    owns = OWNED_REACTIONS["calcium_gut"]


class BoneRemodelling(_CalciumOrgan):
    """Bone: osteoblasts, osteoclasts, the RANK ligand system, and mineral.

    Twenty-five reactions in the compartment and two that exchange calcium
    with the blood. This is the largest organ in EVA, and it is where
    intermittent parathyroid hormone does its work.
    """

    name = "bone_remodelling"
    owns = OWNED_REACTIONS["bone_remodelling"]


class OsteoblastSignalling(_CalciumOrgan):
    """Inside the osteoblast: the transcription factors that set its fate."""

    name = "osteoblast_signalling"
    owns = OWNED_REACTIONS["osteoblast_signalling"]


class RenalCalcitriol(_CalciumOrgan):
    """The kidney's 1-alpha-hydroxylase, driven by hormone and phosphate.

    One species and two reactions, and the step that makes the active
    vitamin D the gut needs to absorb calcium at all.
    """

    name = "renal_calcitriol"
    owns = OWNED_REACTIONS["renal_calcitriol"]


class IntracellularPhosphate(_CalciumOrgan):
    """The intracellular phosphate pool the blood exchanges with."""

    name = "intracellular_phosphate"
    owns = OWNED_REACTIONS["intracellular_phosphate"]


class TeriparatideDose(_CalciumOrgan):
    """Three 20 microgram subcutaneous doses, and their absorption.

    The deposit carries this as an SBML event with a counter; here it is
    three declared events, one per dose, each setting the subcutaneous depot
    to the amount the deposit's own assignment computes -- 20 micrograms over
    PTH(1-34)'s 4117.8 g/mol. The continuous half, absorption from the depot
    into plasma hormone, is this module's one reaction.

    Separate from the vasculature on purpose: an intervention that can be
    left out of an assembly is an intervention a study can control for.
    """

    name = "teriparatide_dose"
    owns = OWNED_REACTIONS["teriparatide_dose"]

    def capabilities(self) -> frozenset[Capability]:
        return frozenset({Capability.STATE_EVENTS})

    def events(self) -> tuple[StateEvent, ...]:
        return tuple(
            StateEvent(
                name=f"teriparatide_dose_{index + 1}",
                trigger=self._at(dose.at_hours),
                note=(
                    f"{dose.micrograms:g} micrograms subcutaneously at hour "
                    f"{dose.at_hours:g}, the deposit's own schedule"
                ),
                direction=1.0,
                terminal=True,
                reproduces="Event",
            )
            for index, dose in enumerate(network.doses())
        )

    @staticmethod
    def _at(hours: float):  # type: ignore[no-untyped-def]
        """A trigger that rises through zero at one dosing time."""

        def trigger(
            t: float,
            pools: Mapping[str, float],
            state: OrganState,
            signals: Mapping[str, float],
        ) -> float:
            return t - hours * TIME_SCALE

        return trigger

    def apply_event(
        self,
        name: str,
        t: float,
        pools: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> EventEffect:
        index = int(name.rsplit("_", 1)[-1]) - 1
        dose = network.doses()[index]
        # Absolute, as the deposit's event assignment is: the depot is set to
        # the dose, not topped up by it.
        return EventEffect(
            pools={POOL_NAMES["TERISC"]: dose.subcutaneous},
        )

    def breakpoints(self) -> tuple[float, ...]:
        """The dosing times, so a solver cannot step past a root it must find."""
        return tuple(dose.at_hours * TIME_SCALE for dose in network.doses())


_ORGANS: tuple[type[_CalciumOrgan], ...] = (
    ParathyroidGland,
    CalciumVasculature,
    CalciumGut,
    BoneRemodelling,
    OsteoblastSignalling,
    RenalCalcitriol,
    IntracellularPhosphate,
    TeriparatideDose,
)


def calcium_modules() -> dict[str, OrganSimulator]:
    """The eight organs, initialised and validated, keyed by name."""
    modules: dict[str, OrganSimulator] = {}
    for organ in _ORGANS:
        module = organ()
        parameters: ParameterSet = hourly_parameters(AXIS, {})
        module.initialize(parameters, module.initial_state())
        module.validate()
        modules[module.name] = module
    return modules


def calcium_compartment(values: dict[str, float] | None = None) -> BloodCompartment:
    """All 31 pools, at the values the deposit's initial assignments give."""
    values = values or {}
    unknown = sorted(set(values) - set(SYMBOLS))
    if unknown:
        raise KeyError(
            f"not pools of the calcium axis: {unknown}. Available: {sorted(SYMBOLS)}"
        )
    initial = network.initial_species()
    return BloodCompartment(
        pools={
            POOL_NAMES[symbol]: Pool(
                name=POOL_NAMES[symbol],
                value=values.get(POOL_NAMES[symbol], value),
                # The deposit declares mole-per-litre substance units and
                # litre volumes; the published figures read in pmol/L for the
                # hormone and mg/dL for calcium, and no per-species unit is
                # declared, so none is asserted here.
                unit="deposit units",
            )
            for symbol, value in initial.items()
        }
    )


def initial_species_by_symbol() -> dict[str, float]:
    """The deposit's initial species values, keyed by its own symbols."""
    return network.initial_species()


def calcium_system(pools: dict[str, float] | None = None) -> CouplingEngine:
    """The assembled axis, at the deposit's initial state unless overridden."""
    return CouplingEngine(modules=calcium_modules(), blood=calcium_compartment(pools))


def initial_derivatives() -> dict[str, float]:
    """The partition's derivatives at the deposit's initial state, per hour.

    Keyed by the deposit's symbols, so the comparison in the tests is against
    the network's own numbers -- and through them roadrunner's.
    """
    engine = calcium_system()
    rates = engine.assemble_rhs()(0.0, engine.initial_vector())
    per_hour = {
        name: float(value) * TIME_SCALE
        for name, value in zip(engine.variable_names(), rates, strict=True)
    }
    return {symbol: per_hour[pool] for symbol, pool in POOL_NAMES.items()}


def run_calcium_axis(*, t_end: float, samples: int) -> dict[str, np.ndarray]:
    """Integrate the assembled axis and report it under the deposit's symbols."""
    engine = calcium_system()
    trajectory = engine.run((0.0, t_end), np.linspace(0.0, t_end, samples))
    rows = {name: trajectory.y[index] for index, name in enumerate(trajectory.names)}
    trace: dict[str, np.ndarray] = {"time": trajectory.time / TIME_SCALE}
    trace.update({symbol: rows[pool] for symbol, pool in POOL_NAMES.items()})
    return trace
