"""Adipose tissue, as an organ of its own.

WP-09 names this the priority: adipose tissue should become an
independently modelled component rather than a registry absence. Before
this module, EVA's registry said of it -- "No adipose tissue as a
compartment. Fat's contribution appears only inside lumped peripheral
glucose uptake."

This organ carries the six states Sips 2015 adds to the meal model EVA
already reproduces: a three-stage insulin delay chain, a second slower
insulin state, the plasma non-esterified fatty-acid pool with its
insulin-dependent and insulin-independent clearance and its basal
lipolysis, and the delayed fatty-acid signal through which the pool acts on
the rest of the body. The equations are compiled from the pinned deposit by
`backend.simulation.standards.lipid_network`, never retyped, and they
reproduce it exactly -- bit-for-bit at four hundred points across a seven
hour postprandial window.

**The fatty-acid pool is a module state and not an EVA pool.** A pool is a
mass in a shared compartment that several organs draw on. The liver and the
periphery do read a fatty-acid quantity in this reference, but they read
`species_5`, the *delayed* signal, and not the pool itself; the pool is
read only by its own clearance terms. A delay is a signal, not a
compartment, so calling the pool shared would claim a coupling the
reference does not have.

**What this organ does not settle.** Sips 2015 is not Dalla Man 2007 plus
six equations. Ten of the twelve glucose rate rules are byte-identical and
the other two gain clamps, but at least twenty-two shared parameters were
refit, some by orders of magnitude -- `k_abs` from 0.057 to 16.75, `k_p3`
from 0.009 to 1.6e-11, `part` from 0.2 to 0. So this organ reproduces the
lipid half of Sips at Sips's own parameters, and EVA's glucose organs
reproduce Dalla Man at Dalla Man's. Running the two together gives a
structurally faithful coupling at a mixed parameterisation, which is why
`nefa_signal` on the liver and the periphery is opt-in and why the registry
records the mixture rather than presenting it as a reproduction of either
paper.
"""

from __future__ import annotations

from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.simulation.core.contracts import (
    Capability,
    OrganDerivatives,
    OrganSimulator,
)
from backend.simulation.core.evidence import EvidenceTier
from backend.simulation.standards import lipid_network

__all__ = [
    "ADIPOSE_CITATION",
    "NEFA_DELAYED_SIGNAL",
    "PLASMA_NEFA",
    "AdiposeTissue",
    "adipose_parameters",
]

#: The signal the liver and the periphery read in this reference.
NEFA_DELAYED_SIGNAL = "nefa_delayed_signal"

#: The fatty-acid pool itself, reported as an output rather than published.
PLASMA_NEFA = "plasma_nefa"

ADIPOSE_CITATION = (
    "Sips FLP, Nyman E, Adiels M, et al. Model-based quantification of the "
    "systemic interplay between glucose and fatty acids in the postprandial "
    "state. PLoS One 2015;10(9):e0135665. BioModels MODEL1806080001 "
    "(NON_CURATED), PMID 26356502."
)


def adipose_parameters() -> ParameterSet:
    """Sips's own parameter values, read from the pinned file.

    Every value comes from the deposit, so none is unsourced; the units are
    another matter. The deposit declares no unit for any parameter, and
    `ParameterSet` will not invent one, so each is recorded as
    dimensionless with that stated rather than guessed at. The quantities
    are minutes, milligrams per decilitre and micromoles per litre in the
    paper, and nothing here should be cited in physical units on this
    deposit's authority alone.
    """
    values = lipid_network.constants()
    return ParameterSet(
        values=values,
        units=dict.fromkeys(values, "dimensionless"),
        citation=ADIPOSE_CITATION,
        unsourced=[],
    )


class AdiposeTissue(OrganSimulator):
    """The fatty-acid pool, its clearance, and the insulin delays that set it.

    Requires the plasma insulin EVA already carries as a pool, in the same
    unit the deposit uses: the reference divides it by its own distribution
    volume to get a concentration, so nothing is converted here.
    """

    name = "adipose_tissue"

    def __init__(self) -> None:
        self._outputs: dict[str, float] = {
            PLASMA_NEFA: 0.0,
            NEFA_DELAYED_SIGNAL: 0.0,
        }

    # -- what this organ is ------------------------------------------------

    def evidence(self) -> EvidenceTier:
        """Reproduced, against a deposit nobody has certified.

        The six equations reproduce MODEL1806080001 exactly at four hundred
        points across seven hours, checked in
        `tests/organs/test_adipose.py`. That is reproduction of the
        deposit. The deposit is NON_CURATED and declares no units, so what
        is reproduced is the file.
        """
        return EvidenceTier.REPRODUCED

    def capabilities(self) -> frozenset[Capability]:
        return frozenset()

    # -- interface ---------------------------------------------------------

    def required_pools(self) -> frozenset[str]:
        return frozenset({"plasma_insulin"})

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def required_signals(self) -> frozenset[str]:
        return frozenset()

    def required_signal_units(self) -> Mapping[str, str]:
        return {}

    def provided_signals(self) -> frozenset[str]:
        return frozenset({NEFA_DELAYED_SIGNAL})

    def signal_units(self) -> Mapping[str, str]:
        return {NEFA_DELAYED_SIGNAL: "dimensionless"}

    def initial_state(self) -> OrganState:
        start = lipid_network.initial_state()
        return OrganState(
            variables=dict(start),
            units=dict.fromkeys(start, "dimensionless"),
        )

    def get_outputs(self) -> Mapping[str, float]:
        return dict(self._outputs)

    def validate(self) -> None:
        """Refuse a state that is not the reference's six."""
        expected = set(lipid_network.LIPID_STATES)
        found = set(self.initial_state().variables)
        if found != expected:
            raise ValueError(
                f"{self.name}: states {sorted(found)} are not the "
                f"reference's {sorted(expected)}"
            )

    # -- the equations -----------------------------------------------------

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        plasma_insulin = inputs["plasma_insulin"]
        rates = lipid_network.derivatives(dict(state.variables), t, plasma_insulin)
        self._outputs = {
            PLASMA_NEFA: float(state.variables["species_4"]),
            NEFA_DELAYED_SIGNAL: float(state.variables["species_5"]),
        }
        return OrganDerivatives(
            derivatives=rates,
            fluxes={},
            signals={NEFA_DELAYED_SIGNAL: float(state.variables["species_5"])},
        )
