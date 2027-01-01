"""What every endocrine partition in EVA shares.

The three pinned axes -- hypothalamic-pituitary-adrenal, growth hormone and
calcium -- are partitioned the same way, and this is the part that does not
differ: the clock conversion, the evidence standing, and the empty
declarations a module overrides only where it has something to declare.

**Hours.** All three deposits state their time in hours, in their own unit
definitions, and EVA's clock is in seconds. Every rate in every endocrine
partition is therefore divided by `TIME_SCALE`. `validate` checks it,
because a wrong conversion rescales an axis and still integrates cleanly.

**Hormones are pools.** A hormone in blood is a mass in a shared
compartment, which is what EVA's pools are for, and every endocrine axis is
a feedback loop, which the signal graph may not contain. Publishing a
hormone as a signal would make the loop a cycle in a graph that must be
acyclic, and the engine would refuse the system. Signals carry the things
that are not hormones in transit: a stress schedule, a drug exposure, a
receptor density read by one consumer.
"""

from __future__ import annotations

from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.simulation.core.contracts import OrganSimulator
from backend.simulation.core.evidence import EvidenceTier
from backend.simulation.standards import endocrine_reference

__all__ = ["DIMENSIONLESS", "TIME_SCALE", "EndocrinePartition", "hourly_parameters"]

#: Seconds per hour: the conversion from every pinned deposit's time to EVA's.
TIME_SCALE = 3600.0

DIMENSIONLESS = "dimensionless"


def hourly_parameters(
    axis: str,
    values: Mapping[str, float],
    units: Mapping[str, str] | None = None,
) -> ParameterSet:
    """A parameter set carrying its axis's citation and the hour conversion.

    `units` names the unit of any parameter that has one; anything left out
    is dimensionless, which is what the deposits mostly declare.
    """
    units = units or {}
    return ParameterSet(
        values={**values, "time_scale": TIME_SCALE},
        units={
            **{name: units.get(name, DIMENSIONLESS) for name in values},
            "time_scale": "s/h",
        },
        citation=endocrine_reference.axis(axis).citation,
    )


class EndocrinePartition(OrganSimulator):
    """A module partitioned out of one pinned endocrine reference.

    Subclasses set `axis` to the reference's key and override only what they
    declare. The defaults here are "nothing": no pools, no signals, no state,
    no outputs.
    """

    #: The `endocrine_reference` axis this module was transcribed from.
    axis: str = ""

    def evidence(self) -> EvidenceTier:
        """Reproduced -- of the encoding, which is not the same as the paper.

        Two of the three axes sit in BioModels' non-curated branch, so nobody
        has certified that those deposits reproduce their publications. What
        a partition is checked against is the deposit: its derivatives at its
        own initial state, and its trajectory. `EvidenceTier` has no rung for
        "reproduces an unchecked encoding", and inventing one to flatter this
        result would change the registry to suit a work package. The axis's
        `curation_status` is where a reader finds the bound, and
        `is_curated` is how a test reads it.
        """
        return EvidenceTier.REPRODUCED

    def initial_state(self) -> OrganState:
        """No state of its own: the hormones are pools."""
        return OrganState(variables={}, units={})

    def required_pools(self) -> frozenset[str]:
        return frozenset()

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def provided_signals(self) -> frozenset[str]:
        return frozenset()

    def get_outputs(self) -> Mapping[str, float]:
        return {}

    def validate(self) -> None:
        """The clock conversion must be the one the deposit's unit implies.

        A real check rather than a stub: every rate in these modules is
        divided by `time_scale`, so a wrong value would rescale the whole
        axis and still integrate cleanly.
        """
        scale = self.parameters.require("time_scale")
        if scale != TIME_SCALE:
            raise ValueError(
                f"{self.name}: time_scale is {scale}, but the reference states "
                f"its time in hours, so it must be {TIME_SCALE} s/h"
            )
