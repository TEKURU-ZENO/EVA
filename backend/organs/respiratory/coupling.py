"""Where the respiratory and cardiovascular systems meet.

WP-05 requires the two to communicate through pulmonary blood flow and
oxygen/carbon dioxide transport. Both ends already existed before this file:

- The cardiovascular `PulmonaryMicrovessels` publishes
  `pulmonary_capillary_flow` in mL/s. `PulmonaryGasExchange` needs exactly
  that quantity, in m3/s.
- The cardiovascular `TissueMetabolism` computes arterial oxygen content as
  `He * C_H * SpO_2 / 1000` with the saturation **pinned at a constant
  0.98**. The respiratory system computes the same quantity from alveolar
  gas and the Spencer curves.

So the coupling replaces a constant with a measurement, in both directions.

**Why a subclass rather than an edit.** `TissueMetabolism` as it stands is
what reproduces `MODEL2202160001` pointwise -- the cardiovascular
equivalence rests on that constant being exactly 0.98, because the reference
has it as a constant. Editing it in place would trade a verified
reproduction for an unverified coupling. `OxygenCoupledTissueMetabolism`
requires the saturation instead of assuming it, and the uncoupled class is
untouched, so the reproduction claim and the coupled physiology can both be
true at once and a reader can see which is which.
"""

from __future__ import annotations

from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState
from backend.organs.cardiovascular.functions import bounded_min, positive_gate
from backend.organs.cardiovascular.metabolism import (
    ARTERIAL_OXYGEN_CONTENT,
    OXYGEN_DELIVERY,
    TissueMetabolism,
)
from backend.organs.cardiovascular.signals import (
    PULMONARY_CAPILLARY_FLOW,
    SYSTEMIC_CAPILLARY_FLOW,
)
from backend.organs.respiratory.signals import (
    ARTERIAL_OXYGEN_SATURATION,
    PULMONARY_BLOOD_FLOW,
)
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.core.evidence import EvidenceTier

__all__ = [
    "CUBIC_METRES_PER_MILLILITRE",
    "OxygenCoupledTissueMetabolism",
    "PulmonaryFlowBridge",
]

#: 1 mL = 1e-6 m3. The cardiovascular reference works in millilitres and
#: millimetres of mercury; the respiratory one in cubic metres and pascals.
#: Declared rather than inlined because an unconverted flow would be wrong by
#: a million and still look plausible in a trajectory.
CUBIC_METRES_PER_MILLILITRE = 1e-6


class PulmonaryFlowBridge(OrganSimulator):
    """Carries the cardiovascular pulmonary flow into respiratory units.

    A unit conversion with a declaration around it. EVA's contract makes
    units part of a signal, so the conversion cannot be done silently at the
    point of use: a module that reads `pulmonary_capillary_flow` reads mL/s,
    and one that reads `pulmonary_blood_flow` reads m3/s. This is the only
    place the two meet.
    """

    name = "pulmonary_flow_bridge"

    def evidence(self) -> EvidenceTier:
        """A unit conversion carries no evidence of its own."""
        return EvidenceTier.REPRODUCED

    def initial_state(self) -> OrganState:
        return OrganState(variables={}, units={})

    def get_outputs(self) -> Mapping[str, float]:
        return {}

    def validate(self) -> None:
        return None

    def required_pools(self) -> frozenset[str]:
        return frozenset()

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def required_signals(self) -> frozenset[str]:
        return frozenset({PULMONARY_CAPILLARY_FLOW})

    def required_signal_units(self) -> Mapping[str, str]:
        return {PULMONARY_CAPILLARY_FLOW: "mL/s"}

    def provided_signals(self) -> frozenset[str]:
        return frozenset({PULMONARY_BLOOD_FLOW})

    def signal_units(self) -> Mapping[str, str]:
        return {PULMONARY_BLOOD_FLOW: "m3/s"}

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        return OrganDerivatives(
            derivatives={},
            signals={
                PULMONARY_BLOOD_FLOW: signals[PULMONARY_CAPILLARY_FLOW]
                * CUBIC_METRES_PER_MILLILITRE
            },
        )


class OxygenCoupledTissueMetabolism(TissueMetabolism):
    """Tissue metabolism whose arterial oxygen content is measured, not assumed.

    Identical to `TissueMetabolism` except in where the saturation comes
    from: the parameter `SpO_2`, fixed at 0.98, is replaced by the
    respiratory system's `arterial_oxygen_saturation`. Everything else --
    haemoglobin concentration, Hufner's constant, the consumption and debt
    dynamics -- is unchanged, so a difference between the two is a difference
    in the saturation and nothing else.
    """

    name = "tissue_metabolism"

    def required_signals(self) -> frozenset[str]:
        return super().required_signals() | {ARTERIAL_OXYGEN_SATURATION}

    def required_signal_units(self) -> Mapping[str, str]:
        return {
            **super().required_signal_units(),
            ARTERIAL_OXYGEN_SATURATION: "dimensionless",
        }

    def provided_signals(self) -> frozenset[str]:
        """Still publishes the content, now computed from a real saturation."""
        return super().provided_signals()

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        saturation = signals[ARTERIAL_OXYGEN_SATURATION]
        content = p.require("He") * p.require("C_H") * saturation / 1000.0
        delivery = signals[SYSTEMIC_CAPILLARY_FLOW] * bounded_min(
            content - inputs["oxygen_consumption"], 1.0
        )
        requirement = p.require("RO_2")

        return OrganDerivatives(
            derivatives={},
            fluxes={
                "oxygen_consumption": p.require("A_1") * (delivery - requirement),
                "oxygen_debt": positive_gate(
                    inputs["oxygen_debt"], p.require("A_2") * (requirement - delivery)
                ),
            },
            signals={
                OXYGEN_DELIVERY: delivery,
                ARTERIAL_OXYGEN_CONTENT: content,
            },
        )
