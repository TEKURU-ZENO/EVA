"""Tissue oxygen: what the circulation delivers, and the debt when it does not.

Two states and two rules. Oxygen consumption `VO_2` rises when delivery
exceeds the resting requirement and falls when it does not; the oxygen debt
`DO_2` is the mirror image, and it cannot go negative -- not because the
solver is told to keep it non-negative, but because the encoding's own `sgn`
function returns zero rather than a negative rate once the debt is already at
or below zero. That floor is in the equations, which is why this module
declares no `non_negative_state`: a guard there would be a second, redundant
floor that could disagree with the model's.

The debt and the consumption are pools because three other modules read them:
both microvascular beds widen with the debt, and the chronotropic drive reads
both.

`RO_2`, the resting oxygen requirement, is declared a variable in the encoding
and given no rule, so it is a constant 4.2 mL/s here. The right ventricle has
its own constant of the same value under the name `RO_20`; they are kept
separate because the reference keeps them separate.

**Provenance.** Transcribed from the committed
`models/published/cardiovascular/MODEL2202160001_flat.xml`:

    rate rule  Tissue_metabolism__VO_2 -> TissueMetabolism
    rate rule  Tissue_metabolism__DO_2 -> TissueMetabolism
    assignment Tissue_metabolism__gO_2 -> TissueMetabolism
    assignment Tissue_metabolism__AO_2 -> TissueMetabolism
"""

from __future__ import annotations

from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.organs.cardiovascular import CITATION
from backend.organs.cardiovascular.functions import bounded_min, positive_gate
from backend.organs.cardiovascular.signals import SYSTEMIC_CAPILLARY_FLOW
from backend.organs.cardiovascular.systemic import _Reproduced
from backend.simulation.core.contracts import OrganDerivatives

__all__ = ["TISSUE_METABOLISM_PARAMETERS", "TissueMetabolism"]

OXYGEN_DELIVERY = "oxygen_delivery"
ARTERIAL_OXYGEN_CONTENT = "arterial_oxygen_content"

TISSUE_METABOLISM_PARAMETERS = ParameterSet(
    values={
        "A_1": 0.0008,
        "A_2": 0.3752,
        "C_H": 1.34,
        "He": 143.0,
        "RO_2": 4.2,
        "SpO_2": 0.98,
    },
    units={
        "A_1": "1/mL",
        "A_2": "dimensionless",
        "C_H": "mL/g",
        "He": "g/L",
        "RO_2": "mL/s",
        "SpO_2": "dimensionless",
    },
    citation=CITATION,
)


class TissueMetabolism(_Reproduced):
    """Oxygen delivery, consumption and debt."""

    name = "tissue_metabolism"

    def required_pools(self) -> frozenset[str]:
        return frozenset({"oxygen_consumption", "oxygen_debt"})

    def contributed_pools(self) -> frozenset[str]:
        return frozenset({"oxygen_consumption", "oxygen_debt"})

    def required_signals(self) -> frozenset[str]:
        return frozenset({SYSTEMIC_CAPILLARY_FLOW})

    def required_signal_units(self) -> Mapping[str, str]:
        return {SYSTEMIC_CAPILLARY_FLOW: "mL/s"}

    def provided_signals(self) -> frozenset[str]:
        return frozenset({OXYGEN_DELIVERY, ARTERIAL_OXYGEN_CONTENT})

    def signal_units(self) -> Mapping[str, str]:
        return {OXYGEN_DELIVERY: "mL/s", ARTERIAL_OXYGEN_CONTENT: "dimensionless"}

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        content = p.require("He") * p.require("C_H") * p.require("SpO_2") / 1000.0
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
