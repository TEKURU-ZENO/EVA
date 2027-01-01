"""Body water and the sodium it dissolves.

Two modules over one shared pair of pools. `BodyFluids` keeps the water
balance -- intake against urine flow -- and publishes the blood volume and the
extracellular volume that follow from it. `SodiumDistribution` publishes the
plasma sodium concentration, which is the sodium pool over the water pool.

They are separate because the sodium *concentration* is read by the
glomerulus, which publishes the filtration rate, which the urine flow is
computed from, which the water balance needs. One module publishing both
would be that chain closed into a cycle -- and it is not a cycle, because the
concentration depends only on state. Splitting at the seam the dependencies
actually have is what lets the system assemble without pretending there is a
feedback loop to iterate.

**Time units.** The reference's time variable is seconds and these flows are
per minute, so every rate rule in the renal and endocrine half of the model
divides by a root-level `timeScale_*` parameter of 60. Each module carries its
own copy, named `time_scale`, exactly as the encoding does -- six parameters
with the same value rather than one shared constant.

**Provenance.** Transcribed from the committed
`models/published/cardiovascular/MODEL2202160001_flat.xml`:

    rate rule  Body_fluids__TBW    -> BodyFluids
    assignment Body_fluids__Fi_win -> BodyFluids
    assignment Body_fluids__V      -> BodyFluids
    assignment Body_fluids__V_ecf  -> BodyFluids
    assignment Sodium__C_sod       -> SodiumDistribution
"""

from __future__ import annotations

import math
from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.organs.cardiovascular import CITATION
from backend.organs.cardiovascular.signals import (
    EXTRACELLULAR_FLUID_VOLUME,
    PLASMA_SODIUM_CONCENTRATION,
    TOTAL_BLOOD_VOLUME,
    URINE_FLOW,
)
from backend.organs.cardiovascular.systemic import _Reproduced
from backend.simulation.core.contracts import OrganDerivatives

__all__ = [
    "BODY_FLUID_PARAMETERS",
    "SODIUM_DISTRIBUTION_PARAMETERS",
    "BodyFluids",
    "SodiumDistribution",
]

WATER_INTAKE = "water_intake"
ADH_CONCENTRATION = "adh_concentration"

BODY_FLUID_PARAMETERS = ParameterSet(
    values={
        "C_adh_norm": 4.7,
        "Fi_win_norm": 0.0019,
        "time_scale": 60.0,
    },
    units={
        "C_adh_norm": "pg/mL",
        "Fi_win_norm": "L/min",
        "time_scale": "s/min",
    },
    citation=CITATION,
)

SODIUM_DISTRIBUTION_PARAMETERS = ParameterSet(
    values={"glucose": 5.0},
    units={"glucose": "mmol/L"},
    citation=CITATION,
)


class BodyFluids(_Reproduced):
    """Total body water, and the blood volume that follows from it."""

    name = "body_fluids"

    def required_pools(self) -> frozenset[str]:
        return frozenset({"total_body_water"})

    def contributed_pools(self) -> frozenset[str]:
        return frozenset({"total_body_water"})

    def required_signals(self) -> frozenset[str]:
        return frozenset({URINE_FLOW, ADH_CONCENTRATION})

    def required_signal_units(self) -> Mapping[str, str]:
        return {URINE_FLOW: "L/min", ADH_CONCENTRATION: "pg/mL"}

    def provided_signals(self) -> frozenset[str]:
        return frozenset({TOTAL_BLOOD_VOLUME, EXTRACELLULAR_FLUID_VOLUME, WATER_INTAKE})

    def signal_units(self) -> Mapping[str, str]:
        return {
            TOTAL_BLOOD_VOLUME: "mL",
            EXTRACELLULAR_FLUID_VOLUME: "L",
            WATER_INTAKE: "L/min",
        }

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        water = inputs["total_body_water"]
        intake = p.require("Fi_win_norm") * (
            0.25
            + 1.5
            / (
                1.0
                + math.exp(
                    2.0 - 2.0 * signals[ADH_CONCENTRATION] / p.require("C_adh_norm")
                )
            )
        )
        return OrganDerivatives(
            derivatives={},
            fluxes={
                "total_body_water": (intake - signals[URINE_FLOW])
                / p.require("time_scale")
            },
            signals={
                WATER_INTAKE: intake,
                TOTAL_BLOOD_VOLUME: 111.5 * water + 650.0,
                EXTRACELLULAR_FLUID_VOLUME: 0.37 * water + 2.7,
            },
        )


class SodiumDistribution(_Reproduced):
    """Plasma sodium: the sodium pool over the water pool.

    The `- 0.29 * glucose` term is the encoding's own osmolar correction, with
    `glucose` a constant 5 mmol/L: this model has no glucose dynamics, so the
    one place EVA *does* have them -- the Dalla Man slice -- is not wired to
    it. Connecting the two is a work package, not a line of code, because the
    two references were fitted independently.
    """

    name = "sodium_distribution"

    def required_pools(self) -> frozenset[str]:
        return frozenset({"body_sodium", "total_body_water"})

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def provided_signals(self) -> frozenset[str]:
        return frozenset({PLASMA_SODIUM_CONCENTRATION})

    def signal_units(self) -> Mapping[str, str]:
        return {PLASMA_SODIUM_CONCENTRATION: "mEq/L"}

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        concentration = (
            1.03 * (inputs["body_sodium"] - 410.0) / inputs["total_body_water"]
            - 0.29 * self.parameters.require("glucose")
        ) + 78.44
        return OrganDerivatives(
            derivatives={}, signals={PLASMA_SODIUM_CONCENTRATION: concentration}
        )
