"""Distal sodium handling and urine flow.

What is left of the nephron once the glomerulus has filtered: the distal
tubule and collecting duct subtract their reabsorption from the macula densa
load, and the difference leaves as urine.

**Almost all of it is frozen in this encoding.** `Fi_dt_sodreab`,
`Fi_cd_sodreab` and `Fi_t_wreab` are declared variables in the reference and
given no rule, so distal reabsorption, collecting-duct reabsorption and
tubular water reabsorption are three constants. In the paper each is a
function of the load and of aldosterone, ADH and the natriuretic peptide --
which is why `Aldosterone` has no equations either, and why
`HormonalSystem`'s ADH is frozen. The whole distal regulatory layer is
missing from this file.

That is recorded rather than repaired. Writing the paper's equations in here
would make EVA's renal module something the pinned reference cannot check,
which is the one thing this project does not do: every equation in it is
either traceable to the committed encoding or marked as not being so. The
work of closing that gap against the paper is its own package, and it needs
the paper's own equations and an independent reading of them, not a plausible
guess made while transcribing.

**Provenance.** Transcribed from the committed
`models/published/cardiovascular/MODEL2202160001_flat.xml`:

    rate rule  Sodium__M_sod        -> TubularSodium
    assignment Sodium__Fi_dt_sod    -> TubularSodium
    assignment Sodium__Fi_u_sod     -> TubularSodium
    assignment Diuresis__Fi_u       -> Diuresis
"""

from __future__ import annotations

from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.organs.cardiovascular import CITATION
from backend.organs.cardiovascular.signals import (
    DISTAL_SODIUM_DELIVERY,
    GLOMERULAR_FILTRATION_RATE,
    MACULA_DENSA_SODIUM_FLOW,
    URINE_FLOW,
)
from backend.organs.cardiovascular.systemic import _Reproduced
from backend.simulation.core.contracts import OrganDerivatives

__all__ = [
    "DIURESIS_PARAMETERS",
    "TUBULAR_SODIUM_PARAMETERS",
    "Diuresis",
    "TubularSodium",
]

URINARY_SODIUM_EXCRETION = "urinary_sodium_excretion"

TUBULAR_SODIUM_PARAMETERS = ParameterSet(
    values={
        "Fi_sodin": 0.0565,
        "Fi_dt_sodreab": 0.9835765041870822,
        "Fi_cd_sodreab": 0.8911279910935158,
        "time_scale": 60.0,
    },
    units={
        "Fi_sodin": "mEq/min",
        "Fi_dt_sodreab": "mEq/min",
        "Fi_cd_sodreab": "mEq/min",
        "time_scale": "s/min",
    },
    citation=CITATION,
)

DIURESIS_PARAMETERS = ParameterSet(
    values={"Fi_t_wreab": 0.10876810198579046},
    units={"Fi_t_wreab": "L/min"},
    citation=CITATION,
)


class TubularSodium(_Reproduced):
    """Distal and collecting-duct sodium handling, and the body sodium balance."""

    name = "tubular_sodium"

    def required_pools(self) -> frozenset[str]:
        return frozenset()

    def contributed_pools(self) -> frozenset[str]:
        return frozenset({"body_sodium"})

    def required_signals(self) -> frozenset[str]:
        return frozenset({MACULA_DENSA_SODIUM_FLOW})

    def required_signal_units(self) -> Mapping[str, str]:
        return {MACULA_DENSA_SODIUM_FLOW: "mEq/min"}

    def provided_signals(self) -> frozenset[str]:
        return frozenset({DISTAL_SODIUM_DELIVERY, URINARY_SODIUM_EXCRETION})

    def signal_units(self) -> Mapping[str, str]:
        return {
            DISTAL_SODIUM_DELIVERY: "mEq/min",
            URINARY_SODIUM_EXCRETION: "mEq/min",
        }

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        distal = signals[MACULA_DENSA_SODIUM_FLOW] - p.require("Fi_dt_sodreab")
        excreted = distal - p.require("Fi_cd_sodreab")
        return OrganDerivatives(
            derivatives={},
            fluxes={
                "body_sodium": (p.require("Fi_sodin") - excreted)
                / p.require("time_scale")
            },
            signals={
                DISTAL_SODIUM_DELIVERY: distal,
                URINARY_SODIUM_EXCRETION: excreted,
            },
        )


class Diuresis(_Reproduced):
    """Urine flow: filtration less tubular water reabsorption."""

    name = "diuresis"

    def required_pools(self) -> frozenset[str]:
        return frozenset()

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def required_signals(self) -> frozenset[str]:
        return frozenset({GLOMERULAR_FILTRATION_RATE})

    def required_signal_units(self) -> Mapping[str, str]:
        return {GLOMERULAR_FILTRATION_RATE: "L/min"}

    def provided_signals(self) -> frozenset[str]:
        return frozenset({URINE_FLOW})

    def signal_units(self) -> Mapping[str, str]:
        return {URINE_FLOW: "L/min"}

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
                URINE_FLOW: signals[GLOMERULAR_FILTRATION_RATE]
                - self.parameters.require("Fi_t_wreab")
            },
        )
