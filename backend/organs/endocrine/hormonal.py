"""The hormonal system: the natriuretic peptide, and the ADH that is frozen.

One live rule and three constants. The atrial natriuretic peptide rises with
the right atrial pressure, which rises with cardiac output -- the one
cardiac-to-hormonal link this encoding keeps. ADH, plasma osmolality, glucose
and urea are declared variables with no rules, so they are constants, and
since ADH is what the water intake responds to, the thirst arm of the model is
open-loop: `Body_fluids__Fi_win` varies with a number that never varies.

It is published as a signal rather than copied into `BodyFluids` as a
parameter so that one module answers "what is the ADH concentration in EVA?",
and the answer includes "it does not change, and here is why".

**Provenance.** Transcribed from the committed
`models/published/cardiovascular/MODEL2202160001_flat.xml`:

    assignment Hormonal_system__C_anp -> HormonalSystem
    (`C_adh`, `osmolality`, `glucose`, `urea` are declared and never ruled)
"""

from __future__ import annotations

import math
from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.organs.body.fluids import ADH_CONCENTRATION
from backend.organs.cardiovascular import CITATION
from backend.organs.cardiovascular.signals import (
    NATRIURETIC_PEPTIDE,
    RIGHT_ATRIAL_PRESSURE,
)
from backend.organs.cardiovascular.systemic import _Reproduced
from backend.simulation.core.contracts import OrganDerivatives

__all__ = ["HORMONAL_SYSTEM_PARAMETERS", "HormonalSystem"]

PLASMA_OSMOLALITY = "plasma_osmolality"

HORMONAL_SYSTEM_PARAMETERS = ParameterSet(
    values={
        "C_adh": 3.2745976201969356,
        "C_anp_norm": 36.0,
        "glucose": 5.0,
        "osmolality": 285.237380957378,
        "urea": 5.0,
    },
    units={
        "C_adh": "pg/mL",
        "C_anp_norm": "ng/L",
        "glucose": "mmol/L",
        "osmolality": "mOsm/kg",
        "urea": "mmol/L",
    },
    citation=CITATION,
)


class HormonalSystem(_Reproduced):
    """Natriuretic peptide from atrial pressure; ADH and osmolality frozen."""

    name = "hormonal_system"

    def required_pools(self) -> frozenset[str]:
        return frozenset()

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def required_signals(self) -> frozenset[str]:
        return frozenset({RIGHT_ATRIAL_PRESSURE})

    def required_signal_units(self) -> Mapping[str, str]:
        return {RIGHT_ATRIAL_PRESSURE: "dimensionless"}

    def provided_signals(self) -> frozenset[str]:
        return frozenset({NATRIURETIC_PEPTIDE, ADH_CONCENTRATION, PLASMA_OSMOLALITY})

    def signal_units(self) -> Mapping[str, str]:
        return {
            NATRIURETIC_PEPTIDE: "ng/L",
            ADH_CONCENTRATION: "pg/mL",
            PLASMA_OSMOLALITY: "mOsm/kg",
        }

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        peptide = p.require("C_anp_norm") * (
            7.427 - 6.554 / (1.0 + math.exp(signals[RIGHT_ATRIAL_PRESSURE] - 3.762))
        )
        return OrganDerivatives(
            derivatives={},
            signals={
                NATRIURETIC_PEPTIDE: peptide,
                # Frozen; see the module docstring.
                ADH_CONCENTRATION: p.require("C_adh"),
                PLASMA_OSMOLALITY: p.require("osmolality"),
            },
        )
