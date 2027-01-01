"""Neurohumoral and nervous control of the circulation.

The baroreflex, the stress and oxygen drives, and the one nervous-system rule
the encoding carries. Together they set `H`, the heart drive, which six
modules read: it scales both ventricles' contractility, both arterial
elastances, both unstressed volumes, both venous elastances and both
microvascular conductances.

**What this encoding freezes.** `Nervous_system` declares `RSNA`,
`alpha_map` and `alpha_rap` as variables and gives them no rule. Renal
sympathetic nerve activity is therefore a constant 1.217923202807005 here,
and the two baroreceptor gains it would be computed from are constants that
nothing uses. In the paper these are dynamic. The frozen value is published
as a signal anyway, rather than copied into the glomerulus as a parameter,
so that there is exactly one place in EVA that says what renal sympathetic
activity is -- and one place that says it is frozen.
`research/literature/cardiovascular_frozen_variables.csv`, generated from
the file by `scripts/build_traceability.py`, lists every such case.

**Provenance.** Transcribed from the committed
`models/published/cardiovascular/MODEL2202160001_flat.xml`:

    rate rule  Neurohumoral_control__H              -> NeurohumoralControl
    assignment Neurohumoral_control__nSum           -> NeurohumoralControl
    assignment Neurohumoral_control__nB             -> NeurohumoralControl
    assignment Neurohumoral_control__nV             -> NeurohumoralControl
    assignment Neurohumoral_control__nD             -> NeurohumoralControl
    assignment Neurohumoral_control__nS             -> NeurohumoralControl
    assignment Neurohumoral_control__nH             -> NeurohumoralControl
    assignment Neurohumoral_control__psi_AT1_Baro   -> NeurohumoralControl
    assignment Neurohumoral_control__psi_AT1_Stress -> NeurohumoralControl
    assignment Nervous_system__P_ra                 -> NervousSystem
"""

from __future__ import annotations

import math
from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.organs.cardiovascular import CITATION
from backend.organs.cardiovascular.functions import bounded_min, r_minus, r_plus
from backend.organs.cardiovascular.signals import (
    CARDIAC_OUTPUT,
    RIGHT_ATRIAL_PRESSURE,
    SYSTEMIC_ARTERIAL_PRESSURE,
    VENTRICULAR_CONTRACTILITY_DRIVE,
)
from backend.organs.cardiovascular.systemic import _Reproduced
from backend.simulation.core.contracts import OrganDerivatives

__all__ = [
    "NERVOUS_SYSTEM_PARAMETERS",
    "NEUROHUMORAL_PARAMETERS",
    "NervousSystem",
    "NeurohumoralControl",
]

BARORECEPTOR_DRIVE = "baroreceptor_drive"
OXYGEN_DEBT_DRIVE = "oxygen_debt_drive"
OXYGEN_CONSUMPTION_DRIVE = "oxygen_consumption_drive"
STRESS_DRIVE = "stress_drive"
TOTAL_CHRONOTROPIC_DRIVE = "total_chronotropic_drive"
AT1_BARORECEPTOR_GAIN = "at1_baroreceptor_gain"
AT1_STRESS_GAIN = "at1_stress_gain"
RENAL_SYMPATHETIC_ACTIVITY = "renal_sympathetic_activity"

NEUROHUMORAL_PARAMETERS = ParameterSet(
    values={
        "AT1_ANGII_norm": 16.63,
        "A_12": 0.19336,
        "Heart_Baro": 0.6,
        "Heart_Base": 0.1357,
        "Heart_Oxygen": 1.75,
        "Heart_Stress": 1.5,
        "Heart_VO2": 1.0,
        "sl_baro": 0.3457,
        "sl_stress": 0.1349,
        "st": 0.25,
    },
    units={
        "AT1_ANGII_norm": "fmol/mL",
        "A_12": "1/s",
        "Heart_Baro": "dimensionless",
        "Heart_Base": "dimensionless",
        "Heart_Oxygen": "dimensionless",
        "Heart_Stress": "dimensionless",
        "Heart_VO2": "dimensionless",
        "sl_baro": "dimensionless",
        "sl_stress": "dimensionless",
        "st": "dimensionless",
    },
    citation=CITATION,
)

NERVOUS_SYSTEM_PARAMETERS = ParameterSet(
    values={"N_rsna": 1.0, "RSNA": 1.217923202807005},
    units={"N_rsna": "dimensionless", "RSNA": "dimensionless"},
    citation=CITATION,
)


class NeurohumoralControl(_Reproduced):
    """The chronotropic drive, from four receptor inputs and a baseline."""

    name = "neurohumoral_control"

    def required_pools(self) -> frozenset[str]:
        return frozenset(
            {
                "heart_rate_drive",
                "oxygen_debt",
                "oxygen_consumption",
                "at1_bound_angiotensin_ii",
            }
        )

    def contributed_pools(self) -> frozenset[str]:
        """The heart drive, which this module alone sets the derivative of."""
        return frozenset({"heart_rate_drive"})

    def required_signals(self) -> frozenset[str]:
        return frozenset({SYSTEMIC_ARTERIAL_PRESSURE})

    def required_signal_units(self) -> Mapping[str, str]:
        return {SYSTEMIC_ARTERIAL_PRESSURE: "mmHg"}

    def provided_signals(self) -> frozenset[str]:
        return frozenset(
            {
                VENTRICULAR_CONTRACTILITY_DRIVE,
                BARORECEPTOR_DRIVE,
                OXYGEN_DEBT_DRIVE,
                OXYGEN_CONSUMPTION_DRIVE,
                STRESS_DRIVE,
                TOTAL_CHRONOTROPIC_DRIVE,
                AT1_BARORECEPTOR_GAIN,
                AT1_STRESS_GAIN,
            }
        )

    def signal_units(self) -> Mapping[str, str]:
        return dict.fromkeys(self.provided_signals(), "dimensionless")

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        drive = inputs["heart_rate_drive"]
        at1_ratio = inputs["at1_bound_angiotensin_ii"] / p.require("AT1_ANGII_norm")

        baro_gain = p.require("sl_baro") * at1_ratio + 1.0 - p.require("sl_baro")
        stress_gain = p.require("sl_stress") * at1_ratio + 1.0 - p.require("sl_stress")

        baroreceptor = bounded_min(
            r_minus(0.07, 30.0, signals[SYSTEMIC_ARTERIAL_PRESSURE], 50.0 * baro_gain),
            1.0,
        )
        consumption = bounded_min(
            r_minus(30.0, 30.0, inputs["oxygen_consumption"], 0.0), 1.0
        )
        debt = bounded_min(r_plus(0.1, 10.0, inputs["oxygen_debt"], 0.0), 1.0)
        stress = bounded_min(
            r_plus(10.0, 50.0, p.require("st") * stress_gain, 0.0), 1.0
        )

        total = (
            p.require("Heart_Baro") * baroreceptor
            + p.require("Heart_Stress") * stress
            + p.require("Heart_Oxygen") * debt
            + p.require("Heart_VO2") * consumption
            + p.require("Heart_Base")
        )
        # The contractility drive is clamped at zero from below by the
        # encoding itself, not by a solver guard: a negative heart drive is
        # not physical and the rule says so.
        contractility = (
            0.0
            if drive < 0.0
            else (1.0 - math.exp(-3.0 * drive)) / (1.0 + 100.0 * math.exp(-3.0 * drive))
        )

        return OrganDerivatives(
            derivatives={},
            fluxes={
                "heart_rate_drive": p.require("A_12")
                * (3.2 * bounded_min(r_plus(2.0, 18.0, total, 0.0), 1.0) - drive)
            },
            signals={
                VENTRICULAR_CONTRACTILITY_DRIVE: contractility,
                BARORECEPTOR_DRIVE: baroreceptor,
                OXYGEN_DEBT_DRIVE: debt,
                OXYGEN_CONSUMPTION_DRIVE: consumption,
                STRESS_DRIVE: stress,
                TOTAL_CHRONOTROPIC_DRIVE: total,
                AT1_BARORECEPTOR_GAIN: baro_gain,
                AT1_STRESS_GAIN: stress_gain,
            },
        )


class NervousSystem(_Reproduced):
    """Right atrial pressure from cardiac output, and the frozen renal drive."""

    name = "nervous_system"

    def required_pools(self) -> frozenset[str]:
        return frozenset()

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def required_signals(self) -> frozenset[str]:
        return frozenset({CARDIAC_OUTPUT})

    def required_signal_units(self) -> Mapping[str, str]:
        return {CARDIAC_OUTPUT: "L/min"}

    def provided_signals(self) -> frozenset[str]:
        return frozenset({RIGHT_ATRIAL_PRESSURE, RENAL_SYMPATHETIC_ACTIVITY})

    def signal_units(self) -> Mapping[str, str]:
        # `P_ra` is declared dimensionless in the encoding despite reading as
        # a pressure, and is used that way by the hormonal system. The
        # declaration follows the file, not the name.
        return {
            RIGHT_ATRIAL_PRESSURE: "dimensionless",
            RENAL_SYMPATHETIC_ACTIVITY: "dimensionless",
        }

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
                RIGHT_ATRIAL_PRESSURE: 0.2787
                * math.exp(0.2281 * signals[CARDIAC_OUTPUT]),
                # Frozen in this encoding; see the module docstring.
                RENAL_SYMPATHETIC_ACTIVITY: self.parameters.require("RSNA"),
            },
        )
