"""Glomerular filtration, and the juxtaglomerular apparatus that regulates it.

The densest module in the decomposition: twenty-four of the reference's
assignment rules and three of its rate rules. It is one module because the
rules are one mechanism -- afferent and efferent arteriolar resistance set the
glomerular capillary pressure, the capillary pressure sets the filtration
rate, and the filtration rate feeds back through tubuloglomerular feedback
(`sigma_tgf`), the myogenic response (`sigma_myo`) and the oncotic pressure
(`P_go`), each of which is a state with its own first-order lag.

**The macula densa sodium flow lives here, not in the sodium module.** The
reference computes `Fi_filsod` and `Fi_md_sod` in its `Sodium` submodel, but
`sigma_tgf`'s rate rule reads `Fi_md_sod` and `Fi_md_sod` reads `GFR`. Two
modules, each needing the other -- but not a cycle, because `sigma_tgf` is a
*state* and the loop runs through it. Moving the two rules into the module
that already owns the states they close over is what makes that visible:
the macula densa is part of the juxtaglomerular apparatus, and this is where
tubuloglomerular feedback is.

**What this encoding freezes.** `Fi_pt_sodreab`, the proximal tubular sodium
reabsorption, is declared a variable and given no rule, so it is the constant
13.849612751277878 mEq/min below. In the paper it is a function of the
filtered load, the sympathetic drive and angiotensin II, so the proximal
tubule's regulation is absent from this encoding and the macula densa load is
therefore a filtered load minus a constant. `R_v`, the renal venous
resistance, is likewise constant, which the paper also has it as.
`research/literature/cardiovascular_frozen_variables.csv` is the full list,
generated from the file rather than kept by hand.

**Provenance.** Transcribed from the committed
`models/published/cardiovascular/MODEL2202160001_flat.xml`. All twenty-two
`Glomerular_filtration` assignment rules, its three rate rules, and
`Sodium__Fi_filsod` and `Sodium__Fi_md_sod`. The rule-by-rule map is in
`research/literature/cardiovascular_equation_traceability.csv`.
"""

from __future__ import annotations

import math
from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.organs.cardiovascular import CITATION
from backend.organs.cardiovascular.control import RENAL_SYMPATHETIC_ACTIVITY
from backend.organs.cardiovascular.signals import (
    BLOOD_VISCOSITY,
    GLOMERULAR_FILTRATION_RATE,
    MACULA_DENSA_SODIUM_FLOW,
    MEAN_ARTERIAL_PRESSURE,
    PLASMA_SODIUM_CONCENTRATION,
)
from backend.organs.cardiovascular.systemic import HAEMATOCRIT, _Reproduced
from backend.simulation.core.contracts import OrganDerivatives

__all__ = ["GLOMERULUS_PARAMETERS", "GlomerularFiltration"]

RENAL_BLOOD_FLOW = "renal_blood_flow"
RENAL_PLASMA_FLOW = "renal_plasma_flow"
FILTRATION_FRACTION = "filtration_fraction"
GLOMERULAR_CAPILLARY_PRESSURE = "glomerular_capillary_pressure"
AFFERENT_RESISTANCE = "afferent_arteriolar_resistance"
EFFERENT_RESISTANCE = "efferent_arteriolar_resistance"
RENAL_VASCULAR_RESISTANCE = "renal_vascular_resistance"
FILTERED_SODIUM_LOAD = "filtered_sodium_load"
PLASMA_PROTEIN_CONCENTRATION = "plasma_protein_concentration"

GLOMERULUS_PARAMETERS = ParameterSet(
    values={
        "AT1_ANGII_norm": 16.63,
        "A_AT1_aa": 1.3754,
        "A_AT1_ea": 1.6601,
        "A_AT1_preglom": 0.4464,
        "B_AT1_aa": 0.0549,
        "B_AT1_ea": 0.0383,
        "B_AT1_preglom": 0.0661,
        "C_AT1_aa": 0.1437,
        "C_AT1_ea": 0.2441,
        "C_AT1_preglom": 0.2133,
        "Fi_pt_sodreab": 13.849612751277878,
        "K_FG_0": 0.005202,
        "L_aa": 112.0,
        "L_ea": 138.0,
        "N_nephrons": 2750000.0,
        "P_B": 10.0,
        "P_gh_norm": 60.0,
        "P_v": 6.0,
        "R_preglom_0": 10.0,
        "R_v": 15.0,
        "TP": 70.0,
        "d_aa": 23.1,
        "d_ea": 16.9,
        "sl_KFG": 0.0924,
        "sl_Pgh": 0.8294,
        "time_scale": 60.0,
    },
    units={
        "AT1_ANGII_norm": "fmol/mL",
        "A_AT1_aa": "dimensionless",
        "A_AT1_ea": "dimensionless",
        "A_AT1_preglom": "dimensionless",
        "B_AT1_aa": "dimensionless",
        "B_AT1_ea": "dimensionless",
        "B_AT1_preglom": "dimensionless",
        "C_AT1_aa": "dimensionless",
        "C_AT1_ea": "dimensionless",
        "C_AT1_preglom": "dimensionless",
        "Fi_pt_sodreab": "mEq/min",
        "K_FG_0": "L/(min*mmHg)",
        "L_aa": "um",
        "L_ea": "um",
        "N_nephrons": "item",
        "P_B": "mmHg",
        "P_gh_norm": "mmHg",
        "P_v": "mmHg",
        "R_preglom_0": "mmHg*min/L",
        "R_v": "mmHg*min/L",
        "TP": "g/L",
        "d_aa": "um",
        "d_ea": "um",
        "sl_KFG": "dimensionless",
        "sl_Pgh": "dimensionless",
        "time_scale": "s/min",
    },
    citation=CITATION,
)

#: The reference's starting values for this module's three lagged states.
GLOMERULUS_INITIAL = {
    "P_go": 28.032241830308838,
    "sigma_tgf": 0.6459420420001899,
    "sigma_myo": 0.9883461998153575,
}
GLOMERULUS_UNITS = {
    "P_go": "mmHg",
    "sigma_tgf": "dimensionless",
    "sigma_myo": "dimensionless",
}


class GlomerularFiltration(_Reproduced):
    """Renal haemodynamics, filtration, and the three regulatory lags."""

    name = "glomerular_filtration"

    def required_pools(self) -> frozenset[str]:
        return frozenset({"at1_bound_angiotensin_ii"})

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def required_signals(self) -> frozenset[str]:
        return frozenset(
            {
                MEAN_ARTERIAL_PRESSURE,
                BLOOD_VISCOSITY,
                HAEMATOCRIT,
                RENAL_SYMPATHETIC_ACTIVITY,
                PLASMA_SODIUM_CONCENTRATION,
            }
        )

    def required_signal_units(self) -> Mapping[str, str]:
        return {
            MEAN_ARTERIAL_PRESSURE: "mmHg",
            BLOOD_VISCOSITY: "cP",
            HAEMATOCRIT: "%",
            RENAL_SYMPATHETIC_ACTIVITY: "dimensionless",
            PLASMA_SODIUM_CONCENTRATION: "mEq/L",
        }

    def provided_signals(self) -> frozenset[str]:
        return frozenset(
            {
                GLOMERULAR_FILTRATION_RATE,
                MACULA_DENSA_SODIUM_FLOW,
                FILTERED_SODIUM_LOAD,
                RENAL_BLOOD_FLOW,
                RENAL_PLASMA_FLOW,
                FILTRATION_FRACTION,
                GLOMERULAR_CAPILLARY_PRESSURE,
                AFFERENT_RESISTANCE,
                EFFERENT_RESISTANCE,
                RENAL_VASCULAR_RESISTANCE,
                PLASMA_PROTEIN_CONCENTRATION,
            }
        )

    def signal_units(self) -> Mapping[str, str]:
        return {
            GLOMERULAR_FILTRATION_RATE: "L/min",
            MACULA_DENSA_SODIUM_FLOW: "mEq/min",
            FILTERED_SODIUM_LOAD: "mEq/min",
            RENAL_BLOOD_FLOW: "L/min",
            RENAL_PLASMA_FLOW: "L/min",
            FILTRATION_FRACTION: "dimensionless",
            GLOMERULAR_CAPILLARY_PRESSURE: "mmHg",
            AFFERENT_RESISTANCE: "mmHg*min/mL",
            EFFERENT_RESISTANCE: "mmHg*min/mL",
            RENAL_VASCULAR_RESISTANCE: "mmHg*min/L",
            PLASMA_PROTEIN_CONCENTRATION: "g/L",
        }

    def initial_state(self) -> OrganState:
        return OrganState(
            variables=dict(GLOMERULUS_INITIAL), units=dict(GLOMERULUS_UNITS)
        )

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        v = state.variables
        at1 = inputs["at1_bound_angiotensin_ii"]
        mean_pressure = signals[MEAN_ARTERIAL_PRESSURE]
        viscosity = signals[BLOOD_VISCOSITY]

        # -- angiotensin tone on the three vascular segments ---------------
        psi_aa = (
            p.require("A_AT1_aa")
            + p.require("B_AT1_aa") * at1
            - p.require("C_AT1_aa") / at1
        )
        psi_ea = (
            p.require("A_AT1_ea")
            + p.require("B_AT1_ea") * at1
            - p.require("C_AT1_ea") / at1
        )
        psi_preglom = (
            p.require("A_AT1_preglom")
            + p.require("B_AT1_preglom") * at1
            - p.require("C_AT1_preglom") / at1
        )

        # -- resistances ---------------------------------------------------
        sympathetic = 1.5 * (signals[RENAL_SYMPATHETIC_ACTIVITY] - 1.0) + 1.0
        afferent_0 = (125000000.0 * 128.0 * viscosity * p.require("L_aa")) / (
            math.pi * p.require("d_aa") ** 4
        )
        efferent_0 = (125000000.0 * 128.0 * viscosity * p.require("L_ea")) / (
            math.pi * p.require("d_ea") ** 4
        )
        afferent = afferent_0 * sympathetic * v["sigma_tgf"] * v["sigma_myo"] * psi_aa
        efferent = efferent_0 * psi_ea
        preglomerular = (
            p.require("R_preglom_0") * sympathetic * v["sigma_myo"] * psi_preglom
        )
        resistance_a = afferent / p.require("N_nephrons") + preglomerular
        resistance_e = efferent / p.require("N_nephrons")
        venous = p.require("R_v")

        # -- filtration ----------------------------------------------------
        filtration_coefficient = p.require("K_FG_0") * (
            p.require("sl_KFG") * (p.require("AT1_ANGII_norm") / at1)
            + 1.0
            - p.require("sl_KFG")
        )
        blood_flow = (
            (mean_pressure - p.require("P_v"))
            + filtration_coefficient
            * resistance_e
            * (mean_pressure - p.require("P_B") - v["P_go"])
        ) / (
            resistance_a
            + resistance_e
            + venous
            + filtration_coefficient * resistance_e * resistance_a
        )
        capillary_pressure = mean_pressure - blood_flow * resistance_a
        filtration_rate = filtration_coefficient * (
            capillary_pressure - p.require("P_B") - v["P_go"]
        )
        plasma_flow = blood_flow * (1.0 - signals[HAEMATOCRIT] / 100.0)
        filtration_fraction = filtration_rate / plasma_flow
        protein = (0.1 * p.require("TP") / filtration_fraction) * math.log(
            1.0 / (1.0 - filtration_fraction)
        )
        vascular_resistance = (
            resistance_a
            + ((blood_flow - filtration_rate) / blood_flow) * resistance_e
            + venous
        )

        # -- the macula densa load, which closes the feedback --------------
        filtered_sodium = filtration_rate * signals[PLASMA_SODIUM_CONCENTRATION]
        macula_densa = filtered_sodium - p.require("Fi_pt_sodreab")

        scale = p.require("time_scale")
        return OrganDerivatives(
            derivatives={
                "P_go": (5.0 * (protein - 2.0) - v["P_go"]) / scale,
                "sigma_tgf": (
                    0.3408
                    + 3.449 / (3.88 + math.exp((macula_densa - 3.859) / -0.9617))
                    - v["sigma_tgf"]
                )
                / scale,
                "sigma_myo": (
                    p.require("sl_Pgh") * (capillary_pressure / p.require("P_gh_norm"))
                    + 1.0
                    - p.require("sl_Pgh")
                    - v["sigma_myo"]
                )
                / scale,
            },
            signals={
                GLOMERULAR_FILTRATION_RATE: filtration_rate,
                MACULA_DENSA_SODIUM_FLOW: macula_densa,
                FILTERED_SODIUM_LOAD: filtered_sodium,
                RENAL_BLOOD_FLOW: blood_flow,
                RENAL_PLASMA_FLOW: plasma_flow,
                FILTRATION_FRACTION: filtration_fraction,
                GLOMERULAR_CAPILLARY_PRESSURE: capillary_pressure,
                AFFERENT_RESISTANCE: resistance_a,
                EFFERENT_RESISTANCE: resistance_e,
                RENAL_VASCULAR_RESISTANCE: vascular_resistance,
                PLASMA_PROTEIN_CONCENTRATION: protein,
            },
        )
