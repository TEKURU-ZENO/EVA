"""Lung mechanics: the breath itself.

A bond-graph airway in four compliant segments -- larynx, trachea, bronchi,
alveoli -- each with a resistance to the next and each referenced to pleural
pressure. The pleural compartment is driven by the respiratory muscles, whose
pressure waveform is generated here, and the air that moves is whatever the
pressure differences across the resistances produce.

**Six states, and one of them is a clock.** Five are stressed volumes
(`q_l`, `q_t`, `q_b`, `q_A_stressed`, `q_pl`). The sixth, `s`, counts
breaths: its fractional part is the phase within the current breath, and its
rate is the respiratory frequency. Representing the phase as an integrated
state rather than as `t mod T` is what lets the frequency change mid-breath
without the phase jumping.

**How rate control works here, which is not obvious.** The muscle waveform is
shaped on the *nominal* period `T_resp`, while the clock advances at
`1 / T_resp_wCont`, the controlled one. So raising the respiratory drive
makes the phase sweep the same waveform faster rather than reshaping it. That
is the library's choice, and it means the inspiratory:expiratory ratio is
fixed no matter what the chemoreceptors ask for.

**The waveform is piecewise.** Inspiration is a parabola in phase;
expiration is an exponential relaxation with time constant `T_E / 5`. The
switch is at `t_floor == T_I`, and both branches meet at `P_mus_max_wCont`.

**Provenance.** Transcribed from the generated reference, by name. Every
`simple_lung_bond_graph_type` variable below keeps the reference's own name
as a suffix in this module's own, except the five pressures and four flows,
which are local:

    q_l, q_t, q_b, q_A_stressed, q_pl, s  (rates)  -> the six states
    P_l, P_t, P_b, P_A, P_pl                       -> _compute
    v_ml, v_lt, v_tb, v_bA, v_twall, v_bwall       -> _compute
    v_plwall, P_mus, T_I, T_E, tau, t_floor        -> _compute
    T_resp_wCont, P_mus_max_wCont, P_mus_min_wCont -> _compute
    q_D, q_A                                       -> _compute
    thoracic_cavity.P_thor                         -> THORACIC_PRESSURE
"""

from __future__ import annotations

import math
from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.organs.respiratory import CITATION
from backend.organs.respiratory.signals import (
    ALVEOLAR_VOLUME,
    BRONCHIAL_FLOW,
    DEAD_SPACE_VOLUME,
    MOUTH_FLOW,
    RESPIRATORY_MUSCLE_PRESSURE,
    RESPIRATORY_RATE_INCREMENT,
    THORACIC_PRESSURE,
)
from backend.simulation.core.capability import Capability
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.core.evidence import EvidenceTier

__all__ = [
    "LUNG_MECHANICS_INITIAL",
    "LUNG_MECHANICS_PARAMETERS",
    "LUNG_MECHANICS_UNITS",
    "LungMechanics",
]

LARYNGEAL_VOLUME = "laryngeal_stressed_volume"
TRACHEAL_VOLUME = "tracheal_stressed_volume"
BRONCHIAL_VOLUME = "bronchial_stressed_volume"
ALVEOLAR_STRESSED_VOLUME = "alveolar_stressed_volume"
PLEURAL_VOLUME = "pleural_stressed_volume"
BREATH_PHASE = "breath_count"

LUNG_MECHANICS_INITIAL = {
    LARYNGEAL_VOLUME: 1.0e-2,
    TRACHEAL_VOLUME: 1.0e-3,
    BRONCHIAL_VOLUME: 1.0e-3,
    ALVEOLAR_STRESSED_VOLUME: 0.0,
    PLEURAL_VOLUME: 0.0,
    BREATH_PHASE: 0.0,
}
LUNG_MECHANICS_UNITS = {
    LARYNGEAL_VOLUME: "m3",
    TRACHEAL_VOLUME: "m3",
    BRONCHIAL_VOLUME: "m3",
    ALVEOLAR_STRESSED_VOLUME: "m3",
    PLEURAL_VOLUME: "m3",
    BREATH_PHASE: "dimensionless",
}

#: From the pinned lung_mechanics parameterisation: seventeen of its
#: nineteen are sourced, the most of any module in the library. `alpha_LR`
#: (a global resistance multiplier, 1.0) and `q_D_min` (a floor on dead
#: space, 10 mL) are its two placeholders. `P_m`, mouth pressure, is zero
#: because the reference breathes at atmospheric: it is a parameter so that
#: a ventilator scenario has somewhere to put a positive airway pressure.
LUNG_MECHANICS_PARAMETERS = ParameterSet(
    values={
        "T_resp": 5.0,
        "IE_ratio": 0.6,
        "alpha_LR": 1.0,
        "R_ml": 250000.0,
        "P_m": 0.0,
        "C_l": 1.3e-08,
        "R_lt": 85000.0,
        "C_t": 2.43e-08,
        "R_tb": 80000.0,
        "C_b": 1.34e-06,
        "P_plEE": -490.0,
        "P_mus_min": -980.0,
        "R_bA": 22000.0,
        "C_A": 2.04e-05,
        "C_pl": 2.5e-06,
        "R_plwall": 10000.0,
        "q_D_min": 1.0e-05,
        "q_b_us": 1.87e-05,
        "q_t_us": 6.63e-06,
        "q_l_us": 3.44e-05,
        "q_A_us": 1.26e-06,
        "flag_RR_control": 1.0,
        "flag_P_mus_control": 1.0,
    },
    units={
        "T_resp": "s",
        "IE_ratio": "dimensionless",
        "alpha_LR": "dimensionless",
        "R_ml": "J*s/m6",
        "P_m": "Pa",
        "C_l": "m6/J",
        "R_lt": "J*s/m6",
        "C_t": "m6/J",
        "R_tb": "J*s/m6",
        "C_b": "m6/J",
        "P_plEE": "Pa",
        "P_mus_min": "Pa",
        "R_bA": "J*s/m6",
        "C_A": "m6/J",
        "C_pl": "m6/J",
        "R_plwall": "J*s/m6",
        "q_D_min": "m3",
        "q_b_us": "m3",
        "q_t_us": "m3",
        "q_l_us": "m3",
        "q_A_us": "m3",
        "flag_RR_control": "dimensionless",
        "flag_P_mus_control": "dimensionless",
    },
    citation=CITATION,
    unsourced=["alpha_LR", "q_D_min"],
)


class LungMechanics(OrganSimulator):
    """The airway tree, the pleural space and the muscle that drives them."""

    name = "lung_mechanics"

    def implicit_signal_guess(self) -> Mapping[str, float]:
        """Quiet end-expiration: no flow, resting volumes, resting pressure.

        Not taken from the initial volumes, which are the reference's own
        starting point and do not correspond to a resting breath. Zero flow
        is the right guess at the start of a sweep for the same reason as
        zero flux in `gas_exchange`.
        """
        p = self.parameters
        return {
            MOUTH_FLOW: 0.0,
            BRONCHIAL_FLOW: 0.0,
            DEAD_SPACE_VOLUME: p.require("q_l_us")
            + p.require("q_t_us")
            + p.require("q_b_us"),
            ALVEOLAR_VOLUME: p.require("q_A_us"),
            THORACIC_PRESSURE: p.require("P_plEE"),
        }

    def capabilities(self) -> frozenset[Capability]:
        """Consents to implicit signals; see `system` for why all six do.

        This module's provided signals are computed from its own states, so
        it is not part of any genuine algebraic cycle. It is inside the
        strongly connected component only because EVA builds its dependency
        graph from declarations, and the engine solves a cycle as one system
        or not at all. Withholding consent here would refuse the assembly.
        """
        return frozenset({Capability.IMPLICIT_SIGNALS})

    def evidence(self) -> EvidenceTier:
        """Reproduced -- of an UNREVIEWED encoding. See `gas_exchange`."""
        return EvidenceTier.REPRODUCED

    def initial_state(self) -> OrganState:
        return OrganState(
            variables=dict(LUNG_MECHANICS_INITIAL), units=dict(LUNG_MECHANICS_UNITS)
        )

    def get_outputs(self) -> Mapping[str, float]:
        return {}

    def validate(self) -> None:
        return None

    def required_pools(self) -> frozenset[str]:
        return frozenset()

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def required_signals(self) -> frozenset[str]:
        return frozenset({RESPIRATORY_MUSCLE_PRESSURE, RESPIRATORY_RATE_INCREMENT})

    def required_signal_units(self) -> Mapping[str, str]:
        return {
            RESPIRATORY_MUSCLE_PRESSURE: "Pa",
            RESPIRATORY_RATE_INCREMENT: "1/s",
        }

    def provided_signals(self) -> frozenset[str]:
        return frozenset(
            {
                MOUTH_FLOW,
                BRONCHIAL_FLOW,
                DEAD_SPACE_VOLUME,
                ALVEOLAR_VOLUME,
                THORACIC_PRESSURE,
            }
        )

    def signal_units(self) -> Mapping[str, str]:
        return {
            MOUTH_FLOW: "m3/s",
            BRONCHIAL_FLOW: "m3/s",
            DEAD_SPACE_VOLUME: "m3",
            ALVEOLAR_VOLUME: "m3",
            THORACIC_PRESSURE: "Pa",
        }

    def muscle_pressure(self, phase: float, drive: float) -> float:
        """The respiratory muscle pressure waveform, in pascals.

        `phase` is the breath counter `s`, not a time: its fractional part
        places us within the current breath. Public because the waveform is
        the one part of this module worth looking at on its own -- it is
        what makes the model breathe rather than merely conduct air.
        """
        p = self.parameters
        period = p.require("T_resp")
        expiratory = period / (1.0 + p.require("IE_ratio"))
        inspiratory = expiratory * p.require("IE_ratio")
        relaxation = expiratory / 5.0

        control = p.require("flag_P_mus_control")
        peak = p.require("P_plEE") + max(-control * drive, 0.0)
        trough = p.require("P_mus_min") + control * drive
        swing = trough - peak

        within = (phase - math.floor(phase)) * period

        if within < inspiratory:
            return (
                peak
                - swing / (inspiratory * expiratory) * within**2
                + swing * period / (inspiratory * expiratory) * within
            )
        return peak + swing / (1.0 - math.exp(-expiratory / relaxation)) * (
            math.exp(-(within - inspiratory) / relaxation)
            - math.exp(-expiratory / relaxation)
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
        resistance = p.require("alpha_LR")

        pleural = v[PLEURAL_VOLUME] / p.require("C_pl")
        laryngeal = v[LARYNGEAL_VOLUME] / p.require("C_l")
        tracheal = v[TRACHEAL_VOLUME] / p.require("C_t") + pleural
        bronchial = v[BRONCHIAL_VOLUME] / p.require("C_b") + pleural
        alveolar = v[ALVEOLAR_STRESSED_VOLUME] / p.require("C_A") + pleural

        at_mouth = (p.require("P_m") - laryngeal) / (p.require("R_ml") * resistance)
        to_trachea = (laryngeal - tracheal) / (p.require("R_lt") * resistance)
        to_bronchi = (tracheal - bronchial) / (p.require("R_tb") * resistance)
        to_alveoli = (bronchial - alveolar) / (p.require("R_bA") * resistance)

        tracheal_wall = to_trachea - to_bronchi
        bronchial_wall = to_bronchi - to_alveoli

        muscle = self.muscle_pressure(
            v[BREATH_PHASE], signals[RESPIRATORY_MUSCLE_PRESSURE]
        )
        pleural_wall = (muscle - pleural) / p.require("R_plwall")

        frequency = (
            1.0 / p.require("T_resp")
            + p.require("flag_RR_control") * signals[RESPIRATORY_RATE_INCREMENT]
        )

        dead_space = max(
            v[LARYNGEAL_VOLUME]
            + v[TRACHEAL_VOLUME]
            + v[BRONCHIAL_VOLUME]
            + p.require("q_l_us")
            + p.require("q_t_us")
            + p.require("q_b_us"),
            p.require("q_D_min"),
        )

        return OrganDerivatives(
            derivatives={
                LARYNGEAL_VOLUME: at_mouth - to_trachea,
                TRACHEAL_VOLUME: tracheal_wall,
                BRONCHIAL_VOLUME: bronchial_wall,
                ALVEOLAR_STRESSED_VOLUME: to_alveoli,
                PLEURAL_VOLUME: pleural_wall
                - tracheal_wall
                - bronchial_wall
                - to_alveoli,
                BREATH_PHASE: frequency,
            },
            signals={
                MOUTH_FLOW: at_mouth,
                BRONCHIAL_FLOW: to_alveoli,
                DEAD_SPACE_VOLUME: dead_space,
                ALVEOLAR_VOLUME: v[ALVEOLAR_STRESSED_VOLUME] + p.require("q_A_us"),
                THORACIC_PRESSURE: muscle,
            },
        )
