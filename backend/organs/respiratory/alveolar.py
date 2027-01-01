"""The alveolar gas compartment and the dead space above it.

Two well-mixed gas compartments in series. Ambient air enters the dead space
on inspiration and alveolar gas re-enters it on expiration, so its
composition is a moving mixture of the two; the alveolar compartment
exchanges with the dead space by bulk flow and with the blood by diffusion.

**Why each flow appears as its positive part only.** `max(v, 0)` is not a
guard against bad data: it is the direction of the mixing. A compartment
takes its inflowing composition from whichever neighbour is upstream at that
instant, and the two directions have different upstream neighbours. Writing
the flows signed would mix the dead space with ambient air during expiration,
when it is in fact being flushed with alveolar gas.

**Fractions, not pressures.** The compartment conserves fractional
concentrations; the partial pressure that drives diffusion is
`F * (P_atm - P_ws)`, the dry-gas pressure. Saturated water vapour at body
temperature takes 6.27 kPa of the 101.3 kPa available -- about 6% -- so
treating a fraction as a pressure ratio would overstate every alveolar
tension by that much.

**Provenance.** Transcribed from the generated reference, by name:

    respiratory_gas_transport_type.F_O2_D  (rate)  -> dead_space_oxygen_fraction
    respiratory_gas_transport_type.F_CO2_D (rate)  -> dead_space_carbon_dioxide_fraction
    respiratory_gas_transport_type.F_O2_A  (rate)  -> alveolar_oxygen_fraction
    respiratory_gas_transport_type.F_CO2_A (rate)  -> alveolar_carbon_dioxide_fraction
    respiratory_gas_transport_type.P_O2_A          -> _compute
    respiratory_gas_transport_type.P_CO2_A         -> _compute
"""

from __future__ import annotations

from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.organs.respiratory import CITATION
from backend.organs.respiratory.signals import (
    ALVEOLAR_CARBON_DIOXIDE_FRACTION,
    ALVEOLAR_CARBON_DIOXIDE_TENSION,
    ALVEOLAR_OXYGEN_FRACTION,
    ALVEOLAR_OXYGEN_TENSION,
    ALVEOLAR_VOLUME,
    BRONCHIAL_FLOW,
    CARBON_DIOXIDE_OUTPUT,
    DEAD_SPACE_VOLUME,
    MOUTH_FLOW,
    OXYGEN_UPTAKE,
)
from backend.simulation.core.capability import Capability
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.core.evidence import EvidenceTier

__all__ = [
    "ALVEOLAR_GAS_INITIAL",
    "ALVEOLAR_GAS_PARAMETERS",
    "ALVEOLAR_GAS_UNITS",
    "AlveolarGas",
]

DEAD_SPACE_OXYGEN = "dead_space_oxygen_fraction"
DEAD_SPACE_CARBON_DIOXIDE = "dead_space_carbon_dioxide_fraction"
ALVEOLAR_OXYGEN = "alveolar_oxygen_fraction"
ALVEOLAR_CARBON_DIOXIDE = "alveolar_carbon_dioxide_fraction"

ALVEOLAR_GAS_INITIAL = {
    DEAD_SPACE_OXYGEN: 0.17,
    DEAD_SPACE_CARBON_DIOXIDE: 0.03,
    ALVEOLAR_OXYGEN: 0.17,
    ALVEOLAR_CARBON_DIOXIDE: 0.04,
}
ALVEOLAR_GAS_UNITS = dict.fromkeys(ALVEOLAR_GAS_INITIAL, "dimensionless")

#: From the pinned respiratory_gas_transport parameterisation. The inspired
#: fractions and the two pressures are sourced; `K_LOSSES` is the library's
#: own scaling on the exchange term, at 1.0, and is a placeholder there.
ALVEOLAR_GAS_PARAMETERS = ParameterSet(
    values={
        "F_O2_i": 0.21,
        "F_CO2_i": 0.000421,
        "K_LOSSES": 1.0,
        "P_atm": 101300.0,
        "P_ws": 6266.15,
    },
    units={
        "F_O2_i": "dimensionless",
        "F_CO2_i": "dimensionless",
        "K_LOSSES": "dimensionless",
        "P_atm": "Pa",
        "P_ws": "Pa",
    },
    citation=CITATION,
    unsourced=["K_LOSSES"],
)


class AlveolarGas(OrganSimulator):
    """Dead space and alveolar gas: ventilation meeting diffusion."""

    name = "alveolar_gas"

    def implicit_signal_guess(self) -> Mapping[str, float]:
        """Where the fixed-point iteration starts, from the initial state.

        The resting alveolar composition, which is what this compartment is
        initialised to. A guess has to be plausible rather than exact; one
        taken from the module's own starting state is both, and it cannot
        drift from it.
        """
        dry = 101300.0 - 6266.15
        return {
            ALVEOLAR_OXYGEN_FRACTION: ALVEOLAR_GAS_INITIAL[ALVEOLAR_OXYGEN],
            ALVEOLAR_CARBON_DIOXIDE_FRACTION: ALVEOLAR_GAS_INITIAL[
                ALVEOLAR_CARBON_DIOXIDE
            ],
            ALVEOLAR_OXYGEN_TENSION: ALVEOLAR_GAS_INITIAL[ALVEOLAR_OXYGEN] * dry,
            ALVEOLAR_CARBON_DIOXIDE_TENSION: ALVEOLAR_GAS_INITIAL[
                ALVEOLAR_CARBON_DIOXIDE
            ]
            * dry,
        }

    def capabilities(self) -> frozenset[Capability]:
        """Consents to being solved inside a signal cycle.

        This module and `PulmonaryGasExchange` need each other within a single
        evaluation: the alveolar tension sets the diffusion gradient, and the
        resulting flux is what empties the alveolus. In the reference that is
        one flat algebraic system; in EVA it is a cycle of two modules, and
        the engine will only iterate a cycle whose every member has said so.
        """
        return frozenset({Capability.IMPLICIT_SIGNALS})

    def evidence(self) -> EvidenceTier:
        """Reproduced -- of an UNREVIEWED encoding. See `gas_exchange`."""
        return EvidenceTier.REPRODUCED

    def initial_state(self) -> OrganState:
        return OrganState(
            variables=dict(ALVEOLAR_GAS_INITIAL), units=dict(ALVEOLAR_GAS_UNITS)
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
        return frozenset(
            {
                MOUTH_FLOW,
                BRONCHIAL_FLOW,
                DEAD_SPACE_VOLUME,
                ALVEOLAR_VOLUME,
                OXYGEN_UPTAKE,
                CARBON_DIOXIDE_OUTPUT,
            }
        )

    def required_signal_units(self) -> Mapping[str, str]:
        return {
            MOUTH_FLOW: "m3/s",
            BRONCHIAL_FLOW: "m3/s",
            DEAD_SPACE_VOLUME: "m3",
            ALVEOLAR_VOLUME: "m3",
            OXYGEN_UPTAKE: "m3/s",
            CARBON_DIOXIDE_OUTPUT: "m3/s",
        }

    def provided_signals(self) -> frozenset[str]:
        return frozenset(
            {
                ALVEOLAR_OXYGEN_TENSION,
                ALVEOLAR_CARBON_DIOXIDE_TENSION,
                ALVEOLAR_OXYGEN_FRACTION,
                ALVEOLAR_CARBON_DIOXIDE_FRACTION,
            }
        )

    def signal_units(self) -> Mapping[str, str]:
        return {
            ALVEOLAR_OXYGEN_TENSION: "Pa",
            ALVEOLAR_CARBON_DIOXIDE_TENSION: "Pa",
            ALVEOLAR_OXYGEN_FRACTION: "dimensionless",
            ALVEOLAR_CARBON_DIOXIDE_FRACTION: "dimensionless",
        }

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        v = state.variables

        inspiratory = max(signals[MOUTH_FLOW], 0.0)
        into_alveoli = max(signals[BRONCHIAL_FLOW], 0.0)
        out_of_alveoli = max(-signals[BRONCHIAL_FLOW], 0.0)

        dead_space = signals[DEAD_SPACE_VOLUME]
        alveolar = signals[ALVEOLAR_VOLUME]
        losses = p.require("K_LOSSES")

        dry = p.require("P_atm") - p.require("P_ws")

        return OrganDerivatives(
            derivatives={
                DEAD_SPACE_OXYGEN: (
                    inspiratory * (p.require("F_O2_i") - v[DEAD_SPACE_OXYGEN])
                    - out_of_alveoli * (v[DEAD_SPACE_OXYGEN] - v[ALVEOLAR_OXYGEN])
                )
                / dead_space,
                DEAD_SPACE_CARBON_DIOXIDE: (
                    inspiratory * (p.require("F_CO2_i") - v[DEAD_SPACE_CARBON_DIOXIDE])
                    - out_of_alveoli
                    * (v[DEAD_SPACE_CARBON_DIOXIDE] - v[ALVEOLAR_CARBON_DIOXIDE])
                )
                / dead_space,
                ALVEOLAR_OXYGEN: (
                    into_alveoli * (v[DEAD_SPACE_OXYGEN] - v[ALVEOLAR_OXYGEN])
                    - losses * signals[OXYGEN_UPTAKE]
                )
                / alveolar,
                ALVEOLAR_CARBON_DIOXIDE: (
                    into_alveoli
                    * (v[DEAD_SPACE_CARBON_DIOXIDE] - v[ALVEOLAR_CARBON_DIOXIDE])
                    - losses * signals[CARBON_DIOXIDE_OUTPUT]
                )
                / alveolar,
            },
            signals={
                ALVEOLAR_OXYGEN_TENSION: v[ALVEOLAR_OXYGEN] * dry,
                ALVEOLAR_CARBON_DIOXIDE_TENSION: v[ALVEOLAR_CARBON_DIOXIDE] * dry,
                ALVEOLAR_OXYGEN_FRACTION: v[ALVEOLAR_OXYGEN],
                ALVEOLAR_CARBON_DIOXIDE_FRACTION: v[ALVEOLAR_CARBON_DIOXIDE],
            },
        )
