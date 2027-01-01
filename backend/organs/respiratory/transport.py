"""Oxygen and carbon dioxide transport in a blood compartment.

A well-mixed compartment of volume `q_0` carrying blood at flow `v`: its
contents relax towards the inlet's with a time constant `q_0 / v`, and its
partial pressures follow from those contents through the Spencer inversion.

Simple as a differential equation, and the point of it is what it makes
available: the *arterial partial pressures*, which are what a chemoreceptor
responds to and what cannot be read off a content without a dissociation
curve. The lung's outlet content is a mixture; the tension is a
thermodynamic quantity, and the two are not interchangeable.

**Provenance.** Transcribed from the generated reference, by name:

    gas_transport_simple_type.C_O2_out  (rate)  -> oxygen_content
    gas_transport_simple_type.C_CO2_out (rate)  -> carbon_dioxide_content
    gas_transport_simple_type.P_O2_out          -> spencer.partial_pressures
    gas_transport_simple_type.P_CO2_out         -> spencer.partial_pressures
"""

from __future__ import annotations

from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.organs.respiratory import CITATION
from backend.organs.respiratory.signals import (
    ARTERIAL_CARBON_DIOXIDE_CONTENT,
    ARTERIAL_OXYGEN_CONTENT,
    PULMONARY_BLOOD_FLOW,
    SYSTEMIC_ARTERIAL_CARBON_DIOXIDE_CONTENT,
    SYSTEMIC_ARTERIAL_CARBON_DIOXIDE_TENSION,
    SYSTEMIC_ARTERIAL_OXYGEN_CONTENT,
    SYSTEMIC_ARTERIAL_OXYGEN_SATURATION,
    SYSTEMIC_ARTERIAL_OXYGEN_TENSION,
)
from backend.organs.respiratory.spencer import oxygen_saturation, partial_pressures
from backend.simulation.core.capability import Capability
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.core.evidence import EvidenceTier

__all__ = [
    "ARTERIAL_TRANSPORT_INITIAL",
    "ARTERIAL_TRANSPORT_PARAMETERS",
    "ARTERIAL_TRANSPORT_UNITS",
    "ArterialGasTransport",
]

OXYGEN_CONTENT = "arterial_compartment_oxygen_content"
CARBON_DIOXIDE_CONTENT = "arterial_compartment_carbon_dioxide_content"

ARTERIAL_TRANSPORT_INITIAL = {
    OXYGEN_CONTENT: 0.2,
    CARBON_DIOXIDE_CONTENT: 0.48,
}
ARTERIAL_TRANSPORT_UNITS = {
    OXYGEN_CONTENT: "dimensionless",
    CARBON_DIOXIDE_CONTENT: "dimensionless",
}

#: From the pinned gas_transport_simple parameterisation. All three are
#: `unreferenced_placeholder` there: `q_0` is marked `user_defined`, and the
#: two initial contents are round numbers near the arterial point.
ARTERIAL_TRANSPORT_PARAMETERS = ParameterSet(
    values={"q_0": 0.0003, "C_O2_out_init": 0.2, "C_CO2_out_init": 0.48},
    units={
        "q_0": "m3",
        "C_O2_out_init": "dimensionless",
        "C_CO2_out_init": "dimensionless",
    },
    citation=CITATION,
    unsourced=["q_0", "C_O2_out_init", "C_CO2_out_init"],
)


class ArterialGasTransport(OrganSimulator):
    """The systemic arterial compartment: mixing, and the tensions it implies."""

    name = "arterial_gas_transport"

    def implicit_signal_guess(self) -> Mapping[str, float]:
        """The resting arterial point, from this module's own initial state."""
        oxygen = ARTERIAL_TRANSPORT_INITIAL[OXYGEN_CONTENT]
        carbon_dioxide = ARTERIAL_TRANSPORT_INITIAL[CARBON_DIOXIDE_CONTENT]
        tension_o2, tension_co2 = partial_pressures(oxygen, carbon_dioxide)
        return {
            SYSTEMIC_ARTERIAL_OXYGEN_CONTENT: oxygen,
            SYSTEMIC_ARTERIAL_CARBON_DIOXIDE_CONTENT: carbon_dioxide,
            SYSTEMIC_ARTERIAL_OXYGEN_TENSION: tension_o2,
            SYSTEMIC_ARTERIAL_CARBON_DIOXIDE_TENSION: tension_co2,
            SYSTEMIC_ARTERIAL_OXYGEN_SATURATION: oxygen_saturation(
                tension_o2, tension_co2
            ),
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
            variables=dict(ARTERIAL_TRANSPORT_INITIAL),
            units=dict(ARTERIAL_TRANSPORT_UNITS),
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
                ARTERIAL_OXYGEN_CONTENT,
                ARTERIAL_CARBON_DIOXIDE_CONTENT,
                PULMONARY_BLOOD_FLOW,
            }
        )

    def required_signal_units(self) -> Mapping[str, str]:
        return {
            ARTERIAL_OXYGEN_CONTENT: "dimensionless",
            ARTERIAL_CARBON_DIOXIDE_CONTENT: "dimensionless",
            PULMONARY_BLOOD_FLOW: "m3/s",
        }

    def provided_signals(self) -> frozenset[str]:
        return frozenset(
            {
                SYSTEMIC_ARTERIAL_OXYGEN_CONTENT,
                SYSTEMIC_ARTERIAL_CARBON_DIOXIDE_CONTENT,
                SYSTEMIC_ARTERIAL_OXYGEN_TENSION,
                SYSTEMIC_ARTERIAL_CARBON_DIOXIDE_TENSION,
                SYSTEMIC_ARTERIAL_OXYGEN_SATURATION,
            }
        )

    def signal_units(self) -> Mapping[str, str]:
        return {
            SYSTEMIC_ARTERIAL_OXYGEN_CONTENT: "dimensionless",
            SYSTEMIC_ARTERIAL_CARBON_DIOXIDE_CONTENT: "dimensionless",
            SYSTEMIC_ARTERIAL_OXYGEN_TENSION: "Pa",
            SYSTEMIC_ARTERIAL_CARBON_DIOXIDE_TENSION: "Pa",
            SYSTEMIC_ARTERIAL_OXYGEN_SATURATION: "dimensionless",
        }

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        volume = self.parameters.require("q_0")
        flow = signals[PULMONARY_BLOOD_FLOW]

        oxygen = state.variables[OXYGEN_CONTENT]
        carbon_dioxide = state.variables[CARBON_DIOXIDE_CONTENT]

        tension_o2, tension_co2 = partial_pressures(oxygen, carbon_dioxide)

        return OrganDerivatives(
            derivatives={
                OXYGEN_CONTENT: flow
                * (signals[ARTERIAL_OXYGEN_CONTENT] - oxygen)
                / volume,
                CARBON_DIOXIDE_CONTENT: flow
                * (signals[ARTERIAL_CARBON_DIOXIDE_CONTENT] - carbon_dioxide)
                / volume,
            },
            signals={
                SYSTEMIC_ARTERIAL_OXYGEN_CONTENT: oxygen,
                SYSTEMIC_ARTERIAL_CARBON_DIOXIDE_CONTENT: carbon_dioxide,
                SYSTEMIC_ARTERIAL_OXYGEN_TENSION: tension_o2,
                SYSTEMIC_ARTERIAL_CARBON_DIOXIDE_TENSION: tension_co2,
                SYSTEMIC_ARTERIAL_OXYGEN_SATURATION: oxygen_saturation(
                    tension_o2, tension_co2
                ),
            },
        )
