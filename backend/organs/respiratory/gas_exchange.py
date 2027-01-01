"""Alveolar gas exchange: the pulmonary capillary.

A well-mixed capillary of volume `q_0` takes the non-shunted fraction of the
pulmonary blood flow at the mixed venous point, exchanges oxygen and carbon
dioxide with the alveolar gas across a finite conductance, and mixes the
shunted fraction back in on the way out.

**Three quantities, not one pool.** The capillary integrates *contents*,
because that is what a compartment conserves. Diffusion is driven by
*partial pressures*, which come from those contents through the Spencer
inversion in `spencer`. Saturation is a third thing again, and it is what
the cardiovascular system needs in place of its constant 0.98.

**The finite conductance is not Albanese's.** `k_O2` and `k_CO2` are the
library's addition: Albanese assumes the capillary equilibrates with the
alveolus instantly (thesis eqs A-69/A-70). The chosen values put it close to
equilibrium -- `k_O2` is about six times a resting diffusing capacity -- so
this approaches the published behaviour rather than contradicting it, but a
claim resting on it is a claim about the encoding. Both are marked
`unreferenced_placeholder` in the library's own provenance, and so in EVA's.

**Provenance.** Transcribed from the generated reference, by name:

    pulmonary_GE_type.v_p, .v_sh         -> _compute (flow split)
    pulmonary_GE_type.M_O2, .M_CO2       -> _compute (exchange)
    pulmonary_GE_type.C_O2_p  (rate)     -> capillary_oxygen_content
    pulmonary_GE_type.C_CO2_p (rate)     -> capillary_carbon_dioxide_content
    pulmonary_GE_type.C_O2_a, .C_CO2_a   -> _compute (shunt mixing)
    pulmonary_GE_type.P_O2_p, .P_CO2_p   -> spencer.partial_pressures
"""

from __future__ import annotations

from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.organs.respiratory import CITATION
from backend.organs.respiratory.signals import (
    ALVEOLAR_CARBON_DIOXIDE_TENSION,
    ALVEOLAR_OXYGEN_TENSION,
    ARTERIAL_CARBON_DIOXIDE_CONTENT,
    ARTERIAL_CARBON_DIOXIDE_TENSION,
    ARTERIAL_OXYGEN_CONTENT,
    ARTERIAL_OXYGEN_SATURATION,
    ARTERIAL_OXYGEN_TENSION,
    CARBON_DIOXIDE_OUTPUT,
    MIXED_VENOUS_CARBON_DIOXIDE_CONTENT,
    MIXED_VENOUS_OXYGEN_CONTENT,
    OXYGEN_UPTAKE,
    PULMONARY_BLOOD_FLOW,
)
from backend.organs.respiratory.spencer import (
    oxygen_saturation,
    partial_pressures,
)
from backend.simulation.core.capability import Capability
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.core.evidence import EvidenceTier

__all__ = [
    "PULMONARY_GAS_EXCHANGE_INITIAL",
    "PULMONARY_GAS_EXCHANGE_PARAMETERS",
    "PULMONARY_GAS_EXCHANGE_UNITS",
    "PulmonaryGasExchange",
]

CAPILLARY_OXYGEN = "capillary_oxygen_content"
CAPILLARY_CARBON_DIOXIDE = "capillary_carbon_dioxide_content"

#: Starting contents, from the module's own C_O2_p_init and C_CO2_p_init.
#: Module-level rather than read from the parameters because `initial_state`
#: is what `initialize` is given, so it runs before any parameters are bound.
PULMONARY_GAS_EXCHANGE_INITIAL = {
    CAPILLARY_OXYGEN: 0.2,
    CAPILLARY_CARBON_DIOXIDE: 0.48,
}
PULMONARY_GAS_EXCHANGE_UNITS = {
    CAPILLARY_OXYGEN: "dimensionless",
    CAPILLARY_CARBON_DIOXIDE: "dimensionless",
}

#: Values from the pinned pulmonary_GE parameterisation. `k_O2`, `k_CO2`,
#: `q_0` and the two initial contents are `unreferenced_placeholder` there;
#: `shunt_fraction` is sourced to the thesis Table 2-6 citing Guyton.
PULMONARY_GAS_EXCHANGE_PARAMETERS = ParameterSet(
    values={
        "q_0": 0.002,
        "k_O2": 1.7e-08,
        "k_CO2": 4.9e-07,
        "shunt_fraction": 0.017,
        "C_O2_p_init": 0.2,
        "C_CO2_p_init": 0.48,
    },
    units={
        "q_0": "m3",
        "k_O2": "m6/(J*s)",
        "k_CO2": "m6/(J*s)",
        "shunt_fraction": "dimensionless",
        "C_O2_p_init": "dimensionless",
        "C_CO2_p_init": "dimensionless",
    },
    citation=CITATION,
    unsourced=["q_0", "k_O2", "k_CO2", "C_O2_p_init", "C_CO2_p_init"],
)


class PulmonaryGasExchange(OrganSimulator):
    """The alveolar-capillary unit: diffusion, carriage and shunt."""

    name = "pulmonary_gas_exchange"

    def implicit_signal_guess(self) -> Mapping[str, float]:
        """The resting arterial point, from this module's own initial state.

        The two exchange rates start at zero: at the start of an iteration
        nothing is known about the alveolar gradient, and zero flux is the
        one guess that cannot push the first sweep in a wrong direction.
        """
        oxygen = PULMONARY_GAS_EXCHANGE_INITIAL[CAPILLARY_OXYGEN]
        carbon_dioxide = PULMONARY_GAS_EXCHANGE_INITIAL[CAPILLARY_CARBON_DIOXIDE]
        tension_o2, tension_co2 = partial_pressures(oxygen, carbon_dioxide)
        return {
            ARTERIAL_OXYGEN_CONTENT: oxygen,
            ARTERIAL_CARBON_DIOXIDE_CONTENT: carbon_dioxide,
            ARTERIAL_OXYGEN_SATURATION: oxygen_saturation(tension_o2, tension_co2),
            ARTERIAL_OXYGEN_TENSION: tension_o2,
            ARTERIAL_CARBON_DIOXIDE_TENSION: tension_co2,
            OXYGEN_UPTAKE: 0.0,
            CARBON_DIOXIDE_OUTPUT: 0.0,
        }

    def capabilities(self) -> frozenset[Capability]:
        """Consents to being solved inside a signal cycle.

        The counterpart of `AlveolarGas`'s consent: this module needs the
        alveolar tension, and the alveolar compartment needs the flux that
        tension produces. The engine iterates such a pair to a fixed point
        only when both have agreed, so one-sided consent is no consent.
        """
        return frozenset({Capability.IMPLICIT_SIGNALS})

    def evidence(self) -> EvidenceTier:
        """Reproduced -- of an UNREVIEWED encoding, which is weaker still.

        The cardiovascular partition reproduces a NON_CURATED encoding: one
        nobody has certified against its paper. This reproduces one that the
        library itself marks `reviewed: false`, and that modifies the paper
        by adding a diffusion conductance the paper does not have. The tier
        says "reproduces a published model to a stated tolerance"; what is
        reproduced here is the encoding. The manifest's `curation_status`
        and `modifies_the_published_model` are where a reader finds that out.
        """
        return EvidenceTier.REPRODUCED

    def initial_state(self) -> OrganState:
        return OrganState(
            variables=dict(PULMONARY_GAS_EXCHANGE_INITIAL),
            units=dict(PULMONARY_GAS_EXCHANGE_UNITS),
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
                ALVEOLAR_OXYGEN_TENSION,
                ALVEOLAR_CARBON_DIOXIDE_TENSION,
                PULMONARY_BLOOD_FLOW,
                MIXED_VENOUS_OXYGEN_CONTENT,
                MIXED_VENOUS_CARBON_DIOXIDE_CONTENT,
            }
        )

    def required_signal_units(self) -> Mapping[str, str]:
        return {
            ALVEOLAR_OXYGEN_TENSION: "Pa",
            ALVEOLAR_CARBON_DIOXIDE_TENSION: "Pa",
            PULMONARY_BLOOD_FLOW: "m3/s",
            MIXED_VENOUS_OXYGEN_CONTENT: "dimensionless",
            MIXED_VENOUS_CARBON_DIOXIDE_CONTENT: "dimensionless",
        }

    def provided_signals(self) -> frozenset[str]:
        return frozenset(
            {
                ARTERIAL_OXYGEN_CONTENT,
                ARTERIAL_CARBON_DIOXIDE_CONTENT,
                ARTERIAL_OXYGEN_SATURATION,
                ARTERIAL_OXYGEN_TENSION,
                ARTERIAL_CARBON_DIOXIDE_TENSION,
                OXYGEN_UPTAKE,
                CARBON_DIOXIDE_OUTPUT,
            }
        )

    def signal_units(self) -> Mapping[str, str]:
        return {
            ARTERIAL_OXYGEN_CONTENT: "dimensionless",
            ARTERIAL_CARBON_DIOXIDE_CONTENT: "dimensionless",
            ARTERIAL_OXYGEN_SATURATION: "dimensionless",
            ARTERIAL_OXYGEN_TENSION: "Pa",
            ARTERIAL_CARBON_DIOXIDE_TENSION: "Pa",
            OXYGEN_UPTAKE: "m3/s",
            CARBON_DIOXIDE_OUTPUT: "m3/s",
        }

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        oxygen = state.variables[CAPILLARY_OXYGEN]
        carbon_dioxide = state.variables[CAPILLARY_CARBON_DIOXIDE]

        flow = signals[PULMONARY_BLOOD_FLOW]
        venous_oxygen = signals[MIXED_VENOUS_OXYGEN_CONTENT]
        venous_carbon_dioxide = signals[MIXED_VENOUS_CARBON_DIOXIDE_CONTENT]

        shunt = p.require("shunt_fraction")
        perfusing = flow * (1.0 - shunt)
        shunted = flow * shunt

        capillary_o2, capillary_co2 = partial_pressures(oxygen, carbon_dioxide)

        uptake = p.require("k_O2") * (signals[ALVEOLAR_OXYGEN_TENSION] - capillary_o2)
        output = p.require("k_CO2") * (
            signals[ALVEOLAR_CARBON_DIOXIDE_TENSION] - capillary_co2
        )

        volume = p.require("q_0")
        arterial_oxygen = max(
            (perfusing * oxygen + shunted * venous_oxygen) / flow, 0.0
        )
        arterial_carbon_dioxide = max(
            (perfusing * carbon_dioxide + shunted * venous_carbon_dioxide) / flow,
            0.0,
        )
        arterial_o2_tension, arterial_co2_tension = partial_pressures(
            arterial_oxygen, arterial_carbon_dioxide
        )

        return OrganDerivatives(
            derivatives={
                CAPILLARY_OXYGEN: (perfusing * (venous_oxygen - oxygen) + uptake)
                / volume,
                CAPILLARY_CARBON_DIOXIDE: (
                    perfusing * (venous_carbon_dioxide - carbon_dioxide) + output
                )
                / volume,
            },
            signals={
                ARTERIAL_OXYGEN_CONTENT: arterial_oxygen,
                ARTERIAL_CARBON_DIOXIDE_CONTENT: arterial_carbon_dioxide,
                ARTERIAL_OXYGEN_SATURATION: oxygen_saturation(
                    arterial_o2_tension, arterial_co2_tension
                ),
                ARTERIAL_OXYGEN_TENSION: arterial_o2_tension,
                ARTERIAL_CARBON_DIOXIDE_TENSION: arterial_co2_tension,
                OXYGEN_UPTAKE: uptake,
                CARBON_DIOXIDE_OUTPUT: output,
            },
        )
