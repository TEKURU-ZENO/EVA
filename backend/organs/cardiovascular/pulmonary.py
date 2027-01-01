"""The pulmonary circulation: arteries, microvessels, veins.

The same seam shift as the systemic side, for the same reason: the
reference's `Pulmonary_arteries` submodel publishes both `P_AR`, which the
right ventricle reads, and `F_ARVR`, which needs the pulmonary venous
pressure, which needs the left atrial pulse, which needs the systemic
arterial pressure. `F_ARVR` is published here by the microvessels, whose
conductance governs it.

**Where the blood goes.** Unlike the systemic side, both ends of the
pulmonary capillary flow are pools, so it is declared as a transport: one
number the engine subtracts from the arterial volume and adds to the venous
volume, which cannot leak however the sign is written.

Note `Vis_norm`: the pulmonary capillary flow divides the *systemic*
viscosity by a normalisation constant declared in the pulmonary submodel. The
two constants are numerically equal (4.65 cP) and are kept separate because
the reference keeps them separate -- collapsing them would silently couple a
pulmonary result to a systemic parameter.

**Provenance.** Transcribed from the committed
`models/published/cardiovascular/MODEL2202160001_flat.xml`, by rule name:

    assignment Pulmonary_arteries__G_AR        -> PulmonaryArteries
    assignment Pulmonary_arteries__w_AR        -> PulmonaryArteries
    assignment Pulmonary_arteries__P_AR        -> PulmonaryArteries
    assignment Pulmonary_microvessels__Y_ARVR  -> PulmonaryMicrovessels
    assignment Pulmonary_arteries__F_ARVR      -> PulmonaryMicrovessels
    rate rule  Pulmonary_arteries__V_AR        -> split: transport (right
                                                  ventricle) + transport here
    rate rule  Pulmonary_veins__V_VR          -> split: transport here +
                                                  transport (left ventricle)
    assignment Pulmonary_veins__G_VR          -> PulmonaryVeins
    assignment Pulmonary_veins__P_VR          -> PulmonaryVeins
"""

from __future__ import annotations

from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.organs.cardiovascular import CITATION
from backend.organs.cardiovascular.functions import (
    mass_conductivity,
    mass_elasticity,
    mass_volume,
)
from backend.organs.cardiovascular.signals import (
    BLOOD_VISCOSITY,
    LEFT_ATRIAL_PULSE,
    PULMONARY_ARTERIAL_PRESSURE,
    PULMONARY_CAPILLARY_FLOW,
    PULMONARY_VENOUS_PRESSURE,
)
from backend.organs.cardiovascular.systemic import _Reproduced
from backend.simulation.core.capability import Capability
from backend.simulation.core.contracts import OrganDerivatives

__all__ = [
    "PULMONARY_ARTERY_PARAMETERS",
    "PULMONARY_MICROVESSEL_PARAMETERS",
    "PULMONARY_VEIN_PARAMETERS",
    "PulmonaryArteries",
    "PulmonaryMicrovessels",
    "PulmonaryVeins",
]

PULMONARY_ARTERIAL_ELASTANCE = "pulmonary_arterial_elastance"

PULMONARY_ARTERY_PARAMETERS = ParameterSet(
    values={
        "A_18": 40.0,
        "A_19": 0.02,
        "G_AR0": 0.125,
        "m": 70.0,
        "w_AR_nom": 139.2109752305482,
    },
    units={
        "A_18": "mL*s",
        "A_19": "mmHg*s/mL",
        "G_AR0": "mmHg/mL",
        "m": "kg",
        "w_AR_nom": "mL",
    },
    citation=CITATION,
)

PULMONARY_MICROVESSEL_PARAMETERS = ParameterSet(
    values={
        "A_13": 0.65,
        "A_14": 0.08265,
        "Y_ARVR0": 15.0,
        "Vis_norm": 4.65,
        "m": 70.0,
    },
    units={
        "A_13": "mL/mmHg",
        "A_14": "1/(s*mmHg)",
        "Y_ARVR0": "mL/(s*mmHg)",
        "Vis_norm": "cP",
        "m": "kg",
    },
    citation=CITATION,
)

PULMONARY_VEIN_PARAMETERS = ParameterSet(
    values={
        "A_11": 0.0325,
        "G_VR0": 0.0108,
        "P_0": 2.0,
        "m": 70.0,
        "w_VR": 305.82759541066423,
    },
    units={
        "A_11": "mL/mmHg",
        "G_VR0": "mmHg/mL",
        "P_0": "mmHg",
        "m": "kg",
        "w_VR": "mL",
    },
    citation=CITATION,
)


class PulmonaryArteries(_Reproduced):
    """Pulmonary arterial compartment: pressure and elastance."""

    name = "pulmonary_arteries"

    def required_pools(self) -> frozenset[str]:
        return frozenset({"pulmonary_arterial_volume", "heart_rate_drive"})

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def provided_signals(self) -> frozenset[str]:
        return frozenset({PULMONARY_ARTERIAL_PRESSURE, PULMONARY_ARTERIAL_ELASTANCE})

    def signal_units(self) -> Mapping[str, str]:
        return {
            PULMONARY_ARTERIAL_PRESSURE: "mmHg",
            PULMONARY_ARTERIAL_ELASTANCE: "mmHg/mL",
        }

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        mass = p.require("m")
        drive = inputs["heart_rate_drive"]
        elastance = mass_elasticity(
            p.require("G_AR0") + p.require("A_19") * drive, mass
        )
        unstressed = (
            p.require("w_AR_nom") - mass_volume(p.require("A_18"), mass) * drive
        )
        pressure = elastance * (inputs["pulmonary_arterial_volume"] - unstressed)
        return OrganDerivatives(
            derivatives={},
            signals={
                PULMONARY_ARTERIAL_PRESSURE: pressure,
                PULMONARY_ARTERIAL_ELASTANCE: elastance,
            },
        )


class PulmonaryMicrovessels(_Reproduced):
    """Pulmonary capillary bed: conductance, and the flow it carries."""

    name = "pulmonary_microvessels"

    def capabilities(self) -> frozenset[Capability]:
        return frozenset({Capability.TRANSPORT})

    def transported_pairs(self) -> frozenset[tuple[str, str]]:
        """Both ends are pools here, unlike the systemic capillary flow."""
        return frozenset({("pulmonary_arterial_volume", "pulmonary_venous_volume")})

    def required_pools(self) -> frozenset[str]:
        return frozenset({"heart_rate_drive", "oxygen_debt"})

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def required_signals(self) -> frozenset[str]:
        return frozenset(
            {
                PULMONARY_ARTERIAL_PRESSURE,
                PULMONARY_VENOUS_PRESSURE,
                BLOOD_VISCOSITY,
            }
        )

    def required_signal_units(self) -> Mapping[str, str]:
        return {
            PULMONARY_ARTERIAL_PRESSURE: "mmHg",
            PULMONARY_VENOUS_PRESSURE: "mmHg",
            BLOOD_VISCOSITY: "cP",
        }

    def provided_signals(self) -> frozenset[str]:
        return frozenset({PULMONARY_CAPILLARY_FLOW})

    def signal_units(self) -> Mapping[str, str]:
        return {PULMONARY_CAPILLARY_FLOW: "mL/s"}

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        conductance = mass_conductivity(
            (p.require("Y_ARVR0") - p.require("A_13") * inputs["heart_rate_drive"])
            + p.require("A_14") * inputs["oxygen_debt"],
            p.require("m"),
        )
        flow = (conductance / (signals[BLOOD_VISCOSITY] / p.require("Vis_norm"))) * (
            signals[PULMONARY_ARTERIAL_PRESSURE] - signals[PULMONARY_VENOUS_PRESSURE]
        )
        return OrganDerivatives(
            derivatives={},
            transport={("pulmonary_arterial_volume", "pulmonary_venous_volume"): flow},
            signals={PULMONARY_CAPILLARY_FLOW: flow},
        )


class PulmonaryVeins(_Reproduced):
    """Pulmonary venous compartment: pressure, with the left atrial pulse on top."""

    name = "pulmonary_veins"

    def required_pools(self) -> frozenset[str]:
        return frozenset({"pulmonary_venous_volume", "heart_rate_drive"})

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def required_signals(self) -> frozenset[str]:
        return frozenset({LEFT_ATRIAL_PULSE})

    def required_signal_units(self) -> Mapping[str, str]:
        return {LEFT_ATRIAL_PULSE: "mmHg"}

    def provided_signals(self) -> frozenset[str]:
        return frozenset({PULMONARY_VENOUS_PRESSURE})

    def signal_units(self) -> Mapping[str, str]:
        return {PULMONARY_VENOUS_PRESSURE: "mmHg"}

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        elastance = mass_elasticity(
            p.require("G_VR0") + p.require("A_11") * inputs["heart_rate_drive"],
            p.require("m"),
        )
        pressure = (
            p.require("P_0")
            + signals[LEFT_ATRIAL_PULSE]
            + elastance * (inputs["pulmonary_venous_volume"] - p.require("w_VR"))
        )
        return OrganDerivatives(
            derivatives={},
            signals={PULMONARY_VENOUS_PRESSURE: pressure},
        )
