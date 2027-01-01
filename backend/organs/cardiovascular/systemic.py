"""The systemic circulation: arteries, microvessels, veins.

Three modules where the reference has three submodels, but the seam between
them is drawn in a different place, and for a stated reason.

The reference's `Systemic_arteries` publishes both `P_AL`, which the whole
upstream of the model reads, and `F_ALVL`, the capillary flow, which needs the
venous pressure -- and the venous pressure needs the right atrial pulse, which
needs `P_AL`. Variable by variable that is acyclic. Module by module it is a
cycle, and EVA orders modules. So `F_ALVL` is published by the microvessels,
whose conductance `Y_ALVL` already governs it, and the arteries publish only
what nothing downstream feeds. The equation is unchanged; what moved is which
module owns it, and `research/literature/cardiovascular_equation_traceability.csv`
records the
move rule by rule.

**Where the blood goes.** `V_AL` gains the aortic flow as a transport from the
left ventricle and loses the capillary flow as a plain flux, because the
systemic venous volume is not a pool: the reference closes the blood volume
algebraically, `V_VL = V - V_AL - V_AR - V_HL - V_HR - V_VR`. The asymmetry in
these declarations is that algebraic closure, made visible.

**Provenance.** Transcribed from the committed
`models/published/cardiovascular/MODEL2202160001_flat.xml`, by rule name:

    assignment Systemic_arteries__G_AL          -> SystemicArteries
    assignment Systemic_arteries__w_AL          -> SystemicArteries
    assignment Systemic_arteries__P_AL          -> SystemicArteries
    assignment Systemic_arteries__psi_AT1_ALVL  -> SystemicArteries
    assignment Systemic_arteries__Vis           -> SystemicArteries
    assignment Systemic_microvessels__Y_ALVL    -> SystemicMicrovessels
    assignment Systemic_arteries__F_ALVL        -> SystemicMicrovessels
    rate rule  Systemic_arteries__V_AL          -> split: transport (left
                                                   ventricle) + flux here
    assignment Systemic_veins__G_VL             -> SystemicVeins
    assignment Systemic_veins__V_VL             -> SystemicVeins
    assignment Systemic_veins__P_VL             -> SystemicVeins
"""

from __future__ import annotations

import math
from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.organs.cardiovascular import CITATION
from backend.organs.cardiovascular.functions import (
    mass_conductivity,
    mass_elasticity,
    mass_volume,
)
from backend.organs.cardiovascular.signals import (
    AT1_VASOCONSTRICTION,
    BLOOD_VISCOSITY,
    RIGHT_ATRIAL_PULSE,
    SYSTEMIC_ARTERIAL_PRESSURE,
    SYSTEMIC_CAPILLARY_FLOW,
    SYSTEMIC_VENOUS_PRESSURE,
    TOTAL_BLOOD_VOLUME,
)
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.core.evidence import EvidenceTier

__all__ = [
    "SYSTEMIC_ARTERY_PARAMETERS",
    "SYSTEMIC_MICROVESSEL_PARAMETERS",
    "SYSTEMIC_VEIN_PARAMETERS",
    "SystemicArteries",
    "SystemicMicrovessels",
    "SystemicVeins",
]

#: Published by the arteries and read by the microvessels, the pulmonary
#: microvessels and the glomerulus. The reference's `Systemic_arteries__Vis`
#: and `Glomerular_filtration__Vis` are the same rule written twice.
SYSTEMIC_ARTERIAL_ELASTANCE = "systemic_arterial_elastance"
SYSTEMIC_VENOUS_VOLUME = "systemic_venous_volume"
#: Frozen at 40% in this encoding. Published rather than copied into the
#: glomerulus as a parameter so that one module says what it is.
HAEMATOCRIT = "haematocrit"

SYSTEMIC_ARTERY_PARAMETERS = ParameterSet(
    values={
        "A_8": 45.0,
        "A_9": 0.07,
        "A_AT1_ALVL": 1.7323,
        "B_AT1_ALVL": 0.0032,
        "C_AT1_ALVL": 0.217,
        "G_AL0": 0.65,
        "Hct": 40.0,
        "m": 70.0,
        "w_AL_nom": 573.8208491210402,
    },
    units={
        "A_8": "mL*s",
        "A_9": "mmHg*s/mL",
        "A_AT1_ALVL": "dimensionless",
        "B_AT1_ALVL": "dimensionless",
        "C_AT1_ALVL": "dimensionless",
        "G_AL0": "mmHg/mL",
        "Hct": "%",
        "m": "kg",
        "w_AL_nom": "mL",
    },
    citation=CITATION,
)

SYSTEMIC_MICROVESSEL_PARAMETERS = ParameterSet(
    values={
        "A_3": 0.1,
        "A_4": 0.031537,
        "Y_ALVL0": 1.363,
        "Vis_norm": 4.65,
        "m": 70.0,
    },
    units={
        "A_3": "mL/mmHg",
        "A_4": "1/(s*mmHg)",
        "Y_ALVL0": "mL/(s*mmHg)",
        "Vis_norm": "cP",
        "m": "kg",
    },
    citation=CITATION,
)

SYSTEMIC_VEIN_PARAMETERS = ParameterSet(
    values={
        "A_11": 0.0325,
        "G_VL0": 0.0112,
        "P_0": 2.0,
        "m": 70.0,
        "w_VL": 3443.8952060518886,
    },
    units={
        "A_11": "mL/mmHg",
        "G_VL0": "mmHg/mL",
        "P_0": "mmHg",
        "m": "kg",
        "w_VL": "mL",
    },
    citation=CITATION,
)


class _Reproduced(OrganSimulator):
    """Shared standing: a partition of a non-curated published encoding."""

    def evidence(self) -> EvidenceTier:
        """Reproduced -- of the encoding, which is not the same as the paper.

        The partitioned system reproduces the monolithic
        `MODEL2202160001_flat.xml` pointwise. That file is NON_CURATED in
        BioModels, so nothing here is evidence that the encoding reproduces
        Kutumova 2021. `EvidenceTier` has no rung for "reproduces an
        unchecked encoding", and inventing one for this work package would
        be a change to the registry made to flatter one result; the
        manifest's `curation_status` is where a reader finds out.
        """
        return EvidenceTier.REPRODUCED

    def initial_state(self) -> OrganState:
        """No state of its own: these compartments' volumes are pools."""
        return OrganState(variables={}, units={})

    def get_outputs(self) -> Mapping[str, float]:
        return {}

    def validate(self) -> None:
        return None


class SystemicArteries(_Reproduced):
    """Aortic compartment: pressure, elastance, viscosity, AT1 tone."""

    name = "systemic_arteries"

    def required_pools(self) -> frozenset[str]:
        return frozenset(
            {
                "systemic_arterial_volume",
                "heart_rate_drive",
                "at1_bound_angiotensin_ii",
            }
        )

    def contributed_pools(self) -> frozenset[str]:
        """None. The aortic inflow is the left ventricle's transport and the
        capillary outflow is the microvessels' flux; this module is the
        compartment's *constitutive law*, not its mass balance."""
        return frozenset()

    def provided_signals(self) -> frozenset[str]:
        return frozenset(
            {
                SYSTEMIC_ARTERIAL_PRESSURE,
                SYSTEMIC_ARTERIAL_ELASTANCE,
                BLOOD_VISCOSITY,
                AT1_VASOCONSTRICTION,
                HAEMATOCRIT,
            }
        )

    def signal_units(self) -> Mapping[str, str]:
        return {
            SYSTEMIC_ARTERIAL_PRESSURE: "mmHg",
            SYSTEMIC_ARTERIAL_ELASTANCE: "mmHg/mL",
            BLOOD_VISCOSITY: "cP",
            AT1_VASOCONSTRICTION: "dimensionless",
            HAEMATOCRIT: "%",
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
        at1 = inputs["at1_bound_angiotensin_ii"]
        haematocrit = p.require("Hct")

        elastance = mass_elasticity(p.require("G_AL0") + p.require("A_9") * drive, mass)
        unstressed = p.require("w_AL_nom") - mass_volume(p.require("A_8"), mass) * drive
        pressure = elastance * (inputs["systemic_arterial_volume"] - unstressed)
        viscosity = 1.23 * (1.0 - haematocrit / 99.0) ** (
            -1.7 - 9.86 * math.exp(-0.0607 * haematocrit)
        )
        tone = (
            p.require("A_AT1_ALVL")
            + p.require("B_AT1_ALVL") * at1
            - p.require("C_AT1_ALVL") / at1
        )

        return OrganDerivatives(
            derivatives={},
            signals={
                SYSTEMIC_ARTERIAL_PRESSURE: pressure,
                SYSTEMIC_ARTERIAL_ELASTANCE: elastance,
                BLOOD_VISCOSITY: viscosity,
                AT1_VASOCONSTRICTION: tone,
                HAEMATOCRIT: haematocrit,
            },
        )


class SystemicMicrovessels(_Reproduced):
    """Systemic capillary bed: conductance, and the flow it carries."""

    name = "systemic_microvessels"

    def required_pools(self) -> frozenset[str]:
        return frozenset({"heart_rate_drive", "oxygen_debt"})

    def contributed_pools(self) -> frozenset[str]:
        """The arterial volume, which this flow drains.

        A flux rather than a transport because the other end -- the systemic
        venous volume -- is not a pool. See this module's own docstring and
        `backend.simulation.coupling.circulation`.
        """
        return frozenset({"systemic_arterial_volume"})

    def required_signals(self) -> frozenset[str]:
        return frozenset(
            {
                SYSTEMIC_ARTERIAL_PRESSURE,
                SYSTEMIC_VENOUS_PRESSURE,
                BLOOD_VISCOSITY,
                AT1_VASOCONSTRICTION,
            }
        )

    def required_signal_units(self) -> Mapping[str, str]:
        return {
            SYSTEMIC_ARTERIAL_PRESSURE: "mmHg",
            SYSTEMIC_VENOUS_PRESSURE: "mmHg",
            BLOOD_VISCOSITY: "cP",
            AT1_VASOCONSTRICTION: "dimensionless",
        }

    def provided_signals(self) -> frozenset[str]:
        return frozenset({SYSTEMIC_CAPILLARY_FLOW})

    def signal_units(self) -> Mapping[str, str]:
        return {SYSTEMIC_CAPILLARY_FLOW: "mL/s"}

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        conductance = mass_conductivity(
            (p.require("Y_ALVL0") - p.require("A_3") * inputs["heart_rate_drive"])
            + p.require("A_4") * inputs["oxygen_debt"],
            p.require("m"),
        )
        flow = (
            (conductance / (signals[BLOOD_VISCOSITY] / p.require("Vis_norm")))
            * (1.0 / signals[AT1_VASOCONSTRICTION])
            * (signals[SYSTEMIC_ARTERIAL_PRESSURE] - signals[SYSTEMIC_VENOUS_PRESSURE])
        )
        return OrganDerivatives(
            derivatives={},
            fluxes={"systemic_arterial_volume": -flow},
            signals={SYSTEMIC_CAPILLARY_FLOW: flow},
        )


class SystemicVeins(_Reproduced):
    """Systemic venous reservoir: the algebraic remainder of the blood volume."""

    name = "systemic_veins"

    def required_pools(self) -> frozenset[str]:
        return frozenset(
            {
                "heart_rate_drive",
                "systemic_arterial_volume",
                "pulmonary_arterial_volume",
                "pulmonary_venous_volume",
                "left_ventricular_volume",
                "right_ventricular_volume",
            }
        )

    def contributed_pools(self) -> frozenset[str]:
        """None: this compartment has no volume of its own to balance."""
        return frozenset()

    def required_signals(self) -> frozenset[str]:
        return frozenset({RIGHT_ATRIAL_PULSE, TOTAL_BLOOD_VOLUME})

    def required_signal_units(self) -> Mapping[str, str]:
        return {RIGHT_ATRIAL_PULSE: "mmHg", TOTAL_BLOOD_VOLUME: "mL"}

    def provided_signals(self) -> frozenset[str]:
        return frozenset({SYSTEMIC_VENOUS_PRESSURE, SYSTEMIC_VENOUS_VOLUME})

    def signal_units(self) -> Mapping[str, str]:
        return {SYSTEMIC_VENOUS_PRESSURE: "mmHg", SYSTEMIC_VENOUS_VOLUME: "mL"}

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        elastance = mass_elasticity(
            p.require("G_VL0") + p.require("A_11") * inputs["heart_rate_drive"],
            p.require("m"),
        )
        # The reference's own subtraction order, term for term. Reordering it
        # is a different sum in floating point, and the equivalence claim is
        # pointwise.
        volume = (
            signals[TOTAL_BLOOD_VOLUME]
            - inputs["systemic_arterial_volume"]
            - inputs["pulmonary_arterial_volume"]
            - inputs["left_ventricular_volume"]
            - inputs["right_ventricular_volume"]
            - inputs["pulmonary_venous_volume"]
        )
        pressure = (
            p.require("P_0")
            + signals[RIGHT_ATRIAL_PULSE]
            + elastance * (volume - p.require("w_VL"))
        )
        return OrganDerivatives(
            derivatives={},
            signals={
                SYSTEMIC_VENOUS_PRESSURE: pressure,
                SYSTEMIC_VENOUS_VOLUME: volume,
            },
        )
