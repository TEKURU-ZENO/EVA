"""The ventricles: the only modules in EVA that beat.

Each ventricle is a pressure-volume compartment with two valves, a
Frank-Starling stroke volume, and a cycle driven by events rather than by a
clock the author chose. That last part is why this work package needed
contract V2's events at all: the moment a valve shuts is decided by the
solution -- the ventricular volume falling past the end-systolic volume set at
the *start* of that beat -- and nothing knows it in advance.

**Ten events, four of which matter.** The reference declares ten. Four change
the dynamics:

    math_event_0  the aortic valve shuts      -> LeftVentricle.aortic_valve_shuts
    math_event_3  a new beat starts           -> LeftVentricle.beat
    math_event    the pulmonary valve shuts   -> RightVentricle.pulmonary_valve_shuts
    math_event_3_1 the right beat starts      -> RightVentricle.beat

The remaining six write variables that no equation in the model reads:
`F_VRHL_ep`, `F_VRHL_ap`, `F_HLAL_p`, `F_VLHR_ep`, `F_VLHR_ap`, `F_HRAR_p`.
They are recorders -- the flow through a valve at the instant it opens, at the
atrial kick, and at the start of systole. They are reproduced here anyway,
because leaving them out would make the partition agree with the reference on
a smaller model than the reference is. Two of them, `F_HLAL_p` and
`F_HRAR_p`, are exactly the gated peak flows the reference's manifest excludes
from any pointwise criterion: they read either zero or a full value, so a
sample landing either side of a valve transition flips them.

**Both beats are timed by the left ventricle.** `math_event_3_1` triggers on
`Right_ventricle__Cycle_Time >= Left_ventricle__Cycle_Length` -- the right
ventricle keeps its own clock but is paced by the left ventricle's cycle
length. That is the encoding's wiring, and it is why `cardiac_cycle_length` is
one pool rather than two.

**Provenance.** Transcribed from the committed
`models/published/cardiovascular/MODEL2202160001_flat.xml`. Every rate rule,
assignment rule and event assignment of `Left_ventricle` and
`Right_ventricle` appears here, less `LA_PULSE` and `RA_PULSE`, which moved to
`atria.py` for the reason given there. The rule-by-rule map is in
`research/literature/cardiovascular_equation_traceability.csv`, generated
from the file by `scripts/build_traceability.py`.
"""

from __future__ import annotations

from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.organs.cardiovascular import CITATION
from backend.organs.cardiovascular.functions import (
    mass_conductivity,
    mass_elasticity,
    sigm,
    valve,
)
from backend.organs.cardiovascular.signals import (
    CARDIAC_OUTPUT,
    LEFT_VENTRICULAR_PRESSURE,
    MEAN_ARTERIAL_PRESSURE,
    PULMONARY_ARTERIAL_PRESSURE,
    PULMONARY_VENOUS_PRESSURE,
    RIGHT_VENTRICULAR_PRESSURE,
    SYSTEMIC_ARTERIAL_PRESSURE,
    SYSTEMIC_VENOUS_PRESSURE,
    SYSTOLE,
    VENTRICULAR_CONTRACTILITY_DRIVE,
)
from backend.organs.cardiovascular.systemic import _Reproduced
from backend.simulation.core.capability import Capability
from backend.simulation.core.contracts import OrganDerivatives
from backend.simulation.core.events import EventEffect, StateEvent

__all__ = [
    "LEFT_VENTRICLE_PARAMETERS",
    "RIGHT_VENTRICLE_PARAMETERS",
    "LeftVentricle",
    "RightVentricle",
]

# -- signals these modules publish --------------------------------------
LEFT_DIASTOLIC_PRESSURE = "left_ventricular_diastolic_pressure"
LEFT_CONTRACTILITY = "left_ventricular_contractility"
LEFT_EXPECTED_SYSTOLE = "left_expected_systole"
LEFT_SYSTOLE_MISMATCH = "left_systole_mismatch"
LEFT_MITRAL_CONDUCTANCE = "mitral_conductance"
MITRAL_FLOW = "mitral_flow"
AORTIC_FLOW = "aortic_flow"
HEART_RATE = "heart_rate"
TOTAL_PERIPHERAL_RESISTANCE = "total_peripheral_resistance"
EJECTION_FRACTION = "left_ejection_fraction"

RIGHT_DIASTOLIC_PRESSURE = "right_ventricular_diastolic_pressure"
RIGHT_CONTRACTILITY = "right_ventricular_contractility"
RIGHT_EXPECTED_SYSTOLE = "right_expected_systole"
RIGHT_SYSTOLE_MISMATCH = "right_systole_mismatch"
RIGHT_TRICUSPID_CONDUCTANCE = "tricuspid_conductance"
TRICUSPID_FLOW = "tricuspid_flow"
PULMONARY_VALVE_FLOW = "pulmonary_valve_flow"

LEFT_VENTRICLE_PARAMETERS = ParameterSet(
    values={
        "A_16": 3.3,
        "A_5": 22.0,
        "FS_threshold": 20.0,
        "G_HL": 0.0824,
        "K_HLAL": 0.0,
        "K_L0": 0.55,
        "K_VRHL": 0.0,
        "SV_max": 200.0,
        "Y_HLAL": 7.0,
        "Y_VRHL0": 57.0,
        "m": 70.0,
        "w_HL": 0.0,
    },
    units={
        "A_16": "mL/(s*mmHg^2)",
        "A_5": "s/mmHg",
        "FS_threshold": "mL",
        "G_HL": "mmHg/mL",
        "K_HLAL": "dimensionless",
        "K_L0": "dimensionless",
        "K_VRHL": "dimensionless",
        "SV_max": "mL",
        "Y_HLAL": "mL/(s*mmHg)",
        "Y_VRHL0": "mL/(s*mmHg)",
        "m": "kg",
        "w_HL": "mL",
    },
    citation=CITATION,
)

RIGHT_VENTRICLE_PARAMETERS = ParameterSet(
    values={
        "A_10": 0.8,
        "A_15": 22.0,
        "A_6": 3.3,
        "A_7": 4.0,
        "FS_threshold": 20.0,
        "G_HR": 0.0471,
        "K_HRAR": 0.0,
        "K_R0": 0.55,
        "K_VLHR": 0.0,
        "RO_20": 4.2,
        "SV_max": 200.0,
        "Y_HRAR": 57.0,
        "Y_VLHR0": 90.0,
        "m": 70.0,
        "w_HR": 0.0,
    },
    units={
        "A_10": "mL/(s*mmHg^2)",
        "A_15": "1/(s*mmHg)",
        "A_6": "mL/(s*mmHg^2)",
        "A_7": "1/mmHg",
        "FS_threshold": "mL",
        "G_HR": "mmHg/mL",
        "K_HRAR": "dimensionless",
        "K_R0": "dimensionless",
        "K_VLHR": "dimensionless",
        "RO_20": "mL/s",
        "SV_max": "mL",
        "Y_HRAR": "mL/(s*mmHg)",
        "Y_VLHR0": "mL/(s*mmHg)",
        "m": "kg",
        "w_HR": "mL",
    },
    citation=CITATION,
)

#: The reference's starting values for the variables its events mutate.
#: They are SBML parameters there, not states, which is the same thing in
#: another notation: nothing integrates them and an event assigns them.
LEFT_VENTRICLE_INITIAL = {
    "P_HL_S": 134.95074497442215,
    "V_HL_KD": 100.4977884963808,
    "V_HL_KS": 37.97135381283031,
    "SV": 62.5264346835505,
    "P_S": 114.17881842576315,
    "P_D": 77.95181325183808,
    "Systole_Length_L_Exp": 0.26419982493335753,
    "F_HLAL_p": 405.5433473883386,
    "F_VRHL_ap": 286.819758076907,
    "F_VRHL_ep": 673.2093662771865,
}
LEFT_VENTRICLE_UNITS = {
    "P_HL_S": "mmHg",
    "V_HL_KD": "mL",
    "V_HL_KS": "mL",
    "SV": "mL",
    "P_S": "mmHg",
    "P_D": "mmHg",
    "Systole_Length_L_Exp": "s",
    "F_HLAL_p": "mL/s",
    "F_VRHL_ap": "mL/s",
    "F_VRHL_ep": "mL/s",
}

RIGHT_VENTRICLE_INITIAL = {
    "P_HR_S": 20.95583287962517,
    "V_HR_KD": 100.49777820678004,
    "V_HR_KS": 37.97135301366939,
    "Systole_Length_R_Exp": 0.26419982493335753,
    "P_AR_S": 18.564695127779643,
    "P_AR_D": 12.082502181850268,
    "F_HRAR_p": 514.084203026403,
    "F_VLHR_ap": 358.62569727719415,
    "F_VLHR_ep": 494.3659227703224,
}
RIGHT_VENTRICLE_UNITS = {
    "P_HR_S": "mmHg",
    "V_HR_KD": "mL",
    "V_HR_KS": "mL",
    "Systole_Length_R_Exp": "s",
    "P_AR_S": "mmHg",
    "P_AR_D": "mmHg",
    "F_HRAR_p": "mL/s",
    "F_VLHR_ap": "mL/s",
    "F_VLHR_ep": "mL/s",
}


def _frank_starling(volume: float, contractility: float, p: ParameterSet) -> float:
    """Stroke volume from end-diastolic volume. The difference of two sigmoids.

    Shared by both ventricles because the encoding gives them the same body
    with different parameter values -- and `SV_max` and `FS_threshold` are in
    fact equal in both, which is a fact about this parameterisation and not
    something the equation requires.
    """
    threshold = p.require("FS_threshold")
    return (
        contractility
        * p.require("SV_max")
        * (
            sigm(0.03 * (volume - threshold - 80.0))
            - sigm(0.03 * (volume - threshold - 260.0))
        )
    )


def _systole_length(drive: float, contractility: float) -> float:
    """How long the next systole is expected to last, in seconds.

    `0.25 / H + 0.2 * (1 - K)`: shorter as the heart drive rises, longer as
    contractility falls. Written out in both ventricles' beat events in the
    encoding, twice each -- once for `Systole_Length_*_Exp` and once for
    `Systole_Length_*` -- so it is one function here.
    """
    return 0.25 / drive + 0.2 * (1.0 - contractility)


class LeftVentricle(_Reproduced):
    """Left ventricle: mitral inflow, aortic outflow, and the pacing beat."""

    name = "left_ventricle"

    def capabilities(self) -> frozenset[Capability]:
        return frozenset({Capability.TRANSPORT, Capability.STATE_EVENTS})

    # -- interface ---------------------------------------------------------

    def required_pools(self) -> frozenset[str]:
        return frozenset(
            {
                "left_ventricular_volume",
                "heart_rate_drive",
                "cardiac_cycle_length",
                "left_cycle_time",
                "left_systole",
                "left_systole_length",
            }
        )

    def contributed_pools(self) -> frozenset[str]:
        """The cardiac clock and the beat's discrete state.

        `left_cycle_time` advances at one second per second; the other three
        have zero derivative and move only when `beat` or
        `aortic_valve_shuts` fires. They are declared here because a module
        may only set a pool at an event if it contributes to it, and these
        are the pools this ventricle's events own.
        """
        return frozenset(
            {
                "left_cycle_time",
                "left_systole",
                "left_systole_length",
                "cardiac_cycle_length",
            }
        )

    def transported_pairs(self) -> frozenset[tuple[str, str]]:
        return frozenset(
            {
                ("pulmonary_venous_volume", "left_ventricular_volume"),
                ("left_ventricular_volume", "systemic_arterial_volume"),
            }
        )

    def required_signals(self) -> frozenset[str]:
        return frozenset(
            {
                PULMONARY_VENOUS_PRESSURE,
                SYSTEMIC_ARTERIAL_PRESSURE,
                SYSTOLE,
                VENTRICULAR_CONTRACTILITY_DRIVE,
            }
        )

    def required_signal_units(self) -> Mapping[str, str]:
        return {
            PULMONARY_VENOUS_PRESSURE: "mmHg",
            SYSTEMIC_ARTERIAL_PRESSURE: "mmHg",
            SYSTOLE: "dimensionless",
            VENTRICULAR_CONTRACTILITY_DRIVE: "dimensionless",
        }

    def provided_signals(self) -> frozenset[str]:
        return frozenset(
            {
                LEFT_VENTRICULAR_PRESSURE,
                LEFT_DIASTOLIC_PRESSURE,
                LEFT_CONTRACTILITY,
                LEFT_EXPECTED_SYSTOLE,
                LEFT_SYSTOLE_MISMATCH,
                LEFT_MITRAL_CONDUCTANCE,
                MITRAL_FLOW,
                AORTIC_FLOW,
                HEART_RATE,
                CARDIAC_OUTPUT,
                MEAN_ARTERIAL_PRESSURE,
                TOTAL_PERIPHERAL_RESISTANCE,
                EJECTION_FRACTION,
            }
        )

    def signal_units(self) -> Mapping[str, str]:
        return {
            LEFT_VENTRICULAR_PRESSURE: "mmHg",
            LEFT_DIASTOLIC_PRESSURE: "mmHg",
            LEFT_CONTRACTILITY: "dimensionless",
            LEFT_EXPECTED_SYSTOLE: "dimensionless",
            LEFT_SYSTOLE_MISMATCH: "dimensionless",
            LEFT_MITRAL_CONDUCTANCE: "mL/(s*mmHg)",
            MITRAL_FLOW: "mL/s",
            AORTIC_FLOW: "mL/s",
            HEART_RATE: "1/min",
            CARDIAC_OUTPUT: "L/min",
            MEAN_ARTERIAL_PRESSURE: "mmHg",
            TOTAL_PERIPHERAL_RESISTANCE: "mmHg*min/L",
            EJECTION_FRACTION: "%",
        }

    def initial_state(self) -> OrganState:
        return OrganState(
            variables=dict(LEFT_VENTRICLE_INITIAL), units=dict(LEFT_VENTRICLE_UNITS)
        )

    # -- dynamics ----------------------------------------------------------

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        mass = p.require("m")
        v = state.variables

        volume = inputs["left_ventricular_volume"]
        in_systole = inputs["left_systole"]
        cycle_time = inputs["left_cycle_time"]
        cycle_length = inputs["cardiac_cycle_length"]
        systole = signals[SYSTOLE]
        arterial = signals[SYSTEMIC_ARTERIAL_PRESSURE]
        venous = signals[PULMONARY_VENOUS_PRESSURE]

        diastolic = mass_elasticity(p.require("G_HL"), mass) * (
            volume - p.require("w_HL")
        )
        pressure = (
            (systole - in_systole) * arterial
            + (1.0 - systole) * diastolic
            + v["P_HL_S"] * in_systole
        )
        expected = 0.0 if cycle_time >= v["Systole_Length_L_Exp"] else 1.0
        mismatch = in_systole - expected

        contractility = p.require("K_L0") + 0.25 * signals[
            VENTRICULAR_CONTRACTILITY_DRIVE
        ] * (
            sigm(20.0 * (p.require("K_L0") - 0.4))
            - sigm(20.0 * (p.require("K_L0") - 0.7))
        )
        mitral_conductance = mass_conductivity(
            p.require("Y_VRHL0") + p.require("A_16") * venous, mass
        )
        mitral = valve(venous, pressure, p.require("K_VRHL"), mitral_conductance)
        aortic = valve(
            pressure,
            arterial,
            p.require("K_HLAL"),
            mass_conductivity(p.require("Y_HLAL"), mass),
        )

        heart_rate = 60.0 / cycle_length
        cardiac_output = v["SV"] * heart_rate / 1000.0
        mean_pressure = (v["P_S"] + 2.0 * v["P_D"]) / 3.0

        return OrganDerivatives(
            derivatives={
                "P_HL_S": p.require("A_5") * mismatch,
                # The nine below are set by events and by nothing else.
                "V_HL_KD": 0.0,
                "V_HL_KS": 0.0,
                "SV": 0.0,
                "P_S": 0.0,
                "P_D": 0.0,
                "Systole_Length_L_Exp": 0.0,
                "F_HLAL_p": 0.0,
                "F_VRHL_ap": 0.0,
                "F_VRHL_ep": 0.0,
            },
            fluxes={
                # The clock, and the three pools whose only motion is at an
                # event. Declared as zero rather than omitted so the engine's
                # wiring check sees the whole of what this module touches.
                "left_cycle_time": 1.0,
                "left_systole": 0.0,
                "left_systole_length": 0.0,
                "cardiac_cycle_length": 0.0,
            },
            transport={
                ("pulmonary_venous_volume", "left_ventricular_volume"): mitral,
                ("left_ventricular_volume", "systemic_arterial_volume"): aortic,
            },
            signals={
                LEFT_VENTRICULAR_PRESSURE: pressure,
                LEFT_DIASTOLIC_PRESSURE: diastolic,
                LEFT_CONTRACTILITY: contractility,
                LEFT_EXPECTED_SYSTOLE: expected,
                LEFT_SYSTOLE_MISMATCH: mismatch,
                LEFT_MITRAL_CONDUCTANCE: mitral_conductance,
                MITRAL_FLOW: mitral,
                AORTIC_FLOW: aortic,
                HEART_RATE: heart_rate,
                CARDIAC_OUTPUT: cardiac_output,
                MEAN_ARTERIAL_PRESSURE: mean_pressure,
                TOTAL_PERIPHERAL_RESISTANCE: mean_pressure / cardiac_output,
                EJECTION_FRACTION: (v["SV"] / v["V_HL_KD"]) * 100.0,
            },
        )

    # -- events ------------------------------------------------------------

    def events(self) -> tuple[StateEvent, ...]:
        return (
            StateEvent(
                name="beat",
                reproduces="math_event_3",
                trigger=lambda t, pools, state, signals: (
                    pools["left_cycle_time"] - pools["cardiac_cycle_length"]
                ),
                direction=1.0,
                terminal=True,
                note=(
                    "the cycle clock reaches the cycle length: a new beat "
                    "starts, which sets the stroke volume, the end-systolic "
                    "target and the next cycle length"
                ),
            ),
            StateEvent(
                name="aortic_valve_shuts",
                reproduces="math_event_0",
                trigger=self._end_of_systole,
                direction=1.0,
                terminal=True,
                note=(
                    "the ventricular volume falls past the end-systolic "
                    "target set at the start of this beat, while in systole"
                ),
            ),
            StateEvent(
                name="mitral_valve_opens",
                reproduces="math_event_4",
                trigger=lambda t, pools, state, signals: (
                    signals[PULMONARY_VENOUS_PRESSURE]
                    - signals[LEFT_VENTRICULAR_PRESSURE]
                ),
                direction=1.0,
                terminal=True,
                note=(
                    "the pulmonary venous pressure rises past the "
                    "ventricular pressure; records the inflow at that "
                    "instant, which no equation reads"
                ),
            ),
            StateEvent(
                name="atrial_kick",
                reproduces="math_event_5",
                trigger=lambda t, pools, state, signals: (
                    pools["left_cycle_time"]
                    - (
                        pools["cardiac_cycle_length"]
                        - 0.2
                        * (pools["cardiac_cycle_length"] - pools["left_systole_length"])
                    )
                ),
                direction=1.0,
                terminal=True,
                note=(
                    "the atrial contraction begins; records the inflow at "
                    "that instant, which no equation reads"
                ),
            ),
            StateEvent(
                name="peak_aortic_flow",
                reproduces="math_event_8",
                trigger=lambda t, pools, state, signals: signals[SYSTOLE] - 0.5,
                direction=1.0,
                terminal=True,
                note=(
                    "either ventricle enters systole; records the aortic "
                    "flow, which no equation reads and which the reference's "
                    "manifest excludes from any pointwise criterion"
                ),
            ),
        )

    @staticmethod
    def _end_of_systole(
        t: float,
        pools: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> float:
        """`V_HL < V_HL_KS and Systole_L == 1`, as something with a root.

        The encoding's trigger is a conjunction. Out of systole it is false
        whatever the volume does, so the function returns a constant negative
        rather than the volume difference: a root-finder handed the
        difference would find the crossing again during filling, when the
        encoding's trigger is false.
        """
        if pools["left_systole"] < 0.5:
            return -1.0
        return state.variables["V_HL_KS"] - pools["left_ventricular_volume"]

    def apply_event(
        self,
        name: str,
        t: float,
        pools: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> EventEffect:
        p = self.parameters
        volume = pools["left_ventricular_volume"]

        if name == "beat":
            drive = pools["heart_rate_drive"]
            contractility = signals[LEFT_CONTRACTILITY]
            stroke = _frank_starling(volume, contractility, p)
            length = _systole_length(drive, contractility)
            return EventEffect(
                state={
                    "V_HL_KD": volume,
                    "V_HL_KS": volume - stroke,
                    "SV": stroke,
                    "Systole_Length_L_Exp": length,
                    "P_D": signals[SYSTEMIC_ARTERIAL_PRESSURE],
                },
                pools={
                    "left_cycle_time": 0.0,
                    "left_systole": 1.0,
                    "left_systole_length": length,
                    "cardiac_cycle_length": 1.0 / drive,
                },
            )
        if name == "aortic_valve_shuts":
            return EventEffect(
                state={"P_S": signals[SYSTEMIC_ARTERIAL_PRESSURE]},
                pools={
                    "left_systole": 0.0,
                    "left_systole_length": pools["left_cycle_time"],
                },
            )
        if name == "mitral_valve_opens":
            return EventEffect(state={"F_VRHL_ep": signals[MITRAL_FLOW]})
        if name == "atrial_kick":
            return EventEffect(state={"F_VRHL_ap": signals[MITRAL_FLOW]})
        if name == "peak_aortic_flow":
            return EventEffect(state={"F_HLAL_p": signals[AORTIC_FLOW]})
        raise AssertionError(f"{self.name}: no such event {name!r}")


class RightVentricle(_Reproduced):
    """Right ventricle: tricuspid inflow, pulmonary outflow, paced by the left."""

    name = "right_ventricle"

    def capabilities(self) -> frozenset[Capability]:
        return frozenset({Capability.TRANSPORT, Capability.STATE_EVENTS})

    def required_pools(self) -> frozenset[str]:
        return frozenset(
            {
                "right_ventricular_volume",
                "heart_rate_drive",
                "cardiac_cycle_length",
                "right_cycle_time",
                "right_systole",
                "right_systole_length",
            }
        )

    def contributed_pools(self) -> frozenset[str]:
        """Its own clock and beat state, plus the inflow from the veins.

        The tricuspid flow is a flux rather than a transport because its
        source, the systemic venous volume, is not a pool -- the reference
        closes the blood volume algebraically. `cardiac_cycle_length` is
        absent: the left ventricle sets it, and this ventricle only reads it.
        """
        return frozenset(
            {
                "right_ventricular_volume",
                "right_cycle_time",
                "right_systole",
                "right_systole_length",
            }
        )

    def transported_pairs(self) -> frozenset[tuple[str, str]]:
        return frozenset({("right_ventricular_volume", "pulmonary_arterial_volume")})

    def required_signals(self) -> frozenset[str]:
        return frozenset(
            {
                SYSTEMIC_VENOUS_PRESSURE,
                PULMONARY_ARTERIAL_PRESSURE,
                SYSTOLE,
                VENTRICULAR_CONTRACTILITY_DRIVE,
            }
        )

    def required_signal_units(self) -> Mapping[str, str]:
        return {
            SYSTEMIC_VENOUS_PRESSURE: "mmHg",
            PULMONARY_ARTERIAL_PRESSURE: "mmHg",
            SYSTOLE: "dimensionless",
            VENTRICULAR_CONTRACTILITY_DRIVE: "dimensionless",
        }

    def provided_signals(self) -> frozenset[str]:
        return frozenset(
            {
                RIGHT_VENTRICULAR_PRESSURE,
                RIGHT_DIASTOLIC_PRESSURE,
                RIGHT_CONTRACTILITY,
                RIGHT_EXPECTED_SYSTOLE,
                RIGHT_SYSTOLE_MISMATCH,
                RIGHT_TRICUSPID_CONDUCTANCE,
                TRICUSPID_FLOW,
                PULMONARY_VALVE_FLOW,
            }
        )

    def signal_units(self) -> Mapping[str, str]:
        return {
            RIGHT_VENTRICULAR_PRESSURE: "mmHg",
            RIGHT_DIASTOLIC_PRESSURE: "mmHg",
            RIGHT_CONTRACTILITY: "dimensionless",
            RIGHT_EXPECTED_SYSTOLE: "dimensionless",
            RIGHT_SYSTOLE_MISMATCH: "dimensionless",
            RIGHT_TRICUSPID_CONDUCTANCE: "mL/(s*mmHg)",
            TRICUSPID_FLOW: "mL/s",
            PULMONARY_VALVE_FLOW: "mL/s",
        }

    def initial_state(self) -> OrganState:
        return OrganState(
            variables=dict(RIGHT_VENTRICLE_INITIAL), units=dict(RIGHT_VENTRICLE_UNITS)
        )

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        mass = p.require("m")
        v = state.variables

        volume = inputs["right_ventricular_volume"]
        in_systole = inputs["right_systole"]
        cycle_time = inputs["right_cycle_time"]
        systole = signals[SYSTOLE]
        arterial = signals[PULMONARY_ARTERIAL_PRESSURE]
        venous = signals[SYSTEMIC_VENOUS_PRESSURE]

        diastolic = mass_elasticity(p.require("G_HR"), mass) * (
            volume - p.require("w_HR")
        )
        pressure = (
            in_systole * v["P_HR_S"]
            + arterial * (systole - in_systole)
            + (1.0 - systole) * diastolic
        )
        expected = 0.0 if cycle_time >= v["Systole_Length_R_Exp"] else 1.0
        mismatch = in_systole - expected

        contractility = p.require("K_R0") + 0.25 * signals[
            VENTRICULAR_CONTRACTILITY_DRIVE
        ] * (
            sigm(20.0 * (p.require("K_R0") - 0.4))
            - sigm(20.0 * (p.require("K_R0") - 0.7))
        )
        tricuspid_conductance = mass_conductivity(
            p.require("Y_VLHR0")
            + venous * p.require("A_6")
            + p.require("RO_20") * p.require("A_7")
            - v["P_HR_S"] * p.require("A_10"),
            mass,
        )
        tricuspid = valve(venous, pressure, p.require("K_VLHR"), tricuspid_conductance)
        pulmonary = valve(
            pressure,
            arterial,
            p.require("K_HRAR"),
            mass_conductivity(p.require("Y_HRAR"), mass),
        )

        return OrganDerivatives(
            derivatives={
                "P_HR_S": p.require("A_15") * mismatch,
                "V_HR_KD": 0.0,
                "V_HR_KS": 0.0,
                "Systole_Length_R_Exp": 0.0,
                "P_AR_S": 0.0,
                "P_AR_D": 0.0,
                "F_HRAR_p": 0.0,
                "F_VLHR_ap": 0.0,
                "F_VLHR_ep": 0.0,
            },
            fluxes={
                "right_ventricular_volume": tricuspid,
                "right_cycle_time": 1.0,
                "right_systole": 0.0,
                "right_systole_length": 0.0,
            },
            transport={
                ("right_ventricular_volume", "pulmonary_arterial_volume"): pulmonary
            },
            signals={
                RIGHT_VENTRICULAR_PRESSURE: pressure,
                RIGHT_DIASTOLIC_PRESSURE: diastolic,
                RIGHT_CONTRACTILITY: contractility,
                RIGHT_EXPECTED_SYSTOLE: expected,
                RIGHT_SYSTOLE_MISMATCH: mismatch,
                RIGHT_TRICUSPID_CONDUCTANCE: tricuspid_conductance,
                TRICUSPID_FLOW: tricuspid,
                PULMONARY_VALVE_FLOW: pulmonary,
            },
        )

    def events(self) -> tuple[StateEvent, ...]:
        return (
            StateEvent(
                name="beat",
                reproduces="math_event_3_1",
                trigger=lambda t, pools, state, signals: (
                    pools["right_cycle_time"] - pools["cardiac_cycle_length"]
                ),
                direction=1.0,
                terminal=True,
                note=(
                    "this ventricle's clock reaches the *left* ventricle's "
                    "cycle length, which is what paces it in this encoding"
                ),
            ),
            StateEvent(
                name="pulmonary_valve_shuts",
                reproduces="math_event",
                trigger=self._end_of_systole,
                direction=1.0,
                terminal=True,
                note=(
                    "the ventricular volume falls past the end-systolic "
                    "target set at the start of this beat, while in systole"
                ),
            ),
            StateEvent(
                name="tricuspid_valve_opens",
                reproduces="math_event_2",
                trigger=lambda t, pools, state, signals: (
                    signals[SYSTEMIC_VENOUS_PRESSURE]
                    - signals[RIGHT_VENTRICULAR_PRESSURE]
                ),
                direction=1.0,
                terminal=True,
                note=(
                    "the systemic venous pressure rises past the ventricular "
                    "pressure; records the inflow, which no equation reads"
                ),
            ),
            StateEvent(
                name="atrial_kick",
                reproduces="math_event_6",
                trigger=lambda t, pools, state, signals: (
                    pools["right_cycle_time"]
                    - (
                        pools["cardiac_cycle_length"]
                        - 0.2
                        * (
                            pools["cardiac_cycle_length"]
                            - pools["right_systole_length"]
                        )
                    )
                ),
                direction=1.0,
                terminal=True,
                note=(
                    "the atrial contraction begins; records the inflow, "
                    "which no equation reads"
                ),
            ),
            StateEvent(
                name="peak_pulmonary_flow",
                reproduces="math_event_8_1",
                trigger=lambda t, pools, state, signals: signals[SYSTOLE] - 0.5,
                direction=1.0,
                terminal=True,
                note=(
                    "either ventricle enters systole; records the pulmonary "
                    "valve flow, which no equation reads and which the "
                    "reference's manifest excludes from any pointwise "
                    "criterion"
                ),
            ),
        )

    @staticmethod
    def _end_of_systole(
        t: float,
        pools: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> float:
        if pools["right_systole"] < 0.5:
            return -1.0
        return state.variables["V_HR_KS"] - pools["right_ventricular_volume"]

    def apply_event(
        self,
        name: str,
        t: float,
        pools: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> EventEffect:
        p = self.parameters
        volume = pools["right_ventricular_volume"]

        if name == "beat":
            contractility = signals[RIGHT_CONTRACTILITY]
            length = _systole_length(pools["heart_rate_drive"], contractility)
            return EventEffect(
                state={
                    "V_HR_KD": volume,
                    "V_HR_KS": volume - _frank_starling(volume, contractility, p),
                    "Systole_Length_R_Exp": length,
                    "P_AR_D": signals[PULMONARY_ARTERIAL_PRESSURE],
                },
                pools={
                    "right_cycle_time": 0.0,
                    "right_systole": 1.0,
                    "right_systole_length": length,
                },
            )
        if name == "pulmonary_valve_shuts":
            return EventEffect(
                state={"P_AR_S": signals[PULMONARY_ARTERIAL_PRESSURE]},
                pools={
                    "right_systole": 0.0,
                    "right_systole_length": pools["right_cycle_time"],
                },
            )
        if name == "tricuspid_valve_opens":
            return EventEffect(state={"F_VLHR_ep": signals[TRICUSPID_FLOW]})
        if name == "atrial_kick":
            return EventEffect(state={"F_VLHR_ap": signals[TRICUSPID_FLOW]})
        if name == "peak_pulmonary_flow":
            return EventEffect(state={"F_HRAR_p": signals[PULMONARY_VALVE_FLOW]})
        raise AssertionError(f"{self.name}: no such event {name!r}")
