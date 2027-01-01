"""Respiratory control: the chemoreceptors and what they do to breathing.

Two modules, matching the reference's own split.

`RespiratoryDrive` is the afferent pathway, and it is algebraic: it turns
arterial carbon dioxide into a central drive and carotid body firing into a
peripheral one, each as a deviation from a nominal value.

`RespiratoryEffector` is the efferent side, and it is where the dynamics
live. Four first-order states -- central and peripheral, each acting on both
breath amplitude and breath rate -- each relaxing towards a gain times its
drive. The four are summed in pairs and clipped.

**The gains and time constants switch, they do not blend.** Above the
central threshold the gains turn on and the time constants lengthen; below
it the central gains are exactly zero. The peripheral time constants switch
on the *sign* of their drive, so a rise and a fall are not symmetric: the
system responds to worsening gases over tens of seconds and recovers over
minutes. That asymmetry is in the reference, and it is why the four states
cannot be collapsed into two.

**The central amplitude gains are negative.** `G_cA_max` is -85 and `G_pA`
is -120, because a deeper breath is a *more negative* muscle pressure. A
sign error here would make hypercapnia suppress breathing, and the loop
would still run.

**Provenance.** Transcribed from the generated reference, by name:

    afferent_to_respiratory_efferent_type.u_c_resp  -> RespiratoryDrive
    afferent_to_respiratory_efferent_type.u_p_resp  -> RespiratoryDrive
    efferent_respiratory_effector_type.Delta_RR_c    (rate) -> central_rate
    efferent_respiratory_effector_type.Delta_RR_p    (rate) -> peripheral_rate
    efferent_respiratory_effector_type.Delta_P_mus_c (rate) -> central_amplitude
    efferent_respiratory_effector_type.Delta_P_mus_p (rate) -> peripheral_amplitude
    efferent_respiratory_effector_type.tau_cf, .tau_pf, .tau_cA, .tau_pA
    efferent_respiratory_effector_type.G_cf, .G_cA   -> _compute (gated)
    efferent_respiratory_effector_type.Delta_RR_resp -> RESPIRATORY_RATE_INCREMENT
    efferent_respiratory_effector_type.Delta_P_mus   -> RESPIRATORY_MUSCLE_PRESSURE
"""

from __future__ import annotations

from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.organs.respiratory import CITATION
from backend.organs.respiratory.signals import (
    CENTRAL_CHEMORECEPTOR_DRIVE,
    PERIPHERAL_CHEMORECEPTOR_DRIVE,
    PERIPHERAL_CHEMORECEPTOR_FIRING,
    RESPIRATORY_MUSCLE_PRESSURE,
    RESPIRATORY_RATE_INCREMENT,
    SYSTEMIC_ARTERIAL_CARBON_DIOXIDE_TENSION,
)
from backend.simulation.core.capability import Capability
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.core.evidence import EvidenceTier

__all__ = [
    "RESPIRATORY_DRIVE_PARAMETERS",
    "RESPIRATORY_EFFECTOR_INITIAL",
    "RESPIRATORY_EFFECTOR_PARAMETERS",
    "RESPIRATORY_EFFECTOR_UNITS",
    "RespiratoryDrive",
    "RespiratoryEffector",
]

CENTRAL_RATE = "central_rate_increment"
PERIPHERAL_RATE = "peripheral_rate_increment"
CENTRAL_AMPLITUDE = "central_amplitude_increment"
PERIPHERAL_AMPLITUDE = "peripheral_amplitude_increment"

RESPIRATORY_EFFECTOR_INITIAL = dict.fromkeys(
    (CENTRAL_RATE, PERIPHERAL_RATE, CENTRAL_AMPLITUDE, PERIPHERAL_AMPLITUDE), 0.0
)
RESPIRATORY_EFFECTOR_UNITS = {
    CENTRAL_RATE: "1/s",
    PERIPHERAL_RATE: "1/s",
    CENTRAL_AMPLITUDE: "Pa",
    PERIPHERAL_AMPLITUDE: "Pa",
}

#: `P_CO2_a_nom` is 5332.8 Pa, which is 40 mmHg to five figures. The two
#: sensitivities are 1.0, so the drives are deviations in their own units:
#: the library records no provenance for this module at all, which is
#: weaker than a declared placeholder, and both are marked unsourced here.
RESPIRATORY_DRIVE_PARAMETERS = ParameterSet(
    values={"P_CO2_a_nom": 5332.8, "K_c_resp": 1.0, "f_apc_nom": 3.7, "K_p_resp": 1.0},
    units={
        "P_CO2_a_nom": "Pa",
        "K_c_resp": "dimensionless",
        "f_apc_nom": "1/s",
        "K_p_resp": "dimensionless",
    },
    citation=CITATION,
    unsourced=["P_CO2_a_nom", "K_c_resp", "f_apc_nom", "K_p_resp"],
)

#: Likewise unrecorded by the library, and all fourteen are marked unsourced.
RESPIRATORY_EFFECTOR_PARAMETERS = ParameterSet(
    values={
        "tau_pA_max": 83.0,
        "tau_pA_min": 10.0,
        "tau_pf_max": 174.78,
        "tau_pf_min": 17.526,
        "G_cA_max": -85.0,
        "u_CO2_c_thresh": 41.978074061,
        "G_cf_max": 0.000112,
        "tau_cA_max": 105.0,
        "tau_cA_min": 30.0,
        "tau_cf_max": 400.0,
        "tau_cf_min": 35.0,
        "G_pf": 0.014855,
        "G_pA": -120.0,
        "Delta_RR_resp_max": 0.75,
        "Delta_RR_resp_min": -0.15,
        "Delta_P_mus_max": 200.0,
        "Delta_P_mus_min": -1000.0,
    },
    units={
        "tau_pA_max": "s",
        "tau_pA_min": "s",
        "tau_pf_max": "s",
        "tau_pf_min": "s",
        "G_cA_max": "Pa/Pa",
        "u_CO2_c_thresh": "Pa",
        "G_cf_max": "1/(s*Pa)",
        "tau_cA_max": "s",
        "tau_cA_min": "s",
        "tau_cf_max": "s",
        "tau_cf_min": "s",
        "G_pf": "dimensionless",
        "G_pA": "Pa*s",
        "Delta_RR_resp_max": "1/s",
        "Delta_RR_resp_min": "1/s",
        "Delta_P_mus_max": "Pa",
        "Delta_P_mus_min": "Pa",
    },
    citation=CITATION,
    unsourced=[
        "tau_pA_max",
        "tau_pA_min",
        "tau_pf_max",
        "tau_pf_min",
        "G_cA_max",
        "u_CO2_c_thresh",
        "G_cf_max",
        "tau_cA_max",
        "tau_cA_min",
        "tau_cf_max",
        "tau_cf_min",
        "G_pf",
        "G_pA",
        "Delta_RR_resp_max",
        "Delta_RR_resp_min",
        "Delta_P_mus_max",
        "Delta_P_mus_min",
    ],
)


class _Afferent(OrganSimulator):
    """Shared standing for the two control modules."""

    def capabilities(self) -> frozenset[Capability]:
        """Consents to implicit signals; see `system` for why all six do.

        Neither control module is in a genuine algebraic cycle: the afferent
        pathway reads a tension and the efferent one integrates. They are in
        the component because the ring of declarations closes through them.
        """
        return frozenset({Capability.IMPLICIT_SIGNALS})

    def evidence(self) -> EvidenceTier:
        """Reproduced -- of an encoding with no provenance of its own.

        Weaker than the gas-exchange modules, and worth saying separately:
        the library records no reference proposals for either control
        module, so these parameter values are not even declared placeholders.
        They reproduce the encoding; nothing here says they describe a
        person.
        """
        return EvidenceTier.REPRODUCED

    def get_outputs(self) -> Mapping[str, float]:
        return {}

    def validate(self) -> None:
        return None

    def required_pools(self) -> frozenset[str]:
        return frozenset()

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()


class RespiratoryDrive(_Afferent):
    """The afferent pathway: arterial gases into two drive signals."""

    name = "respiratory_drive"

    def initial_state(self) -> OrganState:
        """No state: the afferent pathway is instantaneous here."""
        return OrganState(variables={}, units={})

    def implicit_signal_guess(self) -> Mapping[str, float]:
        """Zero drive: the resting state the nominals are defined to give."""
        return {
            CENTRAL_CHEMORECEPTOR_DRIVE: 0.0,
            PERIPHERAL_CHEMORECEPTOR_DRIVE: 0.0,
        }

    def required_signals(self) -> frozenset[str]:
        return frozenset(
            {
                SYSTEMIC_ARTERIAL_CARBON_DIOXIDE_TENSION,
                PERIPHERAL_CHEMORECEPTOR_FIRING,
            }
        )

    def required_signal_units(self) -> Mapping[str, str]:
        return {
            SYSTEMIC_ARTERIAL_CARBON_DIOXIDE_TENSION: "Pa",
            PERIPHERAL_CHEMORECEPTOR_FIRING: "1/s",
        }

    def provided_signals(self) -> frozenset[str]:
        return frozenset({CENTRAL_CHEMORECEPTOR_DRIVE, PERIPHERAL_CHEMORECEPTOR_DRIVE})

    def signal_units(self) -> Mapping[str, str]:
        return {
            CENTRAL_CHEMORECEPTOR_DRIVE: "Pa",
            PERIPHERAL_CHEMORECEPTOR_DRIVE: "1/s",
        }

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        return OrganDerivatives(
            derivatives={},
            signals={
                CENTRAL_CHEMORECEPTOR_DRIVE: p.require("K_c_resp")
                * (
                    signals[SYSTEMIC_ARTERIAL_CARBON_DIOXIDE_TENSION]
                    - p.require("P_CO2_a_nom")
                ),
                PERIPHERAL_CHEMORECEPTOR_DRIVE: p.require("K_p_resp")
                * (signals[PERIPHERAL_CHEMORECEPTOR_FIRING] - p.require("f_apc_nom")),
            },
        )


class RespiratoryEffector(_Afferent):
    """The efferent side: four first-order limbs, summed and clipped."""

    name = "respiratory_effector"

    def initial_state(self) -> OrganState:
        return OrganState(
            variables=dict(RESPIRATORY_EFFECTOR_INITIAL),
            units=dict(RESPIRATORY_EFFECTOR_UNITS),
        )

    def implicit_signal_guess(self) -> Mapping[str, float]:
        """No increment on either: the four limbs start at rest."""
        return {
            RESPIRATORY_MUSCLE_PRESSURE: 0.0,
            RESPIRATORY_RATE_INCREMENT: 0.0,
        }

    def required_signals(self) -> frozenset[str]:
        return frozenset({CENTRAL_CHEMORECEPTOR_DRIVE, PERIPHERAL_CHEMORECEPTOR_DRIVE})

    def required_signal_units(self) -> Mapping[str, str]:
        return {
            CENTRAL_CHEMORECEPTOR_DRIVE: "Pa",
            PERIPHERAL_CHEMORECEPTOR_DRIVE: "1/s",
        }

    def provided_signals(self) -> frozenset[str]:
        return frozenset({RESPIRATORY_MUSCLE_PRESSURE, RESPIRATORY_RATE_INCREMENT})

    def signal_units(self) -> Mapping[str, str]:
        return {
            RESPIRATORY_MUSCLE_PRESSURE: "Pa",
            RESPIRATORY_RATE_INCREMENT: "1/s",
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

        central = signals[CENTRAL_CHEMORECEPTOR_DRIVE]
        peripheral = signals[PERIPHERAL_CHEMORECEPTOR_DRIVE]

        # The central limbs are gated on a threshold in the drive itself;
        # the peripheral limbs only switch their time constant, on the sign
        # of the drive, so they act in both directions with the same gain.
        engaged = central > p.require("u_CO2_c_thresh")
        rising = peripheral >= 0.0

        central_rate_gain = p.require("G_cf_max") if engaged else 0.0
        central_amplitude_gain = p.require("G_cA_max") if engaged else 0.0
        central_rate_tau = p.require("tau_cf_max" if engaged else "tau_cf_min")
        central_amplitude_tau = p.require("tau_cA_max" if engaged else "tau_cA_min")
        peripheral_rate_tau = p.require("tau_pf_max" if rising else "tau_pf_min")
        peripheral_amplitude_tau = p.require("tau_pA_max" if rising else "tau_pA_min")

        rate = v[CENTRAL_RATE] + v[PERIPHERAL_RATE]
        amplitude = v[CENTRAL_AMPLITUDE] + v[PERIPHERAL_AMPLITUDE]

        return OrganDerivatives(
            derivatives={
                CENTRAL_RATE: (-v[CENTRAL_RATE] + central_rate_gain * central)
                / central_rate_tau,
                PERIPHERAL_RATE: (-v[PERIPHERAL_RATE] + p.require("G_pf") * peripheral)
                / peripheral_rate_tau,
                CENTRAL_AMPLITUDE: (
                    -v[CENTRAL_AMPLITUDE] + central_amplitude_gain * central
                )
                / central_amplitude_tau,
                PERIPHERAL_AMPLITUDE: (
                    -v[PERIPHERAL_AMPLITUDE] + p.require("G_pA") * peripheral
                )
                / peripheral_amplitude_tau,
            },
            signals={
                RESPIRATORY_RATE_INCREMENT: min(
                    max(rate, p.require("Delta_RR_resp_min")),
                    p.require("Delta_RR_resp_max"),
                ),
                RESPIRATORY_MUSCLE_PRESSURE: min(
                    max(amplitude, p.require("Delta_P_mus_min")),
                    p.require("Delta_P_mus_max"),
                ),
            },
        )
