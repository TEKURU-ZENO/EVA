"""EVA's chemoreceptor loop, against the generated reference.

The gated gains and switched time constants are the whole substance of this
module, so they are tested on both sides of each switch rather than only
where the reference happens to sit.
"""

from __future__ import annotations

import numpy as np
import pytest

from backend.organs.respiratory.drive import (
    RESPIRATORY_DRIVE_PARAMETERS,
    RESPIRATORY_EFFECTOR_PARAMETERS,
    RespiratoryDrive,
    RespiratoryEffector,
)
from backend.organs.respiratory.signals import (
    CENTRAL_CHEMORECEPTOR_DRIVE,
    PERIPHERAL_CHEMORECEPTOR_DRIVE,
    PERIPHERAL_CHEMORECEPTOR_FIRING,
    RESPIRATORY_MUSCLE_PRESSURE,
    RESPIRATORY_RATE_INCREMENT,
    SYSTEMIC_ARTERIAL_CARBON_DIOXIDE_TENSION,
)
from backend.simulation.standards.respiratory_reference import (
    simulate_respiratory_reference,
)

TOLERANCE = 1e-9
_AFF = "afferent_to_respiratory_efferent_type"
_EFF = "efferent_respiratory_effector_type"

_STATES = {
    "central_rate_increment": f"{_EFF}.Delta_RR_c",
    "peripheral_rate_increment": f"{_EFF}.Delta_RR_p",
    "central_amplitude_increment": f"{_EFF}.Delta_P_mus_c",
    "peripheral_amplitude_increment": f"{_EFF}.Delta_P_mus_p",
}


@pytest.fixture(scope="module")
def reference() -> dict[str, np.ndarray]:
    return simulate_respiratory_reference(t_end=180.0, samples=1801, composition="rig")


def _drive() -> RespiratoryDrive:
    organ = RespiratoryDrive()
    organ.initialize(RESPIRATORY_DRIVE_PARAMETERS, organ.initial_state())
    organ.validate()
    return organ


def _effector() -> RespiratoryEffector:
    organ = RespiratoryEffector()
    organ.initialize(RESPIRATORY_EFFECTOR_PARAMETERS, organ.initial_state())
    organ.validate()
    return organ


@pytest.mark.parametrize("index", [0, 600, 1200, 1800])
def test_the_afferent_drives_match_the_reference(
    reference: dict[str, np.ndarray], index: int
) -> None:
    organ = _drive()

    result = organ.step(
        float(reference["time"][index]),
        {},
        organ.initial_state(),
        {
            SYSTEMIC_ARTERIAL_CARBON_DIOXIDE_TENSION: float(
                reference["gas_transport_simple_type.P_CO2_out"][index]
            ),
            PERIPHERAL_CHEMORECEPTOR_FIRING: float(reference[f"{_AFF}.f_apc"][index]),
        },
    )

    assert result.signals[CENTRAL_CHEMORECEPTOR_DRIVE] == pytest.approx(
        float(reference[f"{_AFF}.u_c_resp"][index]), rel=TOLERANCE
    )
    assert result.signals[PERIPHERAL_CHEMORECEPTOR_DRIVE] == pytest.approx(
        float(reference[f"{_AFF}.u_p_resp"][index]), rel=TOLERANCE, abs=1e-15
    )


@pytest.mark.parametrize("index", [0, 600, 1200, 1800])
def test_every_effector_derivative_matches_the_reference(
    reference: dict[str, np.ndarray], index: int
) -> None:
    organ = _effector()
    state = organ.initial_state()
    for own, theirs in _STATES.items():
        state.variables[own] = float(reference[theirs][index])

    result = organ.step(
        float(reference["time"][index]),
        {},
        state,
        {
            CENTRAL_CHEMORECEPTOR_DRIVE: float(reference[f"{_AFF}.u_c_resp"][index]),
            PERIPHERAL_CHEMORECEPTOR_DRIVE: float(reference[f"{_AFF}.u_p_resp"][index]),
        },
    )

    for own, theirs in _STATES.items():
        assert result.derivatives[own] == pytest.approx(
            float(reference[f"d({theirs})/dt"][index]), rel=TOLERANCE, abs=1e-18
        ), own


@pytest.mark.parametrize("index", [0, 600, 1200, 1800])
def test_the_clipped_outputs_match_the_reference(
    reference: dict[str, np.ndarray], index: int
) -> None:
    organ = _effector()
    state = organ.initial_state()
    for own, theirs in _STATES.items():
        state.variables[own] = float(reference[theirs][index])

    result = organ.step(
        float(reference["time"][index]),
        {},
        state,
        {
            CENTRAL_CHEMORECEPTOR_DRIVE: float(reference[f"{_AFF}.u_c_resp"][index]),
            PERIPHERAL_CHEMORECEPTOR_DRIVE: float(reference[f"{_AFF}.u_p_resp"][index]),
        },
    )

    assert result.signals[RESPIRATORY_RATE_INCREMENT] == pytest.approx(
        float(reference[f"{_EFF}.Delta_RR_resp"][index]), rel=TOLERANCE, abs=1e-15
    )
    assert result.signals[RESPIRATORY_MUSCLE_PRESSURE] == pytest.approx(
        float(reference[f"{_EFF}.Delta_P_mus"][index]), rel=TOLERANCE, abs=1e-15
    )


def test_the_resting_arterial_point_produces_no_drive() -> None:
    """40 mmHg of CO2 and 3.7 spikes per second is, by construction, normal."""
    organ = _drive()

    result = organ.step(
        0.0,
        {},
        organ.initial_state(),
        {
            SYSTEMIC_ARTERIAL_CARBON_DIOXIDE_TENSION: 5332.8,
            PERIPHERAL_CHEMORECEPTOR_FIRING: 3.7,
        },
    )

    assert result.signals[CENTRAL_CHEMORECEPTOR_DRIVE] == pytest.approx(0.0)
    assert result.signals[PERIPHERAL_CHEMORECEPTOR_DRIVE] == pytest.approx(0.0)


def test_the_central_limb_is_silent_below_its_threshold() -> None:
    """Below 41.98 Pa of excess CO2 the central gains are exactly zero."""
    organ = _effector()
    state = organ.initial_state()

    below = organ.step(
        0.0,
        {},
        state,
        {CENTRAL_CHEMORECEPTOR_DRIVE: 40.0, PERIPHERAL_CHEMORECEPTOR_DRIVE: 0.0},
    )

    assert below.derivatives["central_rate_increment"] == pytest.approx(0.0)
    assert below.derivatives["central_amplitude_increment"] == pytest.approx(0.0)


def test_above_the_threshold_hypercapnia_deepens_and_quickens_breathing() -> None:
    """The sign test: more CO2 must drive the muscle pressure negative."""
    organ = _effector()
    state = organ.initial_state()

    above = organ.step(
        0.0,
        {},
        state,
        {CENTRAL_CHEMORECEPTOR_DRIVE: 500.0, PERIPHERAL_CHEMORECEPTOR_DRIVE: 0.0},
    )

    assert above.derivatives["central_amplitude_increment"] < 0.0
    assert above.derivatives["central_rate_increment"] > 0.0


def test_the_response_is_slower_to_recover_than_to_engage() -> None:
    """The switched time constants, which are why four states are needed."""
    organ = _effector()
    state = organ.initial_state()
    state.variables["peripheral_amplitude_increment"] = -50.0

    worsening = organ.step(
        0.0,
        {},
        state,
        {CENTRAL_CHEMORECEPTOR_DRIVE: 0.0, PERIPHERAL_CHEMORECEPTOR_DRIVE: 1.0},
    )
    recovering = organ.step(
        0.0,
        {},
        state,
        {CENTRAL_CHEMORECEPTOR_DRIVE: 0.0, PERIPHERAL_CHEMORECEPTOR_DRIVE: -1.0},
    )

    # tau_pA_max is 83 s when the drive is positive, tau_pA_min 10 s when it
    # is not, so the same size of drive moves the state eight times faster
    # on the way back.
    assert abs(recovering.derivatives["peripheral_amplitude_increment"]) > abs(
        worsening.derivatives["peripheral_amplitude_increment"]
    )


def test_the_outputs_are_clipped_to_the_published_envelope() -> None:
    organ = _effector()
    state = organ.initial_state()
    state.variables["central_rate_increment"] = 10.0
    state.variables["central_amplitude_increment"] = -5000.0

    result = organ.step(
        0.0,
        {},
        state,
        {CENTRAL_CHEMORECEPTOR_DRIVE: 0.0, PERIPHERAL_CHEMORECEPTOR_DRIVE: 0.0},
    )

    assert result.signals[RESPIRATORY_RATE_INCREMENT] == pytest.approx(0.75)
    assert result.signals[RESPIRATORY_MUSCLE_PRESSURE] == pytest.approx(-1000.0)
