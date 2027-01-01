"""EVA's lung mechanics, against the generated reference.

Six states and a piecewise waveform: the module in WP-05 with the most room
for a transcription error, so every state's derivative is checked at samples
spread across several breaths, in both phases.
"""

from __future__ import annotations

import numpy as np
import pytest

from backend.organs.respiratory.mechanics import (
    LUNG_MECHANICS_PARAMETERS,
    LungMechanics,
)
from backend.organs.respiratory.signals import (
    ALVEOLAR_VOLUME,
    BRONCHIAL_FLOW,
    DEAD_SPACE_VOLUME,
    MOUTH_FLOW,
    RESPIRATORY_MUSCLE_PRESSURE,
    RESPIRATORY_RATE_INCREMENT,
    THORACIC_PRESSURE,
)
from backend.simulation.standards.respiratory_reference import (
    simulate_respiratory_reference,
)

TOLERANCE = 1e-9
_PREFIX = "simple_lung_bond_graph_type"

_STATES = {
    "laryngeal_stressed_volume": f"{_PREFIX}.q_l",
    "tracheal_stressed_volume": f"{_PREFIX}.q_t",
    "bronchial_stressed_volume": f"{_PREFIX}.q_b",
    "alveolar_stressed_volume": f"{_PREFIX}.q_A_stressed",
    "pleural_stressed_volume": f"{_PREFIX}.q_pl",
    "breath_count": f"{_PREFIX}.s",
}

#: Samples spread over the last minute, so both phases of several breaths
#: are covered. The nominal period is 5 s and the grid is 0.1 s.
_SAMPLES = [1200, 1210, 1220, 1235, 1250, 1500, 1750, 1800]


@pytest.fixture(scope="module")
def reference() -> dict[str, np.ndarray]:
    return simulate_respiratory_reference(t_end=180.0, samples=1801, composition="rig")


def _module() -> LungMechanics:
    organ = LungMechanics()
    organ.initialize(LUNG_MECHANICS_PARAMETERS, organ.initial_state())
    organ.validate()
    return organ


def _stepped(reference: dict[str, np.ndarray], index: int):
    organ = _module()
    state = organ.initial_state()
    for own, theirs in _STATES.items():
        state.variables[own] = float(reference[theirs][index])

    effector = "efferent_respiratory_effector_type"
    return organ.step(
        float(reference["time"][index]),
        {},
        state,
        {
            RESPIRATORY_MUSCLE_PRESSURE: float(
                reference[f"{effector}.Delta_P_mus"][index]
            ),
            RESPIRATORY_RATE_INCREMENT: float(
                reference[f"{effector}.Delta_RR_resp"][index]
            ),
        },
    )


@pytest.mark.parametrize("index", _SAMPLES)
def test_every_derivative_matches_the_reference(
    reference: dict[str, np.ndarray], index: int
) -> None:
    result = _stepped(reference, index)

    for own, theirs in _STATES.items():
        assert result.derivatives[own] == pytest.approx(
            float(reference[f"d({theirs})/dt"][index]), rel=TOLERANCE, abs=1e-18
        ), own


@pytest.mark.parametrize("index", _SAMPLES)
def test_the_flows_and_volumes_it_publishes_match(
    reference: dict[str, np.ndarray], index: int
) -> None:
    result = _stepped(reference, index)

    for signal, theirs in (
        (MOUTH_FLOW, f"{_PREFIX}.v_ml"),
        (BRONCHIAL_FLOW, f"{_PREFIX}.v_bA"),
        (DEAD_SPACE_VOLUME, f"{_PREFIX}.q_D"),
        (ALVEOLAR_VOLUME, f"{_PREFIX}.q_A"),
    ):
        assert result.signals[signal] == pytest.approx(
            float(reference[theirs][index]), rel=TOLERANCE, abs=1e-18
        ), signal


@pytest.mark.parametrize("index", _SAMPLES)
def test_the_muscle_waveform_matches_in_both_phases(
    reference: dict[str, np.ndarray], index: int
) -> None:
    """The piecewise switch is the likeliest place to get this wrong."""
    result = _stepped(reference, index)

    assert result.signals[THORACIC_PRESSURE] == pytest.approx(
        float(reference[f"{_PREFIX}.P_mus"][index]), rel=TOLERANCE
    )


def test_the_waveform_spans_the_published_pressure_range() -> None:
    """From end-expiratory -490 Pa to a -980 Pa inspiratory trough."""
    organ = _module()
    phases = np.linspace(0.0, 1.0, 501)

    pressures = [organ.muscle_pressure(float(s), 0.0) for s in phases]

    assert min(pressures) == pytest.approx(-980.0, abs=1.0)
    assert max(pressures) == pytest.approx(-490.0, abs=1.0)


def test_a_respiratory_drive_deepens_the_breath() -> None:
    """A negative Delta_P_mus is the chemoreceptors asking for more."""
    organ = _module()
    phases = np.linspace(0.0, 1.0, 501)

    quiet = min(organ.muscle_pressure(float(s), 0.0) for s in phases)
    driven = min(organ.muscle_pressure(float(s), -200.0) for s in phases)

    assert driven < quiet


def test_the_breath_clock_advances_at_the_respiratory_frequency() -> None:
    """One breath per 5 s at rest, and faster when drive is added."""
    organ = _module()
    state = organ.initial_state()

    rest = organ.step(
        0.0,
        {},
        state,
        {RESPIRATORY_MUSCLE_PRESSURE: 0.0, RESPIRATORY_RATE_INCREMENT: 0.0},
    )
    driven = organ.step(
        0.0,
        {},
        state,
        {RESPIRATORY_MUSCLE_PRESSURE: 0.0, RESPIRATORY_RATE_INCREMENT: 0.1},
    )

    assert rest.derivatives["breath_count"] == pytest.approx(0.2)
    assert driven.derivatives["breath_count"] == pytest.approx(0.3)
