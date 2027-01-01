"""EVA's arterial transport compartment, against the generated reference."""

from __future__ import annotations

import numpy as np
import pytest

from backend.organs.respiratory.signals import (
    ARTERIAL_CARBON_DIOXIDE_CONTENT,
    ARTERIAL_OXYGEN_CONTENT,
    PULMONARY_BLOOD_FLOW,
    SYSTEMIC_ARTERIAL_CARBON_DIOXIDE_TENSION,
    SYSTEMIC_ARTERIAL_OXYGEN_SATURATION,
    SYSTEMIC_ARTERIAL_OXYGEN_TENSION,
)
from backend.organs.respiratory.transport import (
    ARTERIAL_TRANSPORT_PARAMETERS,
    ArterialGasTransport,
)
from backend.simulation.standards.respiratory_reference import (
    PASCAL_PER_MMHG,
    simulate_respiratory_reference,
)

TOLERANCE = 1e-9


@pytest.fixture(scope="module")
def reference() -> dict[str, np.ndarray]:
    return simulate_respiratory_reference(t_end=180.0, samples=1801, composition="rig")


def _module() -> ArterialGasTransport:
    organ = ArterialGasTransport()
    organ.initialize(ARTERIAL_TRANSPORT_PARAMETERS, organ.initial_state())
    organ.validate()
    return organ


def _stepped(reference: dict[str, np.ndarray], index: int):
    organ = _module()
    state = organ.initial_state()
    state.variables["arterial_compartment_oxygen_content"] = float(
        reference["gas_transport_simple_type.C_O2_out"][index]
    )
    state.variables["arterial_compartment_carbon_dioxide_content"] = float(
        reference["gas_transport_simple_type.C_CO2_out"][index]
    )
    return organ.step(
        float(reference["time"][index]),
        {},
        state,
        {
            ARTERIAL_OXYGEN_CONTENT: float(
                reference["pulmonary_GE_type.C_O2_a"][index]
            ),
            ARTERIAL_CARBON_DIOXIDE_CONTENT: float(
                reference["pulmonary_GE_type.C_CO2_a"][index]
            ),
            PULMONARY_BLOOD_FLOW: float(
                reference["gas_transport_simple_type.v"][index]
            ),
        },
    )


@pytest.mark.parametrize("index", [0, 600, 1200, 1800])
def test_the_partial_pressures_match_the_reference(
    reference: dict[str, np.ndarray], index: int
) -> None:
    result = _stepped(reference, index)

    assert result.signals[SYSTEMIC_ARTERIAL_OXYGEN_TENSION] == pytest.approx(
        float(reference["gas_transport_simple_type.P_O2_out"][index]), rel=TOLERANCE
    )
    assert result.signals[SYSTEMIC_ARTERIAL_CARBON_DIOXIDE_TENSION] == pytest.approx(
        float(reference["gas_transport_simple_type.P_CO2_out"][index]), rel=TOLERANCE
    )


@pytest.mark.parametrize("index", [0, 600, 1200, 1800])
def test_the_mixing_derivatives_match_the_reference(
    reference: dict[str, np.ndarray], index: int
) -> None:
    result = _stepped(reference, index)
    expected = (
        reference["gas_transport_simple_type.v"][index]
        * (
            reference["pulmonary_GE_type.C_O2_a"][index]
            - reference["gas_transport_simple_type.C_O2_out"][index]
        )
        / reference["gas_transport_simple_type.q_0"][index]
    )

    assert result.derivatives["arterial_compartment_oxygen_content"] == pytest.approx(
        float(expected), rel=TOLERANCE
    )


def test_the_resting_saturation_is_physiological(
    reference: dict[str, np.ndarray],
) -> None:
    """What the cardiovascular system's constant 0.98 is standing in for."""
    result = _stepped(reference, -1)

    saturation = result.signals[SYSTEMIC_ARTERIAL_OXYGEN_SATURATION]
    tension = result.signals[SYSTEMIC_ARTERIAL_OXYGEN_TENSION] / PASCAL_PER_MMHG

    assert 0.96 < saturation <= 1.0
    assert 90.0 < tension < 130.0
