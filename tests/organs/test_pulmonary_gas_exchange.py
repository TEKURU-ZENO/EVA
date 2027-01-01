"""EVA's alveolar gas exchange, against the generated reference.

The partition's first claim: given the same state and the same inputs, EVA's
module computes what the reference computes. Checked against the Python
libcellml generates from the pinned CellML, so the comparison is against the
library's equations and not against a reading of them.
"""

from __future__ import annotations

import numpy as np
import pytest

from backend.organs.respiratory.gas_exchange import (
    PULMONARY_GAS_EXCHANGE_PARAMETERS,
    PulmonaryGasExchange,
)
from backend.organs.respiratory.signals import (
    ALVEOLAR_CARBON_DIOXIDE_TENSION,
    ALVEOLAR_OXYGEN_TENSION,
    ARTERIAL_CARBON_DIOXIDE_CONTENT,
    ARTERIAL_OXYGEN_CONTENT,
    ARTERIAL_OXYGEN_SATURATION,
    CARBON_DIOXIDE_OUTPUT,
    MIXED_VENOUS_CARBON_DIOXIDE_CONTENT,
    MIXED_VENOUS_OXYGEN_CONTENT,
    OXYGEN_UPTAKE,
    PULMONARY_BLOOD_FLOW,
)
from backend.simulation.standards.respiratory_reference import (
    simulate_respiratory_reference,
)

TOLERANCE = 1e-9


@pytest.fixture(scope="module")
def reference() -> dict[str, np.ndarray]:
    return simulate_respiratory_reference(t_end=180.0, samples=1801, composition="rig")


def _module() -> PulmonaryGasExchange:
    organ = PulmonaryGasExchange()
    organ.initialize(PULMONARY_GAS_EXCHANGE_PARAMETERS, organ.initial_state())
    organ.validate()
    return organ


def _inputs_at(reference: dict[str, np.ndarray], index: int) -> dict[str, float]:
    return {
        ALVEOLAR_OXYGEN_TENSION: float(
            reference["respiratory_gas_transport_type.P_O2_A"][index]
        ),
        ALVEOLAR_CARBON_DIOXIDE_TENSION: float(
            reference["respiratory_gas_transport_type.P_CO2_A"][index]
        ),
        PULMONARY_BLOOD_FLOW: 8.3333333333333e-05,
        MIXED_VENOUS_OXYGEN_CONTENT: 0.15,
        MIXED_VENOUS_CARBON_DIOXIDE_CONTENT: 0.53,
    }


def test_the_module_declares_what_it_needs_and_gives() -> None:
    organ = _module()

    assert ALVEOLAR_OXYGEN_TENSION in organ.required_signals()
    assert PULMONARY_BLOOD_FLOW in organ.required_signals()
    assert ARTERIAL_OXYGEN_CONTENT in organ.provided_signals()
    assert OXYGEN_UPTAKE in organ.provided_signals()


def test_its_own_states_are_the_capillary_contents() -> None:
    organ = _module()

    assert set(organ.initial_state().variables) == {
        "capillary_oxygen_content",
        "capillary_carbon_dioxide_content",
    }


@pytest.mark.parametrize("index", [0, 600, 1200, 1800])
def test_the_derivatives_match_the_reference(
    reference: dict[str, np.ndarray], index: int
) -> None:
    organ = _module()
    state = organ.initial_state()
    state.variables["capillary_oxygen_content"] = float(
        reference["pulmonary_GE_type.C_O2_p"][index]
    )
    state.variables["capillary_carbon_dioxide_content"] = float(
        reference["pulmonary_GE_type.C_CO2_p"][index]
    )

    result = organ.step(
        float(reference["time"][index]), {}, state, _inputs_at(reference, index)
    )

    # Against the reference's own reported rate, not against the equation
    # restated here: a test that recomputes the expression it is checking
    # passes when both copies are wrong the same way.
    assert result.derivatives["capillary_oxygen_content"] == pytest.approx(
        float(reference["d(pulmonary_GE_type.C_O2_p)/dt"][index]), rel=TOLERANCE
    )
    assert result.derivatives["capillary_carbon_dioxide_content"] == pytest.approx(
        float(reference["d(pulmonary_GE_type.C_CO2_p)/dt"][index]), rel=TOLERANCE
    )


@pytest.mark.parametrize("index", [0, 600, 1200, 1800])
def test_the_exchange_rates_match_the_reference(
    reference: dict[str, np.ndarray], index: int
) -> None:
    organ = _module()
    state = organ.initial_state()
    state.variables["capillary_oxygen_content"] = float(
        reference["pulmonary_GE_type.C_O2_p"][index]
    )
    state.variables["capillary_carbon_dioxide_content"] = float(
        reference["pulmonary_GE_type.C_CO2_p"][index]
    )

    result = organ.step(
        float(reference["time"][index]), {}, state, _inputs_at(reference, index)
    )

    assert result.signals[OXYGEN_UPTAKE] == pytest.approx(
        float(reference["pulmonary_GE_type.M_O2"][index]), rel=TOLERANCE
    )
    assert result.signals[CARBON_DIOXIDE_OUTPUT] == pytest.approx(
        float(reference["pulmonary_GE_type.M_CO2"][index]), rel=TOLERANCE
    )


@pytest.mark.parametrize("index", [0, 600, 1200, 1800])
def test_the_arterial_contents_match_the_reference(
    reference: dict[str, np.ndarray], index: int
) -> None:
    organ = _module()
    state = organ.initial_state()
    state.variables["capillary_oxygen_content"] = float(
        reference["pulmonary_GE_type.C_O2_p"][index]
    )
    state.variables["capillary_carbon_dioxide_content"] = float(
        reference["pulmonary_GE_type.C_CO2_p"][index]
    )

    result = organ.step(
        float(reference["time"][index]), {}, state, _inputs_at(reference, index)
    )

    assert result.signals[ARTERIAL_OXYGEN_CONTENT] == pytest.approx(
        float(reference["pulmonary_GE_type.C_O2_a"][index]), rel=TOLERANCE
    )
    assert result.signals[ARTERIAL_CARBON_DIOXIDE_CONTENT] == pytest.approx(
        float(reference["pulmonary_GE_type.C_CO2_a"][index]), rel=TOLERANCE
    )


def test_the_saturation_it_publishes_replaces_a_constant(
    reference: dict[str, np.ndarray],
) -> None:
    """The point of the coupling: a real saturation, not 0.98.

    The cardiovascular TissueMetabolism pins SpO_2 at 0.98. This module
    computes it from the alveolar gas, and at the rig's resting point it
    lands near that value without being told to -- which is what makes the
    substitution defensible rather than disruptive.
    """
    organ = _module()
    state = organ.initial_state()
    state.variables["capillary_oxygen_content"] = float(
        reference["pulmonary_GE_type.C_O2_p"][-1]
    )
    state.variables["capillary_carbon_dioxide_content"] = float(
        reference["pulmonary_GE_type.C_CO2_p"][-1]
    )

    result = organ.step(180.0, {}, state, _inputs_at(reference, -1))

    assert 0.95 < result.signals[ARTERIAL_OXYGEN_SATURATION] <= 1.0
