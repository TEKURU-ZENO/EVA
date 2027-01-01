"""EVA's alveolar and dead-space gas, against the generated reference."""

from __future__ import annotations

import numpy as np
import pytest

from backend.organs.respiratory.alveolar import (
    ALVEOLAR_GAS_PARAMETERS,
    AlveolarGas,
)
from backend.organs.respiratory.signals import (
    ALVEOLAR_CARBON_DIOXIDE_TENSION,
    ALVEOLAR_OXYGEN_TENSION,
    ALVEOLAR_VOLUME,
    BRONCHIAL_FLOW,
    CARBON_DIOXIDE_OUTPUT,
    DEAD_SPACE_VOLUME,
    MOUTH_FLOW,
    OXYGEN_UPTAKE,
)
from backend.simulation.core.capability import Capability
from backend.simulation.standards.respiratory_reference import (
    simulate_respiratory_reference,
)

TOLERANCE = 1e-9

#: The reference's own names for the four states and the inputs they need.
_STATES = {
    "dead_space_oxygen_fraction": "respiratory_gas_transport_type.F_O2_D",
    "dead_space_carbon_dioxide_fraction": "respiratory_gas_transport_type.F_CO2_D",
    "alveolar_oxygen_fraction": "respiratory_gas_transport_type.F_O2_A",
    "alveolar_carbon_dioxide_fraction": "respiratory_gas_transport_type.F_CO2_A",
}


@pytest.fixture(scope="module")
def reference() -> dict[str, np.ndarray]:
    return simulate_respiratory_reference(t_end=180.0, samples=1801, composition="rig")


def _module() -> AlveolarGas:
    organ = AlveolarGas()
    organ.initialize(ALVEOLAR_GAS_PARAMETERS, organ.initial_state())
    organ.validate()
    return organ


def _stepped(reference: dict[str, np.ndarray], index: int):
    organ = _module()
    state = organ.initial_state()
    for own, theirs in _STATES.items():
        state.variables[own] = float(reference[theirs][index])

    return organ.step(
        float(reference["time"][index]),
        {},
        state,
        {
            MOUTH_FLOW: float(reference["simple_lung_bond_graph_type.v_ml"][index]),
            BRONCHIAL_FLOW: float(reference["simple_lung_bond_graph_type.v_bA"][index]),
            DEAD_SPACE_VOLUME: float(
                reference["simple_lung_bond_graph_type.q_D"][index]
            ),
            ALVEOLAR_VOLUME: float(reference["simple_lung_bond_graph_type.q_A"][index]),
            OXYGEN_UPTAKE: float(reference["pulmonary_GE_type.M_O2"][index]),
            CARBON_DIOXIDE_OUTPUT: float(reference["pulmonary_GE_type.M_CO2"][index]),
        },
    )


def test_it_consents_to_being_solved_in_a_cycle() -> None:
    """Without this the engine refuses the pair, and says why."""
    assert Capability.IMPLICIT_SIGNALS in _module().capabilities()


@pytest.mark.parametrize("index", [0, 450, 900, 1350, 1800])
def test_the_alveolar_tensions_match_the_reference(
    reference: dict[str, np.ndarray], index: int
) -> None:
    result = _stepped(reference, index)

    assert result.signals[ALVEOLAR_OXYGEN_TENSION] == pytest.approx(
        float(reference["respiratory_gas_transport_type.P_O2_A"][index]),
        rel=TOLERANCE,
    )
    assert result.signals[ALVEOLAR_CARBON_DIOXIDE_TENSION] == pytest.approx(
        float(reference["respiratory_gas_transport_type.P_CO2_A"][index]),
        rel=TOLERANCE,
    )


@pytest.mark.parametrize("index", [0, 450, 900, 1350, 1800])
def test_every_derivative_matches_the_reference(
    reference: dict[str, np.ndarray], index: int
) -> None:
    result = _stepped(reference, index)

    for own, theirs in _STATES.items():
        expected = reference[f"d({theirs})/dt"][index]
        assert result.derivatives[own] == pytest.approx(
            float(expected), rel=TOLERANCE, abs=1e-15
        ), own


def test_the_dry_gas_correction_is_applied(
    reference: dict[str, np.ndarray],
) -> None:
    """A fraction read as a pressure ratio overstates the tension by 6%."""
    result = _stepped(reference, 1800)

    fraction = float(reference["respiratory_gas_transport_type.F_O2_A"][1800])
    uncorrected = fraction * 101300.0

    assert result.signals[ALVEOLAR_OXYGEN_TENSION] < uncorrected
    assert result.signals[ALVEOLAR_OXYGEN_TENSION] == pytest.approx(
        fraction * (101300.0 - 6266.15)
    )
