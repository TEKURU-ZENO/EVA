"""The seam between the two systems.

WP-05's second acceptance clause: respiratory outputs connect to the
cardiovascular model. These tests check that the connection is real -- that
the saturation the cardiovascular system uses now comes from the respiratory
one -- and that making it did not disturb the cardiovascular reproduction.
"""

from __future__ import annotations

import pytest

from backend.organs.cardiovascular.metabolism import (
    ARTERIAL_OXYGEN_CONTENT,
    OXYGEN_DELIVERY,
    TISSUE_METABOLISM_PARAMETERS,
    TissueMetabolism,
)
from backend.organs.cardiovascular.signals import (
    PULMONARY_CAPILLARY_FLOW,
    SYSTEMIC_CAPILLARY_FLOW,
)
from backend.organs.respiratory.coupling import (
    CUBIC_METRES_PER_MILLILITRE,
    OxygenCoupledTissueMetabolism,
    PulmonaryFlowBridge,
)
from backend.organs.respiratory.signals import (
    ARTERIAL_OXYGEN_SATURATION,
    PULMONARY_BLOOD_FLOW,
)


def _coupled() -> OxygenCoupledTissueMetabolism:
    organ = OxygenCoupledTissueMetabolism()
    organ.initialize(TISSUE_METABOLISM_PARAMETERS, organ.initial_state())
    organ.validate()
    return organ


def _uncoupled() -> TissueMetabolism:
    organ = TissueMetabolism()
    organ.initialize(TISSUE_METABOLISM_PARAMETERS, organ.initial_state())
    organ.validate()
    return organ


def _bridge() -> PulmonaryFlowBridge:
    organ = PulmonaryFlowBridge()
    organ.initialize(TISSUE_METABOLISM_PARAMETERS, organ.initial_state())
    organ.validate()
    return organ


def test_the_bridge_converts_millilitres_to_cubic_metres() -> None:
    result = _bridge().step(
        0.0, {}, _bridge().initial_state(), {PULMONARY_CAPILLARY_FLOW: 83.3333}
    )

    assert result.signals[PULMONARY_BLOOD_FLOW] == pytest.approx(
        83.3333 * CUBIC_METRES_PER_MILLILITRE
    )


def test_the_uncoupled_module_still_assumes_a_constant_saturation() -> None:
    """The cardiovascular reproduction depends on this staying exactly 0.98."""
    organ = _uncoupled()

    result = organ.step(
        0.0,
        {"oxygen_consumption": 0.0, "oxygen_debt": 0.0},
        organ.initial_state(),
        {SYSTEMIC_CAPILLARY_FLOW: 90.0},
    )

    assert result.signals[ARTERIAL_OXYGEN_CONTENT] == pytest.approx(
        143.0 * 1.34 * 0.98 / 1000.0
    )


def test_the_coupled_module_requires_the_measured_saturation() -> None:
    organ = _coupled()

    assert ARTERIAL_OXYGEN_SATURATION in organ.required_signals()
    assert organ.required_signal_units()[ARTERIAL_OXYGEN_SATURATION] == "dimensionless"


def test_the_two_agree_when_the_measurement_equals_the_assumption() -> None:
    """The coupling is a substitution, not a different model."""
    inputs = {"oxygen_consumption": 0.0, "oxygen_debt": 0.0}

    plain = _uncoupled()
    assumed = plain.step(
        0.0, inputs, plain.initial_state(), {SYSTEMIC_CAPILLARY_FLOW: 90.0}
    )

    coupled = _coupled()
    measured = coupled.step(
        0.0,
        inputs,
        coupled.initial_state(),
        {SYSTEMIC_CAPILLARY_FLOW: 90.0, ARTERIAL_OXYGEN_SATURATION: 0.98},
    )

    assert measured.signals[ARTERIAL_OXYGEN_CONTENT] == pytest.approx(
        assumed.signals[ARTERIAL_OXYGEN_CONTENT]
    )
    assert measured.fluxes["oxygen_consumption"] == pytest.approx(
        assumed.fluxes["oxygen_consumption"]
    )


def test_a_lower_saturation_lowers_oxygen_delivery() -> None:
    """Hypoxaemia reaches the circulation, which is the point of coupling."""
    # A debt already open, because `positive_gate` holds the debt at zero
    # until there is one: from rest, hypoxaemia lowers delivery before it
    # accumulates any debt, and asserting on a gated zero would prove nothing.
    inputs = {"oxygen_consumption": 0.0, "oxygen_debt": 1.0}
    organ = _coupled()

    healthy = organ.step(
        0.0,
        inputs,
        organ.initial_state(),
        {SYSTEMIC_CAPILLARY_FLOW: 90.0, ARTERIAL_OXYGEN_SATURATION: 0.98},
    )
    hypoxaemic = organ.step(
        0.0,
        inputs,
        organ.initial_state(),
        {SYSTEMIC_CAPILLARY_FLOW: 90.0, ARTERIAL_OXYGEN_SATURATION: 0.80},
    )

    assert (
        hypoxaemic.signals[ARTERIAL_OXYGEN_CONTENT]
        < healthy.signals[ARTERIAL_OXYGEN_CONTENT]
    )
    assert hypoxaemic.signals[OXYGEN_DELIVERY] < healthy.signals[OXYGEN_DELIVERY]
    assert hypoxaemic.fluxes["oxygen_debt"] > healthy.fluxes["oxygen_debt"]
