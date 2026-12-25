"""The endocrine module: beta-cell insulin secretion."""

import pytest

from backend.digital_human.state.schema import OrganState
from backend.organs.circulatory.distribution import (
    GLUCOSE_DISTRIBUTION_PARAMETERS,
    PLASMA_GLUCOSE_CONCENTRATION,
)
from backend.organs.endocrine.pancreas import PANCREAS_PARAMETERS, Pancreas
from backend.organs.hepatic.liver import PANCREATIC_SECRETION
from backend.simulation.coupling.engine import RATE_PREFIX

#: Basal values read from BIOMD0000000379.
BASAL_GLUCOSE_MG_DL = 94.680851063829785
BASAL_PORTAL_INSULIN_PMOL_KG = 3.6
BASAL_SECRETION_PMOL_KG_MIN = 1.8

GLUCOSE_RATE_SIGNAL = f"{RATE_PREFIX}plasma_glucose"


def _pancreas(provision: float = 0.0) -> Pancreas:
    pancreas = Pancreas()
    pancreas.initialize(
        PANCREAS_PARAMETERS,
        OrganState(variables={"Y": provision}, units={"Y": "pmol/kg/min"}),
    )
    return pancreas


def _step(
    pancreas: Pancreas,
    *,
    glucose: float = BASAL_GLUCOSE_MG_DL,
    glucose_rate: float = 0.0,
    portal_insulin: float = BASAL_PORTAL_INSULIN_PMOL_KG,
    provision: float = 0.0,
):
    return pancreas.step(
        0.0,
        {"portal_insulin": portal_insulin},
        OrganState(variables={"Y": provision}, units={"Y": "pmol/kg/min"}),
        {
            PLASMA_GLUCOSE_CONCENTRATION: glucose,
            GLUCOSE_RATE_SIGNAL: glucose_rate,
        },
    )


def test_basal_secretion_at_basal_glucose():
    """At basal portal insulin, secretion is the published basal rate."""
    pancreas = _pancreas()
    result = _step(pancreas)

    assert result.signals[PANCREATIC_SECRETION] == pytest.approx(
        BASAL_SECRETION_PMOL_KG_MIN, rel=1e-6
    )
    assert pancreas.get_outputs()["secretion"] == pytest.approx(
        BASAL_SECRETION_PMOL_KG_MIN, rel=1e-6
    )


def test_secretion_into_portal_is_the_published_basal_rate():
    """With glucose steady and no provision, S_po falls back to S_b."""
    pancreas = _pancreas()
    _step(pancreas)

    assert pancreas.get_outputs()["secretion_into_portal"] == pytest.approx(
        PANCREAS_PARAMETERS.require("S_b"), rel=1e-12
    )


def test_dynamic_component_responds_to_rate_of_change():
    """Rising glucose secretes more than the same glucose held steady.

    This is the derivative term, and the reason the pancreas consumes a pool
    *rate* rather than a pool value.
    """
    pancreas = _pancreas()

    _step(pancreas, glucose_rate=0.0)
    steady = pancreas.get_outputs()["secretion_into_portal"]

    _step(pancreas, glucose_rate=2.0)
    rising = pancreas.get_outputs()["secretion_into_portal"]

    assert rising > steady


def test_rate_signal_enters_secretion_with_the_published_gain():
    """The derivative term is K times the rate, in concentration units."""
    rate = 1.5
    pancreas = _pancreas()
    _step(pancreas, glucose_rate=rate, provision=0.4)

    expected = (
        0.4
        + PANCREAS_PARAMETERS.require("K")
        * rate
        / GLUCOSE_DISTRIBUTION_PARAMETERS.require("V_G")
        + PANCREAS_PARAMETERS.require("S_b")
    )
    assert pancreas.get_outputs()["secretion_into_portal"] == pytest.approx(
        expected, rel=1e-12
    )


def test_static_component_increases_with_glucose():
    """Higher glucose drives the provision signal up, not down."""
    pancreas = _pancreas()

    rates = [
        _step(pancreas, glucose=glucose, provision=0.0).derivatives["Y"]
        for glucose in (80.0, 95.0, 120.0, 200.0)
    ]

    assert rates == sorted(rates), f"provision response not monotone: {rates}"
    assert rates[-1] > rates[0]


def test_secretion_non_negative():
    """Starved of glucose, the beta cell stops; it does not run backwards.

    The curated SBML declares S_b_minus = -1.8 and never uses it; the paper
    floors the provision target there, which is what keeps secretion at or
    above zero. See ledger Ruling 37.
    """
    pancreas = _pancreas()
    floor = -PANCREAS_PARAMETERS.require("S_b")

    result = _step(pancreas, glucose=10.0, provision=floor)

    assert pancreas.get_outputs()["secretion_into_portal"] >= 0.0
    assert result.derivatives["Y"] == pytest.approx(0.0, abs=1e-12), (
        "at the floor with glucose far below basal, provision must rest"
    )


def test_provision_target_is_floored_below_basal_glucose():
    """Without the floor, very low glucose would drive Y arbitrarily low."""
    pancreas = _pancreas()
    alpha = PANCREAS_PARAMETERS.require("alpha")
    floor = -PANCREAS_PARAMETERS.require("S_b")

    at_zero_glucose = _step(pancreas, glucose=0.0, provision=0.0).derivatives["Y"]

    assert at_zero_glucose == pytest.approx(-alpha * (0.0 - floor), rel=1e-12)


def test_conforms_to_contract(assert_conforms_to_contract):
    assert_conforms_to_contract(_pancreas())
