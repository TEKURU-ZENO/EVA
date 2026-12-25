"""The renal module: glucose excretion above the reabsorption threshold."""

import pytest

from backend.digital_human.state.schema import OrganState
from backend.organs.renal.kidney import KIDNEY_PARAMETERS, Kidney

#: Basal plasma glucose mass, read from BIOMD0000000379.
BASAL_PLASMA_GLUCOSE_MG_KG = 178.0

#: Peak plasma glucose mass over the reference meal, measured from the
#: reference simulation: still below the threshold.
PEAK_PLASMA_GLUCOSE_MG_KG = 308.216


def _kidney() -> Kidney:
    kidney = Kidney()
    kidney.initialize(KIDNEY_PARAMETERS, kidney.initial_state())
    return kidney


def _excretion(kidney: Kidney, plasma_glucose: float) -> float:
    result = kidney.step(
        0.0,
        {"plasma_glucose": plasma_glucose},
        OrganState(variables={}, units={}),
        {},
    )
    return -result.fluxes["plasma_glucose"]


def test_no_excretion_below_threshold():
    """A healthy kidney reabsorbs all of it. Exactly zero, not nearly zero."""
    kidney = _kidney()
    threshold = KIDNEY_PARAMETERS.require("k_e2")

    for glucose in (
        0.0,
        BASAL_PLASMA_GLUCOSE_MG_KG,
        PEAK_PLASMA_GLUCOSE_MG_KG,
        threshold,
    ):
        assert _excretion(kidney, glucose) == 0.0, f"excreted at {glucose} mg/kg"
        assert kidney.get_outputs()["excretion"] == 0.0


def test_excretion_above_threshold_is_positive_and_monotone():
    kidney = _kidney()
    threshold = KIDNEY_PARAMETERS.require("k_e2")

    excretions = [
        _excretion(kidney, threshold + excess) for excess in (1.0, 50.0, 200.0)
    ]

    assert all(value > 0.0 for value in excretions)
    assert excretions == sorted(excretions)


def test_excretion_matches_the_published_rate_above_threshold():
    """Slope is k_e1, offset is k_e2 -- the parameters the SBML never uses."""
    kidney = _kidney()
    rate = KIDNEY_PARAMETERS.require("k_e1")
    threshold = KIDNEY_PARAMETERS.require("k_e2")

    assert _excretion(kidney, threshold + 100.0) == pytest.approx(
        rate * 100.0, rel=1e-12
    )


def test_excretion_is_continuous_at_the_threshold():
    """No jump where the rule switches on; a jump would stiffen the solver."""
    kidney = _kidney()
    threshold = KIDNEY_PARAMETERS.require("k_e2")

    assert _excretion(kidney, threshold + 1e-9) == pytest.approx(
        0.0, abs=1e-12
    )


def test_conforms_to_contract(assert_conforms_to_contract):
    assert_conforms_to_contract(_kidney())
