"""The hepatic module: endogenous glucose production and insulin extraction."""

import numpy as np
import pytest

from backend.digital_human.state.schema import OrganState, Pool
from backend.organs.circulatory.distribution import (
    PLASMA_INSULIN_CONCENTRATION,
)
from backend.organs.hepatic.liver import LIVER_PARAMETERS, Liver
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.coupling.blood import BloodCompartment
from backend.simulation.coupling.engine import CouplingEngine

#: Basal values read from BIOMD0000000379.
BASAL_PLASMA_GLUCOSE_MG_KG = 178.0
BASAL_PORTAL_INSULIN_PMOL_KG = 3.6
BASAL_LIVER_INSULIN_PMOL_KG = 4.5
BASAL_INSULIN_PMOL_L = 25.0
BASAL_SECRETION_PMOL_KG_MIN = 1.8

#: Values the reference model computes at basal, to full precision.
BASAL_EGP_MG_KG_MIN = 1.87872
BASAL_HEPATIC_EXTRACTION = 0.59238
BASAL_M3 = 0.276120406260733


class ConstantEndocrineSignals(OrganSimulator):
    """Test stub: holds plasma insulin and secretion at fixed values.

    The liver consumes both as signals. In the assembled model they come from
    the distribution and pancreas modules; here they are clamped so the
    liver's own behaviour can be read in isolation.
    """

    name = "endocrine_stub"

    def __init__(self, insulin: float, secretion: float):
        self._insulin = insulin
        self._secretion = secretion

    def required_pools(self):
        return frozenset()

    def contributed_pools(self):
        return frozenset()

    def provided_signals(self):
        return frozenset({PLASMA_INSULIN_CONCENTRATION})

    def initial_state(self):
        return OrganState(variables={}, units={})

    def _compute(self, t, inputs, state, signals):
        return OrganDerivatives(
            derivatives={},
            signals={PLASMA_INSULIN_CONCENTRATION: self._insulin},
        )

    def get_outputs(self):
        return {}

    def validate(self):
        return None


def _liver(initial_delay: float = BASAL_INSULIN_PMOL_L) -> Liver:
    liver = Liver()
    state = OrganState(
        variables={"I_1": initial_delay, "I_d": initial_delay},
        units={"I_1": "pmol/L", "I_d": "pmol/L"},
    )
    liver.initialize(LIVER_PARAMETERS, state)
    return liver


def _step(
    liver: Liver,
    *,
    plasma_glucose: float = BASAL_PLASMA_GLUCOSE_MG_KG,
    portal_insulin: float = BASAL_PORTAL_INSULIN_PMOL_KG,
    liver_insulin: float = BASAL_LIVER_INSULIN_PMOL_KG,
    delayed_insulin: float = BASAL_INSULIN_PMOL_L,
    insulin: float = BASAL_INSULIN_PMOL_L,
    secretion: float = BASAL_SECRETION_PMOL_KG_MIN,
):
    state = OrganState(
        variables={"I_1": delayed_insulin, "I_d": delayed_insulin},
        units={"I_1": "pmol/L", "I_d": "pmol/L"},
    )
    return liver.step(
        0.0,
        {
            "plasma_glucose": plasma_glucose,
            "portal_insulin": portal_insulin,
            "liver_insulin": liver_insulin,
        },
        state,
        {PLASMA_INSULIN_CONCENTRATION: insulin},
    )


def test_basal_egp_at_steady_state():
    """At the published basal state, EGP is the published basal value."""
    liver = _liver()
    _step(liver)

    assert liver.get_outputs()["egp"] == pytest.approx(
        BASAL_EGP_MG_KG_MIN, rel=1e-6
    )


def test_egp_suppressed_by_insulin():
    """Insulin tells the liver to stop producing glucose."""
    liver = _liver()

    _step(liver)
    basal = liver.get_outputs()["egp"]

    _step(
        liver,
        delayed_insulin=2 * BASAL_INSULIN_PMOL_L,
        portal_insulin=2 * BASAL_PORTAL_INSULIN_PMOL_KG,
    )
    suppressed = liver.get_outputs()["egp"]

    assert suppressed < basal


def test_egp_is_non_negative():
    """A liver cannot consume glucose through its production pathway.

    The reference SBML has no clamp here; the paper constrains EGP to be
    non-negative. See ledger Ruling 34.
    """
    liver = _liver()
    # Through the delayed insulin signal only: portal insulin also sets the
    # secretion rate, and an absurd value there is a different failure.
    result = _step(liver, delayed_insulin=10_000.0)

    assert liver.get_outputs()["egp"] == 0.0
    assert result.fluxes["plasma_glucose"] == 0.0


def test_hepatic_extraction_matches_the_published_basal():
    """Extraction is driven by secretion, derived from the portal pool.

    Basal portal insulin of 3.6 pmol/kg at gamma = 0.5 is a secretion rate of
    1.8 pmol/kg/min, which is the published basal value.
    """
    liver = _liver()
    _step(liver)
    outputs = liver.get_outputs()

    assert outputs["hepatic_extraction"] == pytest.approx(
        BASAL_HEPATIC_EXTRACTION, rel=1e-9
    )
    assert outputs["m_3"] == pytest.approx(BASAL_M3, rel=1e-9)


def test_extraction_removes_insulin_from_the_liver_pool():
    liver = _liver()
    result = _step(liver)

    assert result.fluxes["liver_insulin"] == pytest.approx(
        -BASAL_M3 * BASAL_LIVER_INSULIN_PMOL_KG, rel=1e-9
    )


def test_delayed_insulin_signal_lags():
    """A step in plasma insulin reaches the liver's EGP signal slowly.

    Two cascaded first-order lags, so the delayed signal must take longer to
    reach 63% of the step than a single lag of the same rate would.
    """
    stepped = 2 * BASAL_INSULIN_PMOL_L
    liver = _liver()
    blood = BloodCompartment(
        pools={
            "plasma_glucose": Pool(
                name="plasma_glucose", value=BASAL_PLASMA_GLUCOSE_MG_KG, unit="mg/kg"
            ),
            "portal_insulin": Pool(
                name="portal_insulin",
                value=BASAL_PORTAL_INSULIN_PMOL_KG,
                unit="pmol/kg",
            ),
            "liver_insulin": Pool(
                name="liver_insulin",
                value=BASAL_LIVER_INSULIN_PMOL_KG,
                unit="pmol/kg",
            ),
        }
    )
    engine = CouplingEngine(
        modules={
            "liver": liver,
            "stub": ConstantEndocrineSignals(
                insulin=stepped, secretion=BASAL_SECRETION_PMOL_KG_MIN
            ),
        },
        blood=blood,
    )
    trajectory = engine.run(
        t_span=(0.0, 1000.0),
        t_eval=np.linspace(0.0, 1000.0, 10_001),
        rtol=1e-10,
        atol=1e-12,
    )

    delayed = trajectory["liver.I_d"]
    assert delayed[0] == pytest.approx(BASAL_INSULIN_PMOL_L)
    assert np.all(np.diff(delayed) > 0), "the delayed signal must rise to the step"

    threshold = BASAL_INSULIN_PMOL_L + 0.63 * (stepped - BASAL_INSULIN_PMOL_L)
    crossing = float(trajectory.time[int(np.argmax(delayed >= threshold))])
    single_lag_time = 1.0 / LIVER_PARAMETERS.require("k_i")

    assert crossing > single_lag_time, (
        f"two lags reached 63% at {crossing} min, no slower than one lag's "
        f"{single_lag_time} min"
    )


def test_conforms_to_contract(assert_conforms_to_contract):
    assert_conforms_to_contract(_liver())
