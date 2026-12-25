"""The gastro-intestinal module: ingestion, gastric emptying, absorption.

Equations and parameters are transcribed from BIOMD0000000379; see the module
docstring for the mapping and ledger Ruling 26 for why the paper itself could
not be used as the cross-check.
"""

import numpy as np
import pytest
from pydantic import ValidationError

from backend.digital_human.state.schema import Pool
from backend.organs.gastrointestinal.gut import GUT_PARAMETERS, Gut, Meal
from backend.simulation.coupling.blood import BloodCompartment
from backend.simulation.coupling.engine import CouplingEngine

#: The reference meal: 78 g of glucose, swallowed at once, in a 78 kg subject.
REFERENCE_DOSE_MG = 78_000.0

#: Bioavailability f and body weight BW, both from the reference model.
BIOAVAILABILITY = 0.9
BODY_WEIGHT_KG = 78.0


def _gut(meal: Meal) -> Gut:
    gut = Gut(meal=meal)
    gut.initialize(GUT_PARAMETERS, gut.initial_state())
    return gut


def _run(gut: Gut, horizon: float, points: int = 2001):
    """Integrate the gut alone, with plasma glucose starting empty.

    Nothing else contributes to or removes from the pool, so its value at any
    time is exactly the integral of Ra -- computed by the stiff solver rather
    than by quadrature over samples.
    """
    blood = BloodCompartment(
        pools={
            "plasma_glucose": Pool(name="plasma_glucose", value=0.0, unit="mg/kg")
        }
    )
    engine = CouplingEngine(modules={"gut": gut}, blood=blood)
    return engine.run(
        t_span=(0.0, horizon),
        t_eval=np.linspace(0.0, horizon, points),
        rtol=1e-10,
        atol=1e-12,
    )


def test_zero_dose_gives_no_appearance():
    """A meal of nothing must appear as nothing, not divide by zero.

    The emptying rate's shape parameters are scaled by the dose, so a zero
    dose puts a zero in a denominator of the published formula.
    """
    gut = _gut(Meal(dose_mg=0.0, start_min=0.0, duration_min=0.0))
    state = gut.initial_state()

    for t in (0.0, 1.0, 30.0, 120.0, 600.0):
        result = gut.step(t, {}, state, {})
        assert result.fluxes["plasma_glucose"] == 0.0, f"appearance at t={t}"
        assert gut.get_outputs()["Ra"] == 0.0


def test_negative_duration_rejected():
    with pytest.raises(ValidationError):
        Meal(dose_mg=REFERENCE_DOSE_MG, start_min=0.0, duration_min=-1.0)


def test_negative_dose_rejected():
    with pytest.raises(ValidationError):
        Meal(dose_mg=-1.0, start_min=0.0, duration_min=0.0)


def test_all_ingested_glucose_appears():
    """Over a long enough window, f times the dose reaches plasma.

    The plan said 600 minutes to 1e-6; the reference model leaves 101 mg
    undigested at 600 min, a 1.3e-3 shortfall. 1200 min is what full emptying
    actually takes. See ledger Ruling 29.
    """
    gut = _gut(Meal(dose_mg=REFERENCE_DOSE_MG, start_min=0.0, duration_min=0.0))
    trajectory = _run(gut, horizon=1200.0)

    expected = BIOAVAILABILITY * REFERENCE_DOSE_MG / BODY_WEIGHT_KG
    assert trajectory["plasma_glucose"][-1] == pytest.approx(expected, rel=1e-6)


def test_gut_conserves_mass_at_every_time():
    """Appeared glucose plus undigested glucose equals the dose, always.

    This is the invariant the previous test only reaches in the limit: no
    glucose is created or lost between the three compartments and plasma.
    """
    gut = _gut(Meal(dose_mg=REFERENCE_DOSE_MG, start_min=0.0, duration_min=0.0))
    trajectory = _run(gut, horizon=1200.0)

    appeared_mg = (
        trajectory["plasma_glucose"] * BODY_WEIGHT_KG / BIOAVAILABILITY
    )
    undigested_mg = (
        trajectory["gut.Q_sto1"] + trajectory["gut.Q_sto2"] + trajectory["gut.Q_gut"]
    )

    np.testing.assert_allclose(
        appeared_mg + undigested_mg, REFERENCE_DOSE_MG, rtol=1e-8
    )


def test_instantaneous_meal_loads_the_published_initial_condition():
    """A meal swallowed at once puts the whole dose in the solid stomach.

    This is what makes the equivalence test possible: the reference model has
    no ingestion rate, only this initial condition.
    """
    gut = _gut(Meal(dose_mg=REFERENCE_DOSE_MG, start_min=0.0, duration_min=0.0))
    state = gut.initial_state()

    assert state.variables["Q_sto1"] == REFERENCE_DOSE_MG
    assert state.variables["Q_sto2"] == 0.0
    assert state.variables["Q_gut"] == 0.0


def test_appearance_is_delayed_then_peaks():
    """Nothing appears the instant you swallow; the peak comes within 2 h."""
    gut = _gut(Meal(dose_mg=REFERENCE_DOSE_MG, start_min=0.0, duration_min=0.0))
    trajectory = _run(gut, horizon=420.0, points=421)

    k_abs = GUT_PARAMETERS.require("k_abs")
    appearance = (
        BIOAVAILABILITY * k_abs * trajectory["gut.Q_gut"] / BODY_WEIGHT_KG
    )

    assert appearance[0] == 0.0, "glucose cannot appear before it is absorbed"
    assert appearance[10] > 0.0, "absorption must begin"
    peak_minute = float(trajectory.time[int(np.argmax(appearance))])
    assert 0.0 < peak_minute < 120.0, f"peak at {peak_minute} min"


def test_conforms_to_contract(assert_conforms_to_contract):
    gut = _gut(Meal(dose_mg=REFERENCE_DOSE_MG, start_min=0.0, duration_min=0.0))
    assert_conforms_to_contract(gut)
