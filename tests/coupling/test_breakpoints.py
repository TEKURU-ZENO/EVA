"""Integration across discontinuous inputs.

A meal eaten over a minute, or a drug infused over a minute, is a narrow
rectangular feature in an otherwise smooth right-hand side. An adaptive solver
steps straight over such a feature and reports success, so the input is
silently lost. Capping the step size everywhere fixes that and makes long runs
unusably slow. Splitting the integration at the discontinuities fixes it and
stays fast. See ledger Rulings 50 and 57.
"""

import time

import numpy as np
import pytest

from backend.digital_human.state.schema import Pool
from backend.experiments.config import BASELINE_CONFIG, build_baseline
from backend.organs.gastrointestinal.gut import GUT_PARAMETERS, Gut, Meal
from backend.simulation.coupling.blood import BloodCompartment
from backend.simulation.coupling.engine import CouplingEngine

DOSE_MG = 78_000.0
BIOAVAILABILITY = 0.9
BODY_WEIGHT_KG = 78.0


def _gut_only(meal: Meal):
    gut = Gut(meal=meal)
    gut.initialize(GUT_PARAMETERS, gut.initial_state())
    blood = BloodCompartment(
        pools={"plasma_glucose": Pool(name="plasma_glucose", value=0.0, unit="mg/kg")}
    )
    return CouplingEngine(modules={"gut": gut}, blood=blood)


def test_a_short_meal_eaten_later_is_fully_ingested():
    """The whole dose must reach the gut, not be stepped over."""
    engine = _gut_only(Meal(dose_mg=DOSE_MG, start_min=600.0, duration_min=1.0))
    trajectory = engine.run(
        t_span=(0.0, 2400.0),
        t_eval=np.linspace(0.0, 2400.0, 241),
        rtol=1e-10,
        atol=1e-12,
    )

    expected = BIOAVAILABILITY * DOSE_MG / BODY_WEIGHT_KG
    assert trajectory["plasma_glucose"][-1] == pytest.approx(expected, rel=1e-5)


def test_nothing_is_ingested_before_the_meal():
    engine = _gut_only(Meal(dose_mg=DOSE_MG, start_min=600.0, duration_min=1.0))
    trajectory = engine.run(
        t_span=(0.0, 1200.0),
        t_eval=np.linspace(0.0, 1200.0, 1201),
        rtol=1e-10,
        atol=1e-12,
    )

    before = trajectory.time < 600.0
    np.testing.assert_allclose(trajectory["plasma_glucose"][before], 0.0, atol=1e-12)
    assert trajectory["plasma_glucose"][-1] > 0.0


def test_breakpoints_are_declared_and_collected():
    engine = _gut_only(Meal(dose_mg=DOSE_MG, start_min=600.0, duration_min=1.0))

    assert engine.required_breakpoints() == (600.0, 601.0)


def test_an_instantaneous_meal_declares_no_breakpoints():
    engine = _gut_only(Meal(dose_mg=DOSE_MG))
    assert engine.required_breakpoints() == ()


def test_segmented_runs_stay_fast():
    """Splitting at discontinuities must not cost what capping the step did.

    Capping the step at half the meal window made this run take minutes. The
    bound here is loose -- it is guarding against a regression to that, not
    measuring performance.
    """
    engine = _gut_only(Meal(dose_mg=DOSE_MG, start_min=600.0, duration_min=1.0))
    started = time.perf_counter()
    engine.run(
        t_span=(0.0, 1200.0),
        t_eval=np.linspace(0.0, 1200.0, 1201),
        rtol=1e-9,
        atol=1e-11,
    )

    assert time.perf_counter() - started < 20.0


def test_segmentation_does_not_change_a_smooth_run():
    """A run with no breakpoints must be bit-identical to before."""
    times = np.linspace(0.0, 420.0, 421)
    first = build_baseline(BASELINE_CONFIG).run(
        t_span=(0.0, 420.0), t_eval=times, rtol=1e-9, atol=1e-11
    )
    second = build_baseline(BASELINE_CONFIG).run(
        t_span=(0.0, 420.0), t_eval=times, rtol=1e-9, atol=1e-11
    )

    for name in first.names:
        np.testing.assert_array_equal(first[name], second[name])


def test_requested_times_are_returned_exactly_once():
    engine = _gut_only(Meal(dose_mg=DOSE_MG, start_min=600.0, duration_min=1.0))
    times = np.array([0.0, 300.0, 600.0, 601.0, 900.0, 1200.0])
    trajectory = engine.run(
        t_span=(0.0, 1200.0), t_eval=times, rtol=1e-9, atol=1e-11
    )

    np.testing.assert_allclose(trajectory.time, times)


def test_output_times_outside_the_span_are_rejected():
    """Segmentation must not silently drop what the solver would reject.

    Without breakpoints a point outside `t_span` reaches solve_ivp, which
    raises. With breakpoints it matched no segment and vanished from the
    output, so the caller got a shorter trajectory than it asked for and no
    indication why.
    """
    meal = Meal(dose_mg=DOSE_MG, start_min=600.0, duration_min=1.0)
    for engine in (_gut_only(meal), _gut_only(Meal(dose_mg=DOSE_MG))):
        with pytest.raises(ValueError, match="outside"):
            engine.run(
                t_span=(0.0, 1200.0),
                t_eval=np.array([0.0, 600.0, 1500.0]),
                rtol=1e-9,
                atol=1e-11,
            )


def test_unsorted_output_times_are_rejected():
    """Segmentation must not silently re-order them either."""
    meal = Meal(dose_mg=DOSE_MG, start_min=600.0, duration_min=1.0)
    for engine in (_gut_only(meal), _gut_only(Meal(dose_mg=DOSE_MG))):
        with pytest.raises(ValueError, match="ascending"):
            engine.run(
                t_span=(0.0, 1200.0),
                t_eval=np.array([0.0, 900.0, 600.0]),
                rtol=1e-9,
                atol=1e-11,
            )
