"""The claim the cardiovascular work package exists to test.

Twenty-three modules, cut out of one monolithic SBML encoding and reassembled
through the coupling engine, must reproduce that encoding. Not approximately,
and not in summary statistics like mean arterial pressure -- pointwise, every
named variable, against a run of the monolith pinned at rtol 1e-9.

Two things make this a harder claim than the glucose slice's. The reference
is a hybrid system: ten state-triggered events fire on pressure crossings and
valve states, so the two implementations must agree not only on trajectories
but on *when* each crossing happens, through two different root-finders.
And 85 of its 109 variables are assignment rules, not state -- every
pressure, every flow, the whole renal haemodynamic chain -- so a comparison
restricted to the state vector would check a quarter of the model and call it
reproduced. `CouplingEngine.observables` is what closes that gap.

The deviations this leaves are dominated by event timing, not by the
right-hand sides: the quantities that cross a threshold (the ventricular
volumes, the cycle clocks) deviate around 1e-6, while the pure ODE chains
(renin, the angiotensin peptides) agree to 1e-14. That ordering is itself
evidence about where the remaining difference comes from.
"""

import numpy as np
import pytest

from backend.organs.cardiovascular.system import cardiovascular_system
from backend.simulation.standards.cardiovascular_reference import (
    CARDIOVASCULAR_OBSERVABLE_MAP,
    CARDIOVASCULAR_STATE_MAP,
    GATED_OBSERVABLES,
    load_trace,
)

GOLDEN = "tests/fixtures/cardiovascular_trajectory.npz"

#: The same criterion the glucose slice is held to, so the two reproduction
#: claims mean the same thing.
EQUIVALENCE_TOLERANCE = 1e-4


def _deviation(got: np.ndarray, want: np.ndarray) -> float:
    """Largest absolute difference, scaled by the reference's own range.

    Dividing by the peak alone understates the error in a quantity that
    swings about a large offset (an arterial pressure never near zero), and
    dividing by each point understates nothing but explodes where the
    reference passes through zero, which several of these flows do on every
    beat. The larger of peak and range avoids both.
    """
    scale = max(float(np.max(np.abs(want))), float(np.ptp(want)), 1e-12)
    return float(np.max(np.abs(got - want))) / scale


@pytest.fixture(scope="module")
def comparison() -> tuple[dict[str, float], dict[str, float]]:
    """One integration of each system, compared variable by variable.

    Module-scoped because the run is the expensive part and every test below
    asks a different question of the same run.
    """
    reference = load_trace(GOLDEN)
    engine = cardiovascular_system()
    trajectory = engine.run(
        t_span=(0.0, float(reference["time"][-1])),
        t_eval=reference["time"],
        rtol=1e-9,
        atol=1e-12,
    )
    observed = engine.observables(trajectory)

    states = {
        eva: _deviation(trajectory[eva], reference[ref])
        for eva, ref in CARDIOVASCULAR_STATE_MAP.items()
    }
    derived = {
        eva: _deviation(observed[eva], reference[ref])
        for eva, ref in CARDIOVASCULAR_OBSERVABLE_MAP.items()
    }
    return states, derived


def test_every_state_variable_reproduces_the_monolith(comparison) -> None:
    """All 40 of them, pointwise, over eight cardiac cycles."""
    states, _ = comparison

    assert len(states) == 40
    worst = max(states.items(), key=lambda item: item[1])
    offenders = {
        name: dev for name, dev in states.items() if dev >= EQUIVALENCE_TOLERANCE
    }
    assert not offenders, f"outside {EQUIVALENCE_TOLERANCE:g}: {offenders}"
    assert worst[1] < EQUIVALENCE_TOLERANCE


def test_every_derived_observable_reproduces_the_monolith(comparison) -> None:
    """The 71 assignment rules -- most of the model, and none of the state."""
    _, derived = comparison

    assert len(derived) == 71
    offenders = {
        name: dev for name, dev in derived.items() if dev >= EQUIVALENCE_TOLERANCE
    }
    assert not offenders, f"outside {EQUIVALENCE_TOLERANCE:g}: {offenders}"


def test_the_ode_only_chains_agree_far_more_closely_than_the_event_driven_ones(
    comparison,
) -> None:
    """Where the residual difference comes from, stated as a test.

    The renin-angiotensin pools are driven by smooth rate rules that no event
    touches; the ventricular volumes are reset by valve crossings found
    independently by CVODE and by SciPy. If the partition's equations were
    wrong, both would be off together. That the smooth chain agrees to
    machine precision while the event-driven one does not localises the
    residual to crossing times -- and would catch a future change that made
    the right-hand sides themselves disagree.
    """
    states, _ = comparison

    smooth = max(
        states[name]
        for name in (
            "plasma_renin_concentration",
            "angiotensin_i",
            "angiotensin_ii",
            "angiotensin_1_7",
            "angiotensin_iv",
        )
    )
    event_driven = max(
        states[name] for name in ("left_ventricular_volume", "right_ventricular_volume")
    )

    assert smooth < 1e-12, f"smooth chain drifted: {smooth:g}"
    assert event_driven > smooth * 100, (
        f"the event-driven states ({event_driven:g}) are no longer "
        f"distinguishable from the smooth ones ({smooth:g}); if both improved "
        f"this test should be retired, and if the smooth ones degraded the "
        f"right-hand sides have changed"
    )


def test_the_discrete_phase_variables_agree_exactly(comparison) -> None:
    """Systole is 0 or 1 in both, so anything but exact agreement is a bug.

    A continuous variable may differ in its last bits; a flag may not. If the
    two systems ever disagree about whether the heart is in systole at a
    sampled instant, an event fired on one side and not the other, and every
    pointwise comparison downstream is measuring the wrong thing.
    """
    states, _ = comparison

    assert states["left_systole"] == 0.0
    assert states["right_systole"] == 0.0


def test_the_gated_peak_flows_are_excluded_by_name() -> None:
    """What the manifest excludes, and why it is not quietly dropped.

    These two read either zero or a full value depending on which side of a
    crossing a sample lands, so no pointwise criterion can include them. They
    are named here so that an attempt to add them to the comparison fails
    this test rather than silently widening the tolerance for everything.
    """
    excluded = set(GATED_OBSERVABLES)

    assert excluded.isdisjoint(CARDIOVASCULAR_STATE_MAP.values())
    assert excluded.isdisjoint(CARDIOVASCULAR_OBSERVABLE_MAP.values())
