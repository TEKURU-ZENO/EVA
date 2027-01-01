"""Events found by state, not by time.

`breakpoints()` already handles the discontinuity a module can predict: a meal
at t=30, an infusion from t=0 to t=1. A module cannot predict when glucose
will cross the renal threshold, when a stomach will empty, or when a dose will
be taken because a level fell -- those happen at a time the solution itself
decides, and a module that returns a discontinuous right-hand side at such a
point hands the solver a function it is entitled to step over.

Contract V2 lets a module declare the crossing as a function of state. The
engine finds it, stops there, asks the module what the crossing does, and
restarts. The tests below use a draining tank with a refill valve, because its
firing times and its sawtooth are exactly computable and a test that cannot
say where the event belongs cannot say whether the engine put it there.
"""

import numpy as np
import pytest

from backend.digital_human.state.schema import OrganState, ParameterSet, Pool
from backend.simulation.core.capability import Capability, UndeclaredCapability
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.core.events import EventEffect, StateEvent
from backend.simulation.coupling.blood import BloodCompartment
from backend.simulation.coupling.engine import CouplingEngine

FULL = 100.0
THRESHOLD = 50.0
DRAIN = 0.02  # 1/min

#: Time from full to the threshold: ln(FULL / THRESHOLD) / DRAIN.
PERIOD = float(np.log(FULL / THRESHOLD) / DRAIN)


class Tank(OrganSimulator):
    """Drains at a first-order rate; refills the moment it hits half."""

    name = "tank"

    def capabilities(self) -> frozenset[Capability]:
        return frozenset({Capability.STATE_EVENTS})

    def events(self) -> tuple[StateEvent, ...]:
        return (
            StateEvent(
                name="refill",
                trigger=lambda t, pools, state, signals: (
                    state.variables["level"] - THRESHOLD
                ),
                direction=-1.0,
                terminal=True,
                note="a falling crossing of the half-full mark triggers a refill",
            ),
        )

    def apply_event(self, name, t, pools, state, signals) -> EventEffect:
        assert name == "refill"
        return EventEffect(state={"level": FULL})

    def required_pools(self) -> frozenset[str]:
        return frozenset()

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def initial_state(self) -> OrganState:
        return OrganState(variables={"level": FULL}, units={"level": "mL"})

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        return OrganDerivatives(
            derivatives={"level": -DRAIN * state.variables["level"]}
        )

    def get_outputs(self):
        return {}

    def validate(self) -> None:
        return None


class Watcher(Tank):
    """Same crossing, observed and not acted on."""

    name = "watcher"

    def events(self) -> tuple[StateEvent, ...]:
        return (
            StateEvent(
                name="halfway",
                trigger=lambda t, pools, state, signals: (
                    state.variables["level"] - THRESHOLD
                ),
                direction=-1.0,
                terminal=False,
                note="recorded so a report can say when it happened",
            ),
        )

    def apply_event(self, name, t, pools, state, signals) -> EventEffect:
        raise AssertionError("a non-terminal event must not be applied")


class Trespasser(Tank):
    """Its event tries to set a variable it does not own."""

    name = "trespasser"

    def apply_event(self, name, t, pools, state, signals) -> EventEffect:
        return EventEffect(state={"somebody_elses_level": 1.0})


class PoolTrespasser(Tank):
    """Its event tries to set a pool it never declared."""

    name = "pool_trespasser"

    def apply_event(self, name, t, pools, state, signals) -> EventEffect:
        return EventEffect(pools={"plasma_glucose": 0.0})


class SilentAboutEvents(Tank):
    name = "silent"

    def capabilities(self) -> frozenset[Capability]:
        return frozenset()


def _engine(modules: dict[str, OrganSimulator]) -> CouplingEngine:
    blood = BloodCompartment(
        pools={"plasma_glucose": Pool(name="plasma_glucose", value=90.0, unit="mg/kg")}
    )
    params = ParameterSet(values={}, units={}, unsourced=[])
    for module in modules.values():
        module.initialize(params, module.initial_state())
    return CouplingEngine(modules=modules, blood=blood)


def _run(engine: CouplingEngine, end: float, samples: int):
    return engine.run(
        t_span=(0.0, end),
        t_eval=np.linspace(0.0, end, samples),
        rtol=1e-11,
        atol=1e-13,
    )


# -- declaration ---------------------------------------------------------


def test_declaring_events_without_the_capability_is_refused():
    with pytest.raises(UndeclaredCapability) as excinfo:
        _engine({"silent": SilentAboutEvents()})

    assert "state events" in str(excinfo.value)


def test_an_event_must_say_what_it_is_for():
    with pytest.raises(ValueError):
        StateEvent(name="x", trigger=lambda t, p, s: 0.0, note="")


def test_an_event_needs_a_name():
    with pytest.raises(ValueError):
        StateEvent(name="", trigger=lambda t, p, s: 0.0, note="why")


# -- finding the crossing ------------------------------------------------


def test_a_terminal_event_fires_where_the_algebra_says_it_should():
    """One period: the tank reaches half at ln(2)/k, about 34.66 min."""
    engine = _engine({"tank": Tank()})

    trajectory = _run(engine, end=PERIOD * 1.5, samples=201)

    assert [name for name, _ in trajectory.events] == ["tank.refill"]
    fired_at = trajectory.events[0][1]
    assert fired_at == pytest.approx(PERIOD, rel=1e-6)


def test_the_event_resets_the_state_and_integration_continues():
    """A sawtooth: full, drain to half, full again, with no gap in the output."""
    end = PERIOD * 2.5
    engine = _engine({"tank": Tank()})

    trajectory = _run(engine, end=end, samples=501)

    level = trajectory["tank.level"]
    assert trajectory.time[0] == 0.0
    assert trajectory.time[-1] == pytest.approx(end)
    assert len(trajectory.time) == 501
    # Two refills in 2.5 periods, so the level never gets below the threshold
    # by more than one sample's worth of drain.
    assert level.min() > THRESHOLD * np.exp(-DRAIN * end / 500) - 1e-9
    assert level.max() == pytest.approx(FULL, rel=1e-9)


def test_the_event_fires_once_per_period():
    engine = _engine({"tank": Tank()})

    trajectory = _run(engine, end=PERIOD * 3.5, samples=701)

    times = [when for _, when in trajectory.events]
    assert len(times) == 3
    np.testing.assert_allclose(times, [PERIOD, 2.0 * PERIOD, 3.0 * PERIOD], rtol=1e-5)


def test_a_non_terminal_event_is_recorded_and_changes_nothing():
    """The crossing is reported; the solution is the undisturbed exponential."""
    end = PERIOD * 1.5
    engine = _engine({"watcher": Watcher()})

    trajectory = _run(engine, end=end, samples=201)

    assert [name for name, _ in trajectory.events] == ["watcher.halfway"]
    np.testing.assert_allclose(
        trajectory["watcher.level"], FULL * np.exp(-DRAIN * trajectory.time), rtol=1e-8
    )


# -- isolation still holds ------------------------------------------------


def test_an_event_cannot_set_a_variable_the_module_does_not_own():
    engine = _engine({"trespasser": Trespasser()})

    with pytest.raises(KeyError) as excinfo:
        _run(engine, end=PERIOD * 1.5, samples=201)

    assert "somebody_elses_level" in str(excinfo.value)


def test_an_event_cannot_set_an_undeclared_pool():
    """V1's whole premise: an event is not a way around the interface."""
    engine = _engine({"pool_trespasser": PoolTrespasser()})

    with pytest.raises(KeyError) as excinfo:
        _run(engine, end=PERIOD * 1.5, samples=201)

    assert "plasma_glucose" in str(excinfo.value)


class Stuck(Tank):
    """Its effect does not move its own trigger, so the event never clears."""

    name = "stuck"

    def apply_event(self, name, t, pools, state, signals) -> EventEffect:
        return EventEffect(state={"level": THRESHOLD})


def test_an_event_that_never_clears_fires_once_and_goes_dormant():
    """Re-arming, not the firing cap, is the answer to this failure mode.

    A module whose effect leaves its own trigger where it found it has not
    cleared it, and SBML's rule -- which EVA follows -- is that a trigger
    fires again only once it has become false. So this fires at the crossing
    and never again, rather than re-firing at the same instant for ever.

    `MAX_EVENT_FIRINGS` remains as a backstop for an event that does clear
    its trigger and then re-crosses pathologically often; this case no
    longer reaches it. See `tests/coupling/test_event_rearming.py`.
    """
    engine = _engine({"stuck": Stuck()})

    result = _run(engine, end=PERIOD * 3.0, samples=121)

    fired = [when for label, when in result.events if label == "stuck.refill"]
    assert len(fired) == 1, f"fired {len(fired)} times: {fired}"
    assert fired[0] == pytest.approx(PERIOD, rel=1e-6)
