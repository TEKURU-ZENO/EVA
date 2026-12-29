"""Signals read as they stood some time ago.

Physiology is full of lags that are not compartments: a hormone's effect
appears minutes after its concentration rises, and modelling that as another
first-order compartment is a modelling decision, not a transcription. The
reference model makes exactly that choice -- the liver's insulin delay is a
state variable, `I_d`, with its own rate constant -- and a module that wants a
true lag has nowhere to put it.

A delayed signal is also the honest way to break a loop. Two modules that each
need the other's current value cannot both go first, and the engine refuses
them. If one of them really needs the other's value *as it was*, the loop is
not instantaneous and there is nothing to refuse.

The tests below use a ramp, because a signal equal to the elapsed time makes
the delayed value exactly `t - lag` and an interpolation error visible.
"""

from typing import ClassVar

import numpy as np
import pytest

from backend.digital_human.state.schema import OrganState, ParameterSet, Pool
from backend.simulation.core.capability import Capability, UndeclaredCapability
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.core.delay import Delay
from backend.simulation.coupling.blood import BloodCompartment
from backend.simulation.coupling.engine import CouplingEngine, SignalCycle

LAG = 10.0
BEFORE_THE_START = -1.0
RAMP = "elapsed"


class Ramp(OrganSimulator):
    """Publishes the elapsed time. Exactly solvable, which is the point."""

    name = "ramp"

    def required_pools(self) -> frozenset[str]:
        return frozenset()

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def provided_signals(self) -> frozenset[str]:
        return frozenset({RAMP})

    def signal_units(self) -> dict[str, str]:
        return {RAMP: "min"}

    def initial_state(self) -> OrganState:
        return OrganState(variables={}, units={})

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        return OrganDerivatives(derivatives={}, signals={RAMP: t})

    def get_outputs(self):
        return {}

    def validate(self) -> None:
        return None


class Lagging(OrganSimulator):
    """Reads the ramp as it stood `LAG` minutes ago, and integrates it."""

    name = "lagging"
    seen: ClassVar[list[tuple[float, float]]] = []

    def capabilities(self) -> frozenset[Capability]:
        return frozenset({Capability.DELAYED_SIGNALS})

    def delayed_signals(self) -> dict[str, Delay]:
        return {
            RAMP: Delay(
                lag=LAG,
                initial=BEFORE_THE_START,
                note="the effect appears ten minutes after the cause",
            )
        }

    def required_pools(self) -> frozenset[str]:
        return frozenset()

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def required_signals(self) -> frozenset[str]:
        return frozenset({RAMP})

    def required_signal_units(self) -> dict[str, str]:
        return {RAMP: "min"}

    def initial_state(self) -> OrganState:
        return OrganState(variables={"total": 0.0}, units={"total": "min*min"})

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        delayed = signals[RAMP]
        type(self).seen.append((t, delayed))
        return OrganDerivatives(derivatives={"total": delayed})

    def get_outputs(self):
        return {}

    def validate(self) -> None:
        return None


class SilentAboutDelay(Lagging):
    name = "silent"

    def capabilities(self) -> frozenset[Capability]:
        return frozenset()


class DelaysWhatItDoesNotRead(Lagging):
    name = "stranger"

    def required_signals(self) -> frozenset[str]:
        return frozenset()

    def required_signal_units(self) -> dict[str, str]:
        return {}

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        return OrganDerivatives(derivatives={"total": 0.0})


# -- a loop that only a delay makes legal --------------------------------


class Ping(OrganSimulator):
    """Needs Pong's current value."""

    name = "ping"

    def required_pools(self) -> frozenset[str]:
        return frozenset()

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def provided_signals(self) -> frozenset[str]:
        return frozenset({"ping"})

    def required_signals(self) -> frozenset[str]:
        return frozenset({"pong"})

    def initial_state(self) -> OrganState:
        return OrganState(variables={}, units={})

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        return OrganDerivatives(derivatives={}, signals={"ping": signals["pong"] + 1.0})

    def get_outputs(self):
        return {}

    def validate(self) -> None:
        return None


class Pong(Ping):
    """Needs Ping's value, and does not care how old it is."""

    name = "pong"

    def provided_signals(self) -> frozenset[str]:
        return frozenset({"pong"})

    def required_signals(self) -> frozenset[str]:
        return frozenset({"ping"})

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        return OrganDerivatives(derivatives={}, signals={"pong": signals["ping"]})


class PatientPong(Pong):
    name = "patient_pong"

    def capabilities(self) -> frozenset[Capability]:
        return frozenset({Capability.DELAYED_SIGNALS})

    def delayed_signals(self) -> dict[str, Delay]:
        return {
            "ping": Delay(
                lag=1.0, initial=0.0, note="this loop closes over time, not instantly"
            )
        }


def _engine(modules: dict[str, OrganSimulator]) -> CouplingEngine:
    blood = BloodCompartment(
        pools={"plasma_glucose": Pool(name="plasma_glucose", value=90.0, unit="mg/kg")}
    )
    params = ParameterSet(values={}, units={}, unsourced=[])
    for module in modules.values():
        module.initialize(params, module.initial_state())
    return CouplingEngine(modules=modules, blood=blood)


# -- declaration ---------------------------------------------------------


def test_a_delay_needs_a_positive_lag():
    with pytest.raises(ValueError):
        Delay(lag=0.0, initial=0.0, note="why")


def test_a_delay_must_say_why():
    with pytest.raises(ValueError):
        Delay(lag=1.0, initial=0.0, note="  ")


def test_declaring_a_delay_without_the_capability_is_refused():
    with pytest.raises(UndeclaredCapability) as excinfo:
        _engine({"ramp": Ramp(), "silent": SilentAboutDelay()})

    assert "delayed signals" in str(excinfo.value)


def test_a_delay_on_a_signal_the_module_does_not_read_is_refused():
    with pytest.raises(KeyError) as excinfo:
        _engine({"ramp": Ramp(), "stranger": DelaysWhatItDoesNotRead()})

    assert RAMP in str(excinfo.value)


# -- the delayed value ---------------------------------------------------


def test_before_the_lag_has_elapsed_the_consumer_sees_the_declared_history():
    engine = _engine({"ramp": Ramp(), "lagging": Lagging()})
    Lagging.seen = []

    engine.assemble_rhs()(0.0, engine.initial_vector())

    assert Lagging.seen == [(0.0, BEFORE_THE_START)]


def test_the_consumer_sees_the_signal_as_it_stood_one_lag_ago():
    """A ramp delayed by ten minutes is `t - 10`, to interpolation error."""
    engine = _engine({"ramp": Ramp(), "lagging": Lagging()})
    Lagging.seen = []

    engine.run(
        t_span=(0.0, 60.0), t_eval=np.linspace(0.0, 60.0, 61), rtol=1e-10, atol=1e-12
    )

    late = [(t, value) for t, value in Lagging.seen if t > 2.0 * LAG]
    assert late, "the run never got past the first lag"
    for t, value in late:
        assert value == pytest.approx(t - LAG, abs=0.5), f"at t={t}"


def test_the_integrated_delayed_ramp_matches_the_closed_form():
    """The lag reaches the solution, not just the signal handed over.

    With s(t) = max(initial, t - lag), the integral from 0 to T for T past
    the lag is initial*lag + (T - lag)^2 / 2. Checking the state rather than
    the signal is what proves the history survived the solver's own stepping.
    """
    end = 60.0
    engine = _engine({"ramp": Ramp(), "lagging": Lagging()})

    trajectory = engine.run(
        t_span=(0.0, end), t_eval=np.linspace(0.0, end, 61), rtol=1e-10, atol=1e-12
    )

    expected = BEFORE_THE_START * LAG + (end - LAG) ** 2 / 2.0
    assert trajectory["lagging.total"][-1] == pytest.approx(expected, rel=1e-3)


def test_a_lag_longer_than_the_run_leaves_the_consumer_on_its_history():
    engine = _engine({"ramp": Ramp(), "lagging": Lagging()})
    Lagging.seen = []

    engine.run(
        t_span=(0.0, LAG / 2.0),
        t_eval=np.linspace(0.0, LAG / 2.0, 11),
        rtol=1e-10,
        atol=1e-12,
    )

    assert {value for _, value in Lagging.seen} == {BEFORE_THE_START}


def test_the_engine_caps_the_step_at_the_shortest_lag():
    """A step longer than the lag steps over the whole history window."""
    engine = _engine({"ramp": Ramp(), "lagging": Lagging()})

    assert engine.required_max_step() == LAG


# -- the loop -------------------------------------------------------------


def test_two_modules_needing_each_other_now_are_still_refused():
    with pytest.raises(SignalCycle):
        _engine({"ping": Ping(), "pong": Pong()})


def test_a_delay_breaks_the_cycle_because_it_is_not_instantaneous():
    """The audit's implicit-coupling problem, solved by saying what is true.

    A cycle is refused because nothing can go first. A delayed dependency
    does not need to go first: the value it wants already exists. So the
    engine orders these and runs them.
    """
    engine = _engine({"ping": Ping(), "patient_pong": PatientPong()})

    assert engine.evaluation_order() == ["patient_pong", "ping"]


def test_a_second_run_does_not_read_the_first_run_s_past():
    """The history is per-integration, not per-engine.

    An engine that kept it would hand the second run values recorded during
    the first, and the second run would differ from the first for no reason
    a reader could see. Re-running the same engine is what the sensitivity
    sweep does, so this is not a hypothetical.
    """
    engine = _engine({"ramp": Ramp(), "lagging": Lagging()})
    t_eval = np.linspace(0.0, 60.0, 61)

    first = engine.run(t_span=(0.0, 60.0), t_eval=t_eval, rtol=1e-10, atol=1e-12)
    second = engine.run(t_span=(0.0, 60.0), t_eval=t_eval, rtol=1e-10, atol=1e-12)

    np.testing.assert_array_equal(first["lagging.total"], second["lagging.total"])

    # And a run that starts later, where the forward-only discard in
    # `SignalHistory.record` would not reach the stale entries on its own.
    later = engine.run(
        t_span=(30.0, 60.0),
        t_eval=np.linspace(30.0, 60.0, 31),
        rtol=1e-10,
        atol=1e-12,
    )
    Lagging.seen = []
    engine.assemble_rhs()(30.0, engine.initial_vector())
    assert Lagging.seen == [(30.0, BEFORE_THE_START)], (
        "a fresh right-hand side must start with no past"
    )
    # abs, not exact: solve_ivp returns its first output point through the
    # same interpolation as the rest, which lands within 1e-15 of y0.
    assert later["lagging.total"][0] == pytest.approx(0.0, abs=1e-12)
