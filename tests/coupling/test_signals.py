"""Cross-module signals: the coupling the reference model actually needs.

Two of Dalla Man's assignment rules cannot be expressed with shared pools:
the pancreas needs the *rate of change* of plasma glucose, and the liver's
insulin extraction needs the pancreas's secretion rate. Pools carry values,
not derivatives, and not another module's derived quantities.

Signals close that gap without letting modules reach into each other: a
producer declares what it publishes, a consumer declares what it needs, and
the engine orders them. See ledger Ruling 28.
"""

import numpy as np
import pytest

from backend.digital_human.state.schema import OrganState, ParameterSet, Pool
from backend.simulation.coupling.blood import BloodCompartment
from backend.simulation.coupling.engine import CouplingEngine, SignalCycle
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator


def _params():
    return ParameterSet(values={"k": 1.0}, units={"k": "1/min"}, unsourced=["k"])


class Producer(OrganSimulator):
    name = "producer"

    def required_pools(self):
        return frozenset()

    def contributed_pools(self):
        return frozenset({"plasma_glucose"})

    def provided_signals(self):
        return frozenset({"secretion"})

    def initial_state(self):
        return OrganState(variables={}, units={})

    def _compute(self, t, inputs, state, signals):
        return OrganDerivatives(
            derivatives={},
            fluxes={"plasma_glucose": 2.0},
            signals={"secretion": 7.0},
        )

    def get_outputs(self):
        return {}

    def validate(self):
        return None


class SignalConsumer(OrganSimulator):
    """Stores its own integral of a signal another module publishes."""

    name = "consumer"

    def required_pools(self):
        return frozenset()

    def contributed_pools(self):
        return frozenset()

    def required_signals(self):
        return frozenset({"secretion"})

    def initial_state(self):
        return OrganState(variables={"seen": 0.0}, units={"seen": "1"})

    def _compute(self, t, inputs, state, signals):
        return OrganDerivatives(derivatives={"seen": signals["secretion"]})

    def get_outputs(self):
        return {}

    def validate(self):
        return None


class RateConsumer(SignalConsumer):
    """Needs dG_p/dt, exactly as the pancreas does."""

    name = "rate_consumer"

    def required_signals(self):
        return frozenset({"rate:plasma_glucose"})

    def _compute(self, t, inputs, state, signals):
        return OrganDerivatives(
            derivatives={"seen": signals["rate:plasma_glucose"]}
        )


class SelfReferentialRateConsumer(RateConsumer):
    """Requires the rate of a pool it also feeds: ill-defined."""

    name = "self_referential"

    def contributed_pools(self):
        return frozenset({"plasma_glucose"})

    def _compute(self, t, inputs, state, signals):
        return OrganDerivatives(
            derivatives={"seen": 0.0}, fluxes={"plasma_glucose": 1.0}
        )


class CycleA(SignalConsumer):
    name = "cycle_a"

    def required_signals(self):
        return frozenset({"b_signal"})

    def provided_signals(self):
        return frozenset({"a_signal"})

    def _compute(self, t, inputs, state, signals):
        return OrganDerivatives(derivatives={"seen": 0.0}, signals={"a_signal": 1.0})


class CycleB(SignalConsumer):
    name = "cycle_b"

    def required_signals(self):
        return frozenset({"a_signal"})

    def provided_signals(self):
        return frozenset({"b_signal"})

    def _compute(self, t, inputs, state, signals):
        return OrganDerivatives(derivatives={"seen": 0.0}, signals={"b_signal": 1.0})


def _engine(modules):
    blood = BloodCompartment(
        pools={
            "plasma_glucose": Pool(name="plasma_glucose", value=0.0, unit="mg/kg")
        }
    )
    for module in modules.values():
        module.initialize(_params(), module.initial_state())
    return CouplingEngine(modules=modules, blood=blood)


def test_signal_producer_runs_before_consumer():
    """Declaration order must not matter; the engine orders by dependency."""
    engine = _engine({"consumer": SignalConsumer(), "producer": Producer()})

    derivative = engine.assemble_rhs()(0.0, engine.initial_vector())
    names = engine.variable_names()

    assert derivative[names.index("consumer.seen")] == pytest.approx(7.0)


def test_pool_rate_signal_is_the_summed_derivative():
    """`rate:plasma_glucose` must be the total, after every contributor."""
    engine = _engine({"rate_consumer": RateConsumer(), "producer": Producer()})

    derivative = engine.assemble_rhs()(0.0, engine.initial_vector())
    names = engine.variable_names()

    assert derivative[names.index("plasma_glucose")] == pytest.approx(2.0)
    assert derivative[names.index("rate_consumer.seen")] == pytest.approx(2.0)


def test_signal_cycle_raises():
    with pytest.raises(SignalCycle) as excinfo:
        _engine({"a": CycleA(), "b": CycleB()})

    message = str(excinfo.value)
    assert "cycle_a" in message and "cycle_b" in message


def test_missing_signal_provider_raises():
    with pytest.raises(KeyError) as excinfo:
        _engine({"consumer": SignalConsumer()})

    assert "secretion" in str(excinfo.value)


def test_rate_consumer_may_not_feed_that_pool():
    """Requiring rate:X while contributing to X is self-referential."""
    with pytest.raises(SignalCycle) as excinfo:
        _engine({"bad": SelfReferentialRateConsumer(), "producer": Producer()})

    assert "plasma_glucose" in str(excinfo.value)


def test_undeclared_signal_raises():
    class Liar(Producer):
        name = "liar"

        def provided_signals(self):
            return frozenset()

        def _compute(self, t, inputs, state, signals):
            return OrganDerivatives(derivatives={}, signals={"surprise": 1.0})

    engine = _engine({"liar": Liar()})
    with pytest.raises(KeyError) as excinfo:
        engine.assemble_rhs()(0.0, engine.initial_vector())

    assert "surprise" in str(excinfo.value)


def test_consumer_sees_only_signals_it_declared():
    class Nosy(SignalConsumer):
        name = "nosy"
        seen_keys: set[str] = set()

        def _compute(self, t, inputs, state, signals):
            type(self).seen_keys = set(signals.keys())
            return OrganDerivatives(derivatives={"seen": 0.0})

    engine = _engine({"nosy": Nosy(), "producer": Producer()})
    engine.assemble_rhs()(0.0, engine.initial_vector())

    assert Nosy.seen_keys == {"secretion"}


def test_signals_are_read_only():
    class Mutator(SignalConsumer):
        name = "mutator"

        def _compute(self, t, inputs, state, signals):
            signals["secretion"] = 0.0
            return OrganDerivatives(derivatives={"seen": 0.0})

    engine = _engine({"mutator": Mutator(), "producer": Producer()})
    with pytest.raises(TypeError):
        engine.assemble_rhs()(0.0, engine.initial_vector())


def test_integrates_end_to_end_with_signals():
    engine = _engine({"consumer": SignalConsumer(), "producer": Producer()})
    traj = engine.run(t_span=(0.0, 10.0), t_eval=np.linspace(0.0, 10.0, 11))

    np.testing.assert_allclose(traj["consumer.seen"], 7.0 * traj.time, rtol=1e-8)
    np.testing.assert_allclose(traj["plasma_glucose"], 2.0 * traj.time, rtol=1e-8)
