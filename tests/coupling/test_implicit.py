"""Signal cycles the engine solves instead of refusing.

A cycle in instantaneous signals is usually a mistake, and refusing it is
usually right -- `tests/coupling/test_feedback.py` shows that the loop the
audit worried about, closed through a shared pool, was never a cycle at all,
because a pool closes over time rather than within one evaluation.

What remains is the genuine case: two quantities defined in terms of each
other at the same instant. That is an algebraic system, and the honest
response is to solve it rather than to pretend an order exists. A module opts
in by declaring the capability and a starting value for each cyclic signal it
publishes, which also makes the opt-in visible in a serialized run.

The loop below has a closed-form answer, so the test can say what the solver
should have found rather than only that it stopped.

    a = 1 + 0.5 b
    b = 2 + 0.25 a   =>   a = 16/7, b = 18/7
"""

from typing import ClassVar

import numpy as np
import pytest

from backend.digital_human.state.schema import OrganState, ParameterSet, Pool
from backend.simulation.core.capability import Capability
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.coupling.blood import BloodCompartment
from backend.simulation.coupling.engine import (
    CouplingEngine,
    ImplicitSignalsDidNotConverge,
    SignalCycle,
)

A_STAR = 16.0 / 7.0
B_STAR = 18.0 / 7.0


class _Node(OrganSimulator):
    def required_pools(self) -> frozenset[str]:
        return frozenset()

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def initial_state(self) -> OrganState:
        return OrganState(variables={}, units={})

    def get_outputs(self):
        return {}

    def validate(self) -> None:
        return None


class A(_Node):
    name = "a"

    def provided_signals(self) -> frozenset[str]:
        return frozenset({"a"})

    def required_signals(self) -> frozenset[str]:
        return frozenset({"b"})

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        return OrganDerivatives(derivatives={}, signals={"a": 1.0 + 0.5 * signals["b"]})


class B(_Node):
    name = "b"

    def provided_signals(self) -> frozenset[str]:
        return frozenset({"b"})

    def required_signals(self) -> frozenset[str]:
        return frozenset({"a"})

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        return OrganDerivatives(
            derivatives={}, signals={"b": 2.0 + 0.25 * signals["a"]}
        )


class _Implicit:
    """Mixin: declares the capability and a starting value."""

    def capabilities(self) -> frozenset[Capability]:
        return frozenset({Capability.IMPLICIT_SIGNALS})


class SolvableA(_Implicit, A):
    name = "solvable_a"

    def implicit_signal_guess(self) -> dict[str, float]:
        return {"a": 0.0}


class SolvableB(_Implicit, B):
    name = "solvable_b"

    def implicit_signal_guess(self) -> dict[str, float]:
        return {"b": 0.0}


class GuesslessA(_Implicit, A):
    """In the cycle, opted in, and names no starting value."""

    name = "guessless_a"


class DivergentB(SolvableB):
    """Gain above one: the iteration walks away from any answer."""

    name = "divergent_b"

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        return OrganDerivatives(derivatives={}, signals={"b": 2.0 + 4.0 * signals["a"]})


class Reader(_Node):
    """Integrates the solved value, so it has to reach the solution."""

    name = "reader"
    seen: ClassVar[list[float]] = []

    def required_signals(self) -> frozenset[str]:
        return frozenset({"a"})

    def initial_state(self) -> OrganState:
        return OrganState(variables={"integral": 0.0}, units={"integral": "1"})

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        type(self).seen.append(signals["a"])
        return OrganDerivatives(derivatives={"integral": signals["a"]})


def _engine(modules: dict[str, OrganSimulator]) -> CouplingEngine:
    blood = BloodCompartment(
        pools={"plasma_glucose": Pool(name="plasma_glucose", value=90.0, unit="mg/kg")}
    )
    params = ParameterSet(values={}, units={}, unsourced=[])
    for module in modules.values():
        module.initialize(params, module.initial_state())
    return CouplingEngine(modules=modules, blood=blood)


# -- the refusal still stands --------------------------------------------


def test_a_cycle_nobody_opted_into_is_still_refused():
    """Unchanged behaviour: a cycle is a mistake until someone says it is not."""
    with pytest.raises(SignalCycle) as excinfo:
        _engine({"a": A(), "b": B()})

    assert "cycle" in str(excinfo.value)


def test_opting_in_from_only_one_side_is_not_enough():
    """Both halves of a loop are solved together, so both must agree to it."""
    with pytest.raises(SignalCycle):
        _engine({"solvable_a": SolvableA(), "b": B()})


def test_a_module_in_the_cycle_must_supply_a_starting_value():
    with pytest.raises(KeyError) as excinfo:
        _engine({"guessless_a": GuesslessA(), "solvable_b": SolvableB()})

    message = str(excinfo.value)
    assert "guessless_a" in message
    assert "'a'" in message


# -- solving it ------------------------------------------------------------


def test_an_opted_in_cycle_assembles():
    engine = _engine({"solvable_a": SolvableA(), "solvable_b": SolvableB()})

    assert sorted(engine.evaluation_order()) == ["solvable_a", "solvable_b"]
    assert engine.implicit_groups() == (frozenset({"solvable_a", "solvable_b"}),)


def test_the_cycle_settles_on_the_algebraic_answer():
    engine = _engine(
        {
            "solvable_a": SolvableA(),
            "solvable_b": SolvableB(),
            "reader": Reader(),
        }
    )
    Reader.seen = []

    engine.assemble_rhs()(0.0, engine.initial_vector())

    assert Reader.seen[-1] == pytest.approx(A_STAR, rel=1e-9)


def test_the_solved_value_reaches_the_integrated_solution():
    """`a` is constant in time, so its integral over 10 minutes is 10 a*."""
    engine = _engine(
        {
            "solvable_a": SolvableA(),
            "solvable_b": SolvableB(),
            "reader": Reader(),
        }
    )

    trajectory = engine.run(
        t_span=(0.0, 10.0), t_eval=np.linspace(0.0, 10.0, 11), rtol=1e-11, atol=1e-13
    )

    assert trajectory["reader.integral"][-1] == pytest.approx(10.0 * A_STAR, rel=1e-8)


def test_a_loop_that_will_not_settle_says_so():
    """A gain above one diverges. Reporting that beats returning a number."""
    engine = _engine({"solvable_a": SolvableA(), "divergent_b": DivergentB()})

    with pytest.raises(ImplicitSignalsDidNotConverge) as excinfo:
        engine.assemble_rhs()(0.0, engine.initial_vector())

    message = str(excinfo.value)
    assert "a" in message and "b" in message


# -- the reference system is untouched ------------------------------------


def test_the_glucose_system_has_no_implicit_groups():
    """Nothing about this feature may touch a system that does not use it."""
    from backend.experiments.config import BASELINE_CONFIG, build_baseline

    engine = build_baseline(BASELINE_CONFIG)

    assert engine.implicit_groups() == ()
