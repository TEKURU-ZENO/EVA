"""Gates against order-of-magnitude regressions, and nothing tighter.

A timing threshold tight enough to be informative fails on a busy machine,
and a suite that fails for reasons nobody can act on teaches people to
ignore failures. So the bounds here are roughly ten times the measurements
`scripts/run_benchmarks.py` produces on a developer laptop. They will not
notice a change that makes the engine twice as slow. They will notice one
that makes it twenty times slower, which is the shape of an accidental
quadratic, a cache that stopped caching, or an engine assembling itself
inside the right-hand side.

The detailed picture is `scripts/run_benchmarks.py`, which asserts nothing.

One of these is not about speed. The memoisation test checks a correctness
property that happens to be visible only as a timing: the engine must not
re-evaluate the right-hand side once per signal consumer. If it did, the
results would be identical and only the cost would change -- which is
exactly the kind of regression no other test in this suite can see.
"""

from __future__ import annotations

import numpy as np
import pytest

from backend.experiments.config import BASELINE_CONFIG, build_baseline
from backend.organs.cardiovascular.system import cardiovascular_system
from backend.simulation.coupling.engine import CouplingEngine
from backend.validation.benchmarks import evaluation_cost, measure

#: Ten times the measured cost, rounded up. Raising one of these is a
#: deliberate act: record the new measurement in the commit that does it.
ASSEMBLY_BUDGET_S = 0.05
CARDIOVASCULAR_EVALUATION_BUDGET_S = 0.01
GLUCOSE_EVALUATION_BUDGET_S = 0.002


def test_assembling_the_cardiovascular_system_is_not_a_simulation() -> None:
    """Assembly checks declarations and orders modules; it must not integrate.

    The guard that matters: a module whose `validate` or `initial_state`
    quietly ran a simulation would turn every construction into a run, and
    `cardiovascular_system()` is called by a dozen tests.
    """
    measurement = measure("assembly", cardiovascular_system, 3)

    assert measurement.per_call_seconds < ASSEMBLY_BUDGET_S, str(measurement)


@pytest.mark.parametrize(
    ("name", "build", "budget"),
    [
        ("cardiovascular", cardiovascular_system, CARDIOVASCULAR_EVALUATION_BUDGET_S),
        (
            "glucose",
            lambda: build_baseline(BASELINE_CONFIG),
            GLUCOSE_EVALUATION_BUDGET_S,
        ),
    ],
    ids=["cardiovascular", "glucose"],
)
def test_one_right_hand_side_evaluation_stays_within_budget(
    name, build, budget
) -> None:
    """The cost the integrator pays thousands of times per run."""
    whole, _own = evaluation_cost(build(), repetitions=200)

    assert whole.per_call_seconds < budget, str(whole)


def test_the_modules_are_not_the_slow_part_of_the_cardiovascular_system() -> None:
    """A standing finding, pinned so that fixing it is visible.

    Most of each evaluation is coupling bookkeeping rather than anyone's
    equations. That is worth knowing and worth a test, because the natural
    response to "the model is slow" is to optimise the equations, which are
    the smaller half. If this ever fails because the modules became the
    majority, the engine got faster or a module got much slower, and either
    is news.
    """
    whole, own = evaluation_cost(cardiovascular_system(), repetitions=200)

    assert "excludes" not in own.detail, (
        "a cardiovascular module now needs a rate or delayed signal, so the "
        "two measurements no longer cover the same modules"
    )
    assert own.per_call_seconds < whole.per_call_seconds
    assert own.per_call_seconds < 0.75 * whole.per_call_seconds, (
        f"module equations are now {100 * own.per_call_seconds / whole.per_call_seconds:.0f}% "
        f"of each evaluation ({own} vs {whole})"
    )


def test_the_right_hand_side_is_evaluated_once_per_state_not_once_per_consumer(
    monkeypatch,
) -> None:
    """Memoisation, checked by counting rather than by timing.

    Every event trigger asks the engine for the signals its module declared,
    and the cardiovascular system has ten events over twenty-three modules.
    Without the cache on `(t, y)` each probe would rebuild the whole
    right-hand side, and the integrator probes every event at every step.

    Counted, not timed: a count is exact and a timing is not, and the
    property under test is 'once', which a stopwatch can only ever suggest.
    """
    engine = cardiovascular_system()
    rhs = engine.assemble_rhs()
    state = engine.initial_vector()

    calls = 0
    original = engine._evaluate_all
    assert original is not None

    def counted(t, y):
        nonlocal calls
        calls += 1
        return original(t, y)

    monkeypatch.setattr(engine, "_evaluate_all", counted)

    # Every module's event signals at one instant: twenty-three questions
    # about the same state.
    for _ in engine.evaluation_order():
        engine.published_signals(0.0, state)
    assert calls == 1, f"the cache missed {calls - 1} times on one state"

    # A different state must miss, or the cache is returning stale values.
    moved = np.array(state, dtype=float, copy=True)
    moved[0] += 1.0
    engine.published_signals(0.0, moved)
    assert calls == 2
    # And the first state is still answerable, from a fresh evaluation or a
    # retained one; either is correct, but the answer must not have changed.
    before = engine.published_signals(0.0, state)
    after = engine.published_signals(0.0, state)
    assert before == after
    assert rhs(0.0, state) is not None


def test_solving_a_signal_cycle_costs_more_than_a_single_pass() -> None:
    """The price of the respiratory system's Picard sweep, bounded loosely.

    Six modules against the cardiovascular system's twenty-three, yet a
    comparable cost per evaluation: the difference is that every respiratory
    module sits in a signal cycle, so each evaluation sweeps rather than
    passes once. The gate is an order of magnitude, not a target -- the point
    is to notice if someone makes the cycle iterate many more times, not to
    police microseconds on a busy laptop.
    """
    from backend.digital_human.state.schema import Pool
    from backend.organs.respiratory.system import build_respiratory_system
    from backend.simulation.coupling.blood import BloodCompartment

    engine = CouplingEngine(
        modules=build_respiratory_system(),
        blood=BloodCompartment(
            pools={
                "plasma_glucose": Pool(name="plasma_glucose", value=90.0, unit="mg/dL")
            }
        ),
    )

    whole, own = evaluation_cost(engine, repetitions=100)

    # The modules themselves are cheap; nearly all of it is the sweep.
    assert own.per_call_seconds < whole.per_call_seconds
    assert whole.per_call_seconds < 5e-3, whole
