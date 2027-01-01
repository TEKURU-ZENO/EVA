"""What EVA costs to run, measured rather than assumed.

Two different questions get called benchmarking and only one of them is
about speed. `tests/validation/test_cardiovascular_physiology.py` benchmarks
the *model* against resting human physiology. This module benchmarks the
*engine*: how long an evaluation takes, where the time goes, and how that
scales from seven modules to twenty-three.

The answer is uncomfortable and worth having written down: on the
twenty-three-module cardiovascular system, most of each right-hand-side
evaluation is coupling bookkeeping -- building each module's input
dictionaries, applying unit conversions, assembling published signals --
rather than evaluating anyone's equations. Two seconds of simulated time at
the tolerance the equivalence claim needs costs several seconds of wall
clock, so the system does not run in real time and nothing should be built
on the assumption that it will.

Recording that is the point. A future optimisation of the engine has a
number to beat, and a future regression has a number to fail against.
Measurements are not asserted here; `tests/performance/` holds the gates,
deliberately loose, because a timing threshold tight enough to be
informative is tight enough to fail on a busy machine.
"""

from __future__ import annotations

import time
from collections.abc import Callable
from dataclasses import dataclass

import numpy as np

from backend.simulation.coupling.engine import CouplingEngine

__all__ = [
    "Measurement",
    "evaluation_cost",
    "integration_cost",
    "measure",
]


@dataclass(frozen=True)
class Measurement:
    """One timing, with enough context to be comparable later.

    `repetitions` and `per_call_seconds` are both kept: a mean alone hides
    whether it came from three calls or three thousand, and a benchmark
    nobody can tell the sample size of is a number with no error bar
    masquerading as a fact.
    """

    label: str
    repetitions: int
    total_seconds: float
    detail: str = ""

    @property
    def per_call_seconds(self) -> float:
        return self.total_seconds / self.repetitions

    def __str__(self) -> str:
        per = self.per_call_seconds
        rendered = f"{per * 1e6:9.1f} us" if per < 1e-2 else f"{per:9.3f} s "
        suffix = f"  {self.detail}" if self.detail else ""
        return f"{self.label:<34} {rendered} x{self.repetitions:<6}{suffix}"


def measure(
    label: str,
    work: Callable[[], object],
    repetitions: int,
    *,
    warmup: int = 1,
    detail: str = "",
) -> Measurement:
    """Time `work`, after a warmup that is not counted.

    The warmup matters more than it looks: the first evaluation of an
    assembled engine populates caches and resolves every lazily-built
    conversion table, so counting it would attribute one-off setup to the
    steady-state cost and make any later comparison meaningless.
    """
    if repetitions < 1:
        raise ValueError("a benchmark needs at least one repetition")
    for _ in range(warmup):
        work()
    started = time.perf_counter()
    for _ in range(repetitions):
        work()
    return Measurement(
        label=label,
        repetitions=repetitions,
        total_seconds=time.perf_counter() - started,
        detail=detail,
    )


def evaluation_cost(
    engine: CouplingEngine, *, repetitions: int = 500
) -> tuple[Measurement, Measurement]:
    """The whole right-hand side, and the modules' own share of it.

    The second measurement calls each module's `step` with inputs prepared
    once, outside the timed loop. The difference between the two is what the
    coupling costs: ordering, dictionary construction, unit conversion and
    signal assembly. Reported as two measurements rather than one ratio
    because the ratio alone cannot say whether a regression made the engine
    slower or the equations faster.

    A module that requires a pool's rate of change, or a lagged signal,
    cannot be stepped in isolation -- those values exist only part-way
    through an evaluation. Such modules are left out of the second
    measurement and named in its detail, so the two numbers are never
    silently measuring different sets of modules.
    """
    rhs = engine.assemble_rhs()
    state = engine.initial_vector()
    whole = measure(
        "right-hand side (engine)",
        lambda: rhs(0.0, state),
        repetitions,
        detail=f"{len(engine.evaluation_order())} modules",
    )

    unpacked = engine.unpack(state)
    published = engine.published_signals(0.0, state)

    # A module's inputs come from three places: pools, published signals, and
    # -- for a module that asks for a pool's rate of change or for a lagged
    # value -- the derivative being assembled or the delay history. The last
    # two exist only part-way through an evaluation, so a module that needs
    # them cannot be called in isolation at all. Those are excluded and said
    # so in the detail, rather than approximated with a stand-in value that
    # would make the comparison quietly wrong.
    prepared = []
    excluded: list[str] = []
    for key in engine.evaluation_order():
        module = engine.module(key)
        required = module.required_signals()
        if any(name not in published for name in required):
            excluded.append(key)
            continue
        prepared.append(
            (
                module,
                {name: unpacked.pools[name] for name in module.required_pools()},
                unpacked.organs[key],
                {name: published[name] for name in required},
            )
        )

    def steps() -> None:
        for module, pools, organ, signals in prepared:
            module.step(0.0, pools, organ, signals)

    detail = f"{len(prepared)} of {len(engine.evaluation_order())} modules"
    if excluded:
        detail += f"; excludes {', '.join(excluded)} (rate or delayed signals)"
    own = measure("right-hand side (modules only)", steps, repetitions, detail=detail)
    return whole, own


def integration_cost(
    engine: CouplingEngine,
    *,
    t_end: float,
    samples: int,
    rtol: float,
    atol: float,
    repetitions: int = 1,
    seconds_per_unit: float = 1.0,
    unit: str = "s",
) -> Measurement:
    """End-to-end: what one run of this system costs at this tolerance.

    Reported as simulated time per wall second in the detail, because that
    is the number anyone planning a long run actually needs, and because it
    makes the tolerance's price visible: the cardiovascular system at the
    tolerance its equivalence claim requires runs slower than real time.

    `seconds_per_unit` is required rather than assumed, because EVA's two
    reference models do not agree on the unit of time -- the cardiovascular
    one is in seconds and the glucose slice in minutes -- and a speedup
    figure that silently mixes them is wrong by sixty and looks plausible.
    """
    times = np.linspace(0.0, t_end, samples)

    def run() -> None:
        engine.run(t_span=(0.0, t_end), t_eval=times, rtol=rtol, atol=atol)

    measurement = measure(
        f"integrate {t_end:g} {unit} @ rtol {rtol:g}",
        run,
        repetitions,
        detail="",
    )
    ratio = t_end * seconds_per_unit / measurement.per_call_seconds
    return Measurement(
        label=measurement.label,
        repetitions=measurement.repetitions,
        total_seconds=measurement.total_seconds,
        detail=f"{ratio:.2f}x real time",
    )
