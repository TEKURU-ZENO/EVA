"""Print what EVA costs to run.

    python -m uv run python scripts/run_benchmarks.py

Not part of the test suite: the numbers depend on the machine, and a suite
that fails because a laptop was busy teaches people to ignore failures.
`tests/performance/` holds loose gates against order-of-magnitude
regressions; this is the detailed picture.

The comparison between the systems is the useful part. The glucose slice has
seven modules and the cardiovascular system twenty-three, so the second would
be roughly three times the first if the cost were in the equations. Where it
is worse than that, the gap is the coupling engine's own work.

The respiratory system is the interesting third case: only six modules, but
every one of them is in a signal cycle, so each evaluation runs Picard
sweeps rather than a single pass. The gap between its per-module cost and
the other two is the price of solving a cycle, which is worth knowing before
anyone adds another one.
"""

from __future__ import annotations

import sys

import numpy as np

from backend.digital_human.state.schema import Pool
from backend.experiments.config import BASELINE_CONFIG, build_baseline
from backend.organs.cardiovascular.system import cardiovascular_system
from backend.organs.respiratory.system import build_respiratory_system
from backend.simulation.coupling.blood import BloodCompartment
from backend.simulation.coupling.engine import CouplingEngine
from backend.validation.benchmarks import evaluation_cost, integration_cost, measure


def respiratory_engine() -> CouplingEngine:
    """The respiratory system as an engine, with a pool it does not use.

    `CouplingEngine` needs a blood compartment, and the respiratory system
    touches no pool: it communicates entirely through signals. One unused
    glucose pool is the smallest honest way to satisfy that, and it costs a
    single element in the state vector.
    """
    return CouplingEngine(
        modules=build_respiratory_system(),
        blood=BloodCompartment(
            pools={
                "plasma_glucose": Pool(name="plasma_glucose", value=90.0, unit="mg/dL")
            }
        ),
    )


def main() -> int:
    print("EVA engine benchmarks\n" + "=" * 72)

    print("\nassembly (declaration checks, ordering, unit resolution)")
    print(" ", measure("cardiovascular (23 modules)", cardiovascular_system, 5))
    print(
        " ",
        measure(
            "glucose slice (7 modules)",
            lambda: build_baseline(BASELINE_CONFIG),
            5,
        ),
    )
    print(
        " ",
        measure("respiratory (6 modules, one cycle)", respiratory_engine, 5),
    )

    for name, engine in (
        ("cardiovascular", cardiovascular_system()),
        ("glucose slice", build_baseline(BASELINE_CONFIG)),
        ("respiratory", respiratory_engine()),
    ):
        print(f"\nevaluation -- {name}")
        whole, own = evaluation_cost(engine)
        print(" ", whole)
        print(" ", own)
        if "excludes" not in own.detail:
            overhead = whole.per_call_seconds - own.per_call_seconds
            share = 100.0 * overhead / whole.per_call_seconds
            print(
                f"   {'coupling overhead':<34} {overhead * 1e6:9.1f} us"
                f"             {share:.0f}% of each evaluation"
            )
        else:
            print(
                f"   {'coupling overhead':<34} "
                f"not comparable: the two measurements cover different modules"
            )

    engine = cardiovascular_system()
    print("\nintegration -- cardiovascular")
    for rtol, atol in ((1e-9, 1e-12), (1e-6, 1e-9)):
        print(
            " ",
            integration_cost(engine, t_end=2.0, samples=81, rtol=rtol, atol=atol),
        )

    print("\nintegration -- glucose slice")
    glucose = build_baseline(BASELINE_CONFIG)
    print(
        " ",
        integration_cost(
            glucose,
            t_end=BASELINE_CONFIG.t_end_min,
            samples=421,
            rtol=1e-9,
            atol=1e-11,
            seconds_per_unit=60.0,
            unit="min",
        ),
    )

    print("\nintegration -- respiratory (three minutes of breathing)")
    print(
        " ",
        integration_cost(
            respiratory_engine(), t_end=180.0, samples=1801, rtol=1e-8, atol=1e-10
        ),
    )

    print("\nreplaying published signals along a trajectory")
    times = np.linspace(0.0, 2.0, 81)
    trajectory = engine.run(t_span=(0.0, 2.0), t_eval=times, rtol=1e-6, atol=1e-9)
    print(
        " ",
        measure(
            "observables (81 samples)",
            lambda: engine.observables(trajectory),
            3,
            detail=f"{len(engine.observables(trajectory))} signals",
        ),
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
