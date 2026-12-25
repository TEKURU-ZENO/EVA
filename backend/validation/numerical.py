"""Numerical validation: does the answer depend on how it was computed?

A result that moves when the solver tolerance tightens is not a property of the
model, it is a property of the integration. The reference run is the tightest
tolerance asked for, and every looser one is measured against it.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from backend.experiments.config import ScenarioConfig, build_baseline
from backend.validation.equivalence import max_relative_deviation

__all__ = ["convergence_report"]

#: A result is taken as converged when every looser tolerance agrees with the
#: tightest one to better than this, relative.
CONVERGENCE_THRESHOLD = 1e-6


def convergence_report(
    config: ScenarioConfig,
    tolerances: Sequence[float],
    *,
    threshold: float = CONVERGENCE_THRESHOLD,
) -> dict:
    """Run a scenario at several tolerances and compare against the tightest.

    `atol` is scaled with `rtol` by the ratio the scenario itself uses, so
    tightening one does not leave the other as the binding constraint.
    """
    if len(tolerances) < 2:
        raise ValueError(
            "convergence needs at least two tolerances: one result cannot "
            "demonstrate agreement with anything"
        )

    ordered = sorted(tolerances, reverse=True)
    reference_rtol = ordered[-1]
    atol_ratio = config.atol / config.rtol

    times = np.linspace(0.0, config.t_end_min, 421)

    def glucose(rtol: float) -> np.ndarray:
        trajectory = build_baseline(config).run(
            t_span=(0.0, config.t_end_min),
            t_eval=times,
            rtol=rtol,
            atol=rtol * atol_ratio,
        )
        return trajectory["plasma_glucose"]

    reference = glucose(reference_rtol)
    deviations = {
        rtol: max_relative_deviation(glucose(rtol), reference)
        for rtol in ordered[:-1]
    }

    return {
        "scenario": config.name,
        "reference_rtol": reference_rtol,
        "deviations": deviations,
        "threshold": threshold,
        "converged": all(value < threshold for value in deviations.values()),
    }
