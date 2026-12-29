"""Glucose mass balance across an assembled system.

The glucose subsystem is not closed: glucose enters from the gut and the liver,
and leaves through peripheral and insulin-independent utilization and through
urine. The balance therefore asks a different question than conservation --
does the change in stored glucose match what the organs report having produced
and disposed of?

Crucially the reported rates come from each module's `get_outputs`, not from
the fluxes the engine summed. A residual computed from the engine's own fluxes
would be zero whether or not a flux went missing, because the trajectory and
the residual would both be built from the same accounting. Reading the organs'
self-reports instead makes the two sides independent, so a module that reports
more than it delivers shows up.
"""

from __future__ import annotations

import numpy as np
from scipy.integrate import cumulative_trapezoid

from backend.simulation.coupling.engine import RATE_PREFIX, CouplingEngine
from backend.simulation.solvers.integrator import Trajectory

__all__ = ["glucose_balance_residual", "reported_glucose_rates"]

#: Pools holding glucose. Transport between them is internal to the subsystem
#: and cancels, so only their sum enters the balance.
_GLUCOSE_POOLS = ("plasma_glucose", "tissue_glucose")


def reported_glucose_rates(
    trajectory: Trajectory, engine: CouplingEngine
) -> dict[str, np.ndarray]:
    """Replay the trajectory and collect what each organ reports it did.

    Re-evaluates every module at each sampled state, in the engine's own
    evaluation order, and reads the rates out of `get_outputs`.
    """
    names = engine.variable_names()
    samples = len(trajectory.time)

    collected: dict[str, np.ndarray] = {
        key: np.zeros(samples)
        for key in (
            "appearance",
            "production",
            "excretion",
            "insulin_dependent_utilization",
            "insulin_independent_utilization",
        )
    }

    for step, t in enumerate(trajectory.time):
        vector = np.array([trajectory[name][step] for name in names])
        unpacked = engine.unpack(vector)
        pools = unpacked.pools
        published: dict[str, float] = {}
        rates: dict[str, float] = dict.fromkeys(_GLUCOSE_POOLS, 0.0)

        for key in engine.evaluation_order():
            module = engine.module(key)
            signals = {
                name: (
                    rates[name[len(RATE_PREFIX) :]]
                    if name.startswith(RATE_PREFIX)
                    else published[name]
                )
                for name in module.required_signals()
            }
            result = module.step(
                t,
                {name: pools[name] for name in module.required_pools()},
                unpacked.organs[key],
                signals,
            )
            for pool, flux in result.fluxes.items():
                if pool in rates:
                    rates[pool] += flux
            # Transport changes a pool too, and the pancreas reads
            # rate:plasma_glucose during this replay. Leaving it out would
            # hand the replay a different rate than the run saw.
            for (source, target), transfer in result.transport.items():
                if source in rates:
                    rates[source] -= transfer
                if target in rates:
                    rates[target] += transfer
            published.update(result.signals)

            outputs = module.get_outputs()
            if "Ra" in outputs:
                collected["appearance"][step] = outputs["Ra"]
            if "egp" in outputs:
                collected["production"][step] = outputs["egp"]
            if "excretion" in outputs:
                collected["excretion"][step] = outputs["excretion"]
            if "insulin_dependent_utilization" in outputs:
                collected["insulin_dependent_utilization"][step] = outputs[
                    "insulin_dependent_utilization"
                ]
                collected["insulin_independent_utilization"][step] = outputs[
                    "insulin_independent_utilization"
                ]

    return collected


def glucose_balance_residual(
    trajectory: Trajectory, engine: CouplingEngine
) -> tuple[np.ndarray, float]:
    """Unaccounted glucose over time, and the total throughput it scales to.

    Returns the residual in mg/kg at each sampled time -- zero at the first
    sample by construction -- and the total mass that passed through the
    system, so a caller can report the residual as a fraction of it rather
    than as a bare number whose size means nothing on its own.
    """
    rates = reported_glucose_rates(trajectory, engine)
    time = trajectory.time

    produced = rates["appearance"] + rates["production"]
    disposed = (
        rates["excretion"]
        + rates["insulin_dependent_utilization"]
        + rates["insulin_independent_utilization"]
    )

    net = cumulative_trapezoid(produced - disposed, time, initial=0.0)
    stored = np.sum([trajectory[pool] for pool in _GLUCOSE_POOLS], axis=0)

    throughput = float(cumulative_trapezoid(produced + disposed, time, initial=0.0)[-1])
    if throughput <= 0.0:
        raise ValueError(
            "no glucose passed through the system, so a balance residual "
            "cannot be expressed as a fraction of throughput"
        )

    return (stored - stored[0]) - net, throughput
