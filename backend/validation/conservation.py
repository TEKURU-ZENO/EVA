"""Closing the book on any quantity a module declares.

One function, no organ names. Everything it needs -- which pools store the
quantity, which reported rates bring it into the system and which take it out
-- comes from `CouplingEngine.conserved_quantities`, which merges what the
modules themselves declared.

The rates are re-read from each module's `get_outputs` as the trajectory is
replayed, not taken from the fluxes the engine summed. That is the whole point
of the check: a residual computed from the engine's own fluxes is zero whether
or not a flux went missing, because both sides would come from one accounting.
Reading the self-reports makes them independent, so a module that reports more
than it delivers moves the residual.
"""

from __future__ import annotations

import numpy as np
from scipy.integrate import cumulative_trapezoid

from backend.simulation.coupling.engine import RATE_PREFIX, CouplingEngine
from backend.simulation.solvers.integrator import Trajectory

__all__ = ["quantity_balance_residual", "reported_rates"]


def reported_rates(
    trajectory: Trajectory, engine: CouplingEngine, quantity: str
) -> dict[tuple[str, str], np.ndarray]:
    """Replay the trajectory and collect each declared rate over time.

    Keys are `(module key, output key)`, as declared, so two modules
    reporting under the same name stay apart.
    """
    quantities = engine.conserved_quantities()
    if quantity not in quantities:
        raise KeyError(
            f"no module in this system declares a quantity {quantity!r}; "
            f"declared: {sorted(quantities)}"
        )
    book = quantities[quantity]
    wanted = (*book.produces, *book.disposes)

    names = engine.variable_names()
    samples = len(trajectory.time)
    collected: dict[tuple[str, str], np.ndarray] = {
        rate: np.zeros(samples) for rate in wanted
    }

    for step, t in enumerate(trajectory.time):
        vector = np.array([trajectory[name][step] for name in names])
        unpacked = engine.unpack(vector)
        pools = unpacked.pools
        published: dict[str, float] = {}
        pool_rates: dict[str, float] = dict.fromkeys(engine.pool_names(), 0.0)

        for key in engine.evaluation_order():
            module = engine.module(key)
            signals = {
                name: (
                    pool_rates[name[len(RATE_PREFIX) :]]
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
                pool_rates[pool] += flux
            # Transport changes a pool too; a `rate:` consumer replayed
            # without it would be handed a rate the run never saw.
            for (source, target), transfer in result.transport.items():
                pool_rates[source] -= transfer
                pool_rates[target] += transfer
            published.update(result.signals)

            outputs = module.get_outputs()
            for owner, output_key in wanted:
                if owner == key:
                    collected[owner, output_key][step] = outputs[output_key]

    return collected


def quantity_balance_residual(
    trajectory: Trajectory, engine: CouplingEngine, quantity: str
) -> tuple[np.ndarray, float]:
    """Unaccounted quantity over time, and the throughput it scales to.

    Returns the residual at each sampled time -- zero at the first sample by
    construction -- and the total mass that passed through the system, so a
    caller can report the residual as a fraction of it rather than as a bare
    number whose size means nothing on its own.
    """
    # reported_rates raises if the quantity is undeclared, so this lookup is
    # safe only after it.
    rates = reported_rates(trajectory, engine, quantity)
    book = engine.conserved_quantities()[quantity]
    time = trajectory.time

    produced = sum((rates[rate] for rate in book.produces), start=np.zeros(len(time)))
    disposed = sum((rates[rate] for rate in book.disposes), start=np.zeros(len(time)))

    net = cumulative_trapezoid(produced - disposed, time, initial=0.0)
    stored = np.sum([trajectory[pool] for pool in sorted(book.pools)], axis=0)

    throughput = float(cumulative_trapezoid(produced + disposed, time, initial=0.0)[-1])
    if throughput <= 0.0:
        raise ValueError(
            f"no {quantity} passed through the system, so a balance residual "
            f"cannot be expressed as a fraction of throughput"
        )

    return (stored - stored[0]) - net, throughput
