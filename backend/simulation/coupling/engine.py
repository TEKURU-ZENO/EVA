"""Assembles organ modules into one coupled system.

The engine is the only path between modules. It slices the state vector, hands
each module a read-only view of exactly the pools and signals that module
declared, and sums the returned fluxes into the pool derivatives. No module
ever sees another module's state, and no module can reach a pool or signal it
did not declare -- `OrganSimulator.step` enforces that, so the guarantee does
not rest on the engine remembering to be careful.

Two kinds of coupling, because the reference model needs both:

* **Pools** are integrated state shared between modules (plasma glucose, portal
  insulin).
* **Signals** are derived values republished each evaluation. The pancreas
  needs `rate:plasma_glucose`, the summed derivative of a pool, which no pool
  can carry; the liver needs the pancreas's secretion rate. Modules are
  topologically ordered so producers evaluate before consumers, and a cycle
  raises rather than looping.

State vector layout is `[pools..., <module>.<variable>...]`, modules in
insertion order. Every variable is named, so a failure says which one.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass
from itertools import pairwise
from typing import Any

import numpy as np

from backend.digital_human.state.schema import OrganState
from backend.simulation.core.contracts import OrganSimulator
from backend.simulation.coupling.blood import BloodCompartment
from backend.simulation.solvers.integrator import Trajectory, integrate

__all__ = ["CouplingEngine", "SignalCycle", "UnpackedState"]

#: Prefix marking a signal the engine supplies: the summed derivative of a pool.
RATE_PREFIX = "rate:"


class SignalCycle(Exception):
    """Module signal dependencies cannot be ordered."""


@dataclass(frozen=True)
class UnpackedState:
    """A state vector read back as pools and per-organ states."""

    pools: dict[str, float]
    organs: dict[str, OrganState]


class CouplingEngine:
    """One combined right-hand side over the blood pools and every organ."""

    def __init__(
        self,
        modules: Mapping[str, OrganSimulator],
        blood: BloodCompartment,
    ):
        if not modules:
            raise ValueError("a coupling engine with no modules simulates nothing")

        self._modules = dict(modules)
        self._blood = blood
        self._pool_names = blood.pool_names()
        self._pool_index = {name: i for i, name in enumerate(self._pool_names)}

        self._check_pool_wiring()
        self._order = self._resolve_order()

        self._organ_variables: dict[str, list[str]] = {}
        self._organ_units: dict[str, dict[str, str]] = {}
        self._initial_values: dict[str, list[float]] = {}
        for key, module in self._modules.items():
            state = module.initial_state()
            self._organ_variables[key] = list(state.variables)
            self._organ_units[key] = dict(state.units)
            self._initial_values[key] = list(state.variables.values())

        self._slices: dict[str, slice] = {}
        offset = len(self._pool_names)
        for key, variables in self._organ_variables.items():
            self._slices[key] = slice(offset, offset + len(variables))
            offset += len(variables)
        self._width = offset

    # -- wiring ------------------------------------------------------------

    def _check_pool_wiring(self) -> None:
        for key, module in self._modules.items():
            for label, pools in (
                ("requires", module.required_pools()),
                ("contributes to", module.contributed_pools()),
            ):
                unknown = sorted(p for p in pools if p not in self._blood)
                if unknown:
                    raise KeyError(
                        f"module {key!r} {label} pool(s) the blood compartment "
                        f"does not have: {unknown}. "
                        f"Available: {self._pool_names}"
                    )

    def _resolve_order(self) -> list[str]:
        """Order modules so every signal's producer runs before its consumers."""
        providers: dict[str, str] = {}
        for key, module in self._modules.items():
            for signal in module.provided_signals():
                if signal in providers:
                    raise KeyError(
                        f"signal {signal!r} is published by both "
                        f"{providers[signal]!r} and {key!r}; a signal needs "
                        f"exactly one producer"
                    )
                providers[signal] = key

        # key -> keys that must run before it
        predecessors: dict[str, set[str]] = {key: set() for key in self._modules}

        for key, module in self._modules.items():
            for signal in module.required_signals():
                if signal.startswith(RATE_PREFIX):
                    pool = signal[len(RATE_PREFIX) :]
                    if pool not in self._blood:
                        raise KeyError(
                            f"module {key!r} requires {signal!r} but the blood "
                            f"compartment has no pool {pool!r}"
                        )
                    if pool in module.contributed_pools():
                        raise SignalCycle(
                            f"module {key!r} requires {signal!r} while also "
                            f"contributing to pool {pool!r}: a module cannot "
                            f"depend on a rate it is still changing"
                        )
                    for other, other_module in self._modules.items():
                        if pool in other_module.contributed_pools():
                            predecessors[key].add(other)
                    continue

                if signal not in providers:
                    raise KeyError(
                        f"module {key!r} requires signal {signal!r}, which no "
                        f"module publishes. Providers available: "
                        f"{sorted(providers)}"
                    )
                predecessors[key].add(providers[signal])

        order: list[str] = []
        remaining = {key: set(deps) for key, deps in predecessors.items()}
        while remaining:
            ready = sorted(key for key, deps in remaining.items() if not deps)
            if not ready:
                stuck = ", ".join(
                    f"{key} ({self._modules[key].name}) waiting on "
                    f"{sorted(remaining[key])}"
                    for key in sorted(remaining)
                )
                raise SignalCycle(f"signal dependencies form a cycle: {stuck}")
            for key in ready:
                order.append(key)
                del remaining[key]
            for deps in remaining.values():
                deps.difference_update(ready)
        return order

    # -- layout ------------------------------------------------------------

    def required_max_step(self) -> float | None:
        """The tightest step-size constraint any module declares."""
        declared = [
            step
            for step in (module.max_step() for module in self._modules.values())
            if step is not None
        ]
        return min(declared) if declared else None

    def non_negative_indices(self) -> list[int]:
        """State-vector positions that hold a mass and cannot go negative.

        Every shared pool holds mass by definition -- they are the medium the
        organs exchange through -- and each module adds whichever of its own
        variables it declares. `integrate` has had the guard since Task 4;
        until now nothing supplied these indices, so the guard was tested and
        never engaged by a run that produces a result. See ledger Ruling 59.
        """
        indices = list(range(len(self._pool_names)))
        offset = len(self._pool_names)
        for key, variables in self._organ_variables.items():
            declared = self._modules[key].non_negative_state()
            unknown = sorted(declared - set(variables))
            if unknown:
                raise KeyError(
                    f"module {key!r} declares {unknown} non-negative, but has "
                    f"no such state variable. Its own variables are "
                    f"{sorted(variables)}."
                )
            for position, variable in enumerate(variables):
                if variable in declared:
                    indices.append(offset + position)
            offset += len(variables)
        return indices

    def required_breakpoints(self) -> tuple[float, ...]:
        """Every time at which some module's inputs change discontinuously."""
        edges: set[float] = set()
        for module in self._modules.values():
            edges.update(module.breakpoints())
        return tuple(sorted(edges))

    def evaluation_order(self) -> list[str]:
        """Module keys in the order the right-hand side evaluates them."""
        return list(self._order)

    def module(self, key: str) -> OrganSimulator:
        """The assembled module registered under `key`.

        Read-only access for tooling that reports on a built system -- the
        traceability tables, for one. Without it such callers reach into
        `_modules`, and a private attribute with outside callers is not
        private any more.
        """
        try:
            return self._modules[key]
        except KeyError:
            raise KeyError(
                f"no module {key!r} in this engine; it holds {sorted(self._modules)}"
            ) from None

    def variable_names(self) -> list[str]:
        names = list(self._pool_names)
        for key, variables in self._organ_variables.items():
            names.extend(f"{key}.{variable}" for variable in variables)
        return names

    def initial_vector(self) -> np.ndarray:
        vector = np.zeros(self._width, dtype=float)
        vector[: len(self._pool_names)] = self._blood.initial_values()
        for key in self._modules:
            vector[self._slices[key]] = self._initial_values[key]
        return vector

    def unpack(self, vector: np.ndarray) -> UnpackedState:
        """Read a state vector back as pools and per-organ states."""
        vector = np.asarray(vector, dtype=float)
        if vector.size != self._width:
            raise ValueError(
                f"state vector has {vector.size} entries, expected {self._width}"
            )
        return UnpackedState(
            pools={
                name: float(vector[index]) for name, index in self._pool_index.items()
            },
            organs={
                key: OrganState(
                    variables=dict(
                        zip(
                            self._organ_variables[key],
                            (float(v) for v in vector[self._slices[key]]),
                            strict=True,
                        )
                    ),
                    units=self._organ_units[key],
                )
                for key in self._modules
            },
        )

    # -- dynamics ----------------------------------------------------------

    def assemble_rhs(self) -> Callable[[float, np.ndarray], np.ndarray]:
        """Build the combined derivative function."""

        def rhs(t: float, y: np.ndarray) -> np.ndarray:
            derivative = np.zeros(self._width, dtype=float)
            pools = {name: float(y[index]) for name, index in self._pool_index.items()}
            published: dict[str, float] = {}

            for key in self._order:
                module = self._modules[key]
                variables = self._organ_variables[key]

                # model_construct skips validation in the hot path; the engine
                # guarantees the shape, and this runs once per module per
                # solver evaluation.
                state = OrganState.model_construct(
                    variables=dict(
                        zip(
                            variables,
                            (float(v) for v in y[self._slices[key]]),
                            strict=True,
                        )
                    ),
                    units=self._organ_units[key],
                )

                inputs = {name: pools[name] for name in module.required_pools()}
                signals = {
                    name: (
                        float(derivative[self._pool_index[name[len(RATE_PREFIX) :]]])
                        if name.startswith(RATE_PREFIX)
                        else published[name]
                    )
                    for name in module.required_signals()
                }

                result = module.step(t, inputs, state, signals)

                missing = set(variables) - set(result.derivatives)
                if missing:
                    raise KeyError(
                        f"module {key!r} returned no derivative for: {sorted(missing)}"
                    )
                if variables:
                    derivative[self._slices[key]] = [
                        result.derivatives[name] for name in variables
                    ]
                for pool, flux in result.fluxes.items():
                    derivative[self._pool_index[pool]] += flux
                published.update(result.signals)

            return derivative

        return rhs

    def run(
        self,
        t_span: tuple[float, float],
        t_eval: np.ndarray,
        **solver_kwargs: Any,
    ) -> Trajectory:
        """Integrate the coupled system.

        The integration is split at every breakpoint the modules declare, so
        a narrow input -- a one-minute meal, a drug infusion -- cannot be
        stepped over. Within each segment the right-hand side is smooth and the
        solver takes whatever steps it likes. A run whose modules declare no
        breakpoint takes exactly the path it took before segmentation existed.

        Any step-size constraint the modules declare is applied unless the
        caller set one explicitly; the tightest wins, since a step small enough
        for one module is small enough for a module that asked for more.
        """
        solver_kwargs.setdefault("max_step", self.required_max_step())
        solver_kwargs.setdefault("non_negative", self.non_negative_indices())

        t_eval = np.asarray(t_eval, dtype=float)
        start, end = float(t_span[0]), float(t_span[1])
        # Checked here, for both paths. Without breakpoints these reach
        # solve_ivp, which rejects them; with breakpoints an out-of-span point
        # matched no segment and silently vanished from the output, and an
        # out-of-order one came back quietly re-sorted.
        if t_eval.size and (
            t_eval[0] < start
            or t_eval[-1] > end
            or t_eval.min() < start
            or t_eval.max() > end
        ):
            raise ValueError(
                f"requested output times outside the span {(start, end)}: "
                f"[{t_eval.min()}, {t_eval.max()}]"
            )
        if t_eval.size > 1 and np.any(np.diff(t_eval) < 0.0):
            raise ValueError(
                "requested output times must be in ascending order; "
                "segmentation would otherwise return them re-sorted without "
                "saying so"
            )
        rhs = self.assemble_rhs()
        names = self.variable_names()

        interior = [edge for edge in self.required_breakpoints() if start < edge < end]
        if not interior:
            return integrate(
                rhs=rhs,
                y0=self.initial_vector(),
                t_span=(start, end),
                t_eval=t_eval,
                names=names,
                **solver_kwargs,
            )

        bounds = [start, *interior, end]
        state = self.initial_vector()
        remaining = t_eval
        times: list[np.ndarray] = []
        values: list[np.ndarray] = []

        for left, right in pairwise(bounds):
            inside = (remaining >= left) & (remaining <= right)
            wanted = remaining[inside]
            # Dropped from `remaining`, so a point sitting exactly on a
            # breakpoint is reported once, by the first segment holding it.
            remaining = remaining[~inside]

            sampled = np.unique(np.concatenate([[left], wanted, [right]]))
            segment = integrate(
                rhs=rhs,
                y0=state,
                t_span=(left, right),
                t_eval=sampled,
                names=names,
                **solver_kwargs,
            )
            state = segment.y[:, -1]

            if wanted.size:
                keep = np.isin(sampled, wanted)
                times.append(sampled[keep])
                values.append(segment.y[:, keep])

        if not times:
            raise ValueError(
                f"no requested output time falls inside {t_span}; nothing to report"
            )
        return Trajectory(
            time=np.concatenate(times),
            y=np.concatenate(values, axis=1),
            names=names,
        )
