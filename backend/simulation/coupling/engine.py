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

from backend.digital_human.state.quantities import Quantity
from backend.digital_human.state.schema import OrganState
from backend.digital_human.state.units import UnitMismatch
from backend.simulation.core.capability import (
    CONSENT_ONLY,
    Capability,
    UndeclaredCapability,
)
from backend.simulation.core.conservation import AggregateQuantity
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.core.delay import SignalHistory
from backend.simulation.core.events import StateEvent
from backend.simulation.coupling.blood import BloodCompartment
from backend.simulation.solvers.integrator import (
    IntegrationFailed,
    Trajectory,
    integrate,
)

__all__ = [
    "CouplingEngine",
    "ImplicitSignalsDidNotConverge",
    "SignalCycle",
    "UnpackedState",
]

#: How many times a terminal event may fire in one run before the engine
#: calls it a loop. A module whose effect does not move its own trigger
#: away from zero re-fires at the same instant forever, and a hang is a
#: worse failure than an error.
MAX_EVENT_FIRINGS = 1000

#: How many Picard sweeps an opted-in signal cycle gets before the engine
#: calls it divergent, and how small the worst relative change must get
#: for it to count as settled. The tolerance is well inside the solver's
#: own, so the algebraic loop is never the limiting error.
IMPLICIT_MAX_SWEEPS = 200
IMPLICIT_TOLERANCE = 1e-12

#: Prefix marking a signal the engine supplies: the summed derivative of a pool.
RATE_PREFIX = "rate:"


def _strongly_connected(graph: dict[str, set[str]]) -> list[set[str]]:
    """Strongly connected components of `graph`, as Tarjan's algorithm finds them.

    `graph[key]` holds the nodes that must run before `key`, so an edge runs
    from each of those to `key`; the direction does not matter to the answer,
    since a component is strongly connected either way round.

    Written iteratively. A physiological system is unlikely to nest deeply
    enough to overflow a recursive version, but a right-hand side that fails
    with a recursion error instead of naming the cycle would be a poor way to
    find that out.
    """
    index: dict[str, int] = {}
    low: dict[str, int] = {}
    on_stack: set[str] = set()
    stack: list[str] = []
    components: list[set[str]] = []
    counter = 0

    for root in sorted(graph):
        if root in index:
            continue
        work: list[tuple[str, list[str]]] = [(root, sorted(graph[root]))]
        index[root] = low[root] = counter
        counter += 1
        stack.append(root)
        on_stack.add(root)

        while work:
            node, pending = work[-1]
            if pending:
                nxt = pending.pop()
                if nxt not in graph:
                    continue
                if nxt not in index:
                    index[nxt] = low[nxt] = counter
                    counter += 1
                    stack.append(nxt)
                    on_stack.add(nxt)
                    work.append((nxt, sorted(graph[nxt])))
                elif nxt in on_stack:
                    low[node] = min(low[node], index[nxt])
            else:
                work.pop()
                if work:
                    parent = work[-1][0]
                    low[parent] = min(low[parent], low[node])
                if low[node] == index[node]:
                    component: set[str] = set()
                    while True:
                        member = stack.pop()
                        on_stack.discard(member)
                        component.add(member)
                        if member == node:
                            break
                    components.append(component)

    return components


class SignalCycle(Exception):
    """Module signal dependencies cannot be ordered."""


class ImplicitSignalsDidNotConverge(Exception):
    """An opted-in signal cycle did not settle on a fixed point."""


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

        self._check_capabilities()
        self._check_pool_wiring()
        self._quantities = self._aggregate_quantities()
        self._signal_units = self._collect_signal_units()
        self._applied_conversions = self._check_signal_units()
        self._delays = self._collect_delays()
        self._history: dict[str, SignalHistory] = {
            signal: SignalHistory() for signal in self._delays
        }
        self._stages = self._resolve_order()
        self._order = [key for stage in self._stages for key in stage]
        self._group_signals = {
            stage: frozenset(
                signal
                for key in stage
                for signal in self._modules[key].provided_signals()
            )
            for stage in self._stages
            if len(stage) > 1
        }
        self._check_implicit_guesses()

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

    def _check_capabilities(self) -> None:
        """Refuse a module whose capability claim disagrees with its code.

        Both directions are errors. An undeclared feature means the claim is
        behind the code; a declared one the module does not use means the
        claim was left behind when the feature was removed. Either way the
        declaration has stopped describing the module, which is the only
        thing that made it worth reading.
        """
        for key, module in self._modules.items():
            claimed = module.capabilities()
            used = module.used_capabilities()
            undeclared = sorted(c.value for c in used - claimed)
            if undeclared:
                raise UndeclaredCapability(
                    f"module {key!r} uses capability(ies) {undeclared} without "
                    f"declaring them. Add them to capabilities()."
                )
            unused = sorted(c.value for c in claimed - used - CONSENT_ONLY)
            if unused:
                raise UndeclaredCapability(
                    f"module {key!r} declares capability(ies) {unused} that "
                    f"nothing in its declarations uses. Remove them, or "
                    f"declare the feature they describe."
                )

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
            for source, target in sorted(module.transported_pairs()):
                unknown = sorted(p for p in (source, target) if p not in self._blood)
                if unknown:
                    raise KeyError(
                        f"module {key!r} transports between pool(s) the blood "
                        f"compartment does not have: {unknown}. "
                        f"Available: {self._pool_names}"
                    )
                if source == target:
                    raise KeyError(
                        f"module {key!r} declares a transport from pool "
                        f"{source!r} to itself, which moves nothing"
                    )

    def _collect_delays(self) -> dict[str, float]:
        """Every delayed signal and the shortest lag anyone reads it at.

        One history per signal, shared by its consumers, because the signal
        has one past however many modules ask about it. The shortest lag is
        what bounds the solver's step: a step longer than the lag steps over
        the entire window the history is meant to cover.
        """
        lags: dict[str, float] = {}
        for key, module in self._modules.items():
            declared = module.delayed_signals()
            unknown = sorted(set(declared) - module.required_signals())
            if unknown:
                raise KeyError(
                    f"module {key!r} declares a delay on signal(s) it does not "
                    f"consume: {unknown}. It requires "
                    f"{sorted(module.required_signals())}."
                )
            for signal, delay in declared.items():
                if signal.startswith(RATE_PREFIX):
                    raise KeyError(
                        f"module {key!r} asks for {signal!r} delayed. A pool's "
                        f"rate is the engine's own signal and is not recorded "
                        f"over time; integrate the pool instead."
                    )
                lags[signal] = min(lags.get(signal, delay.lag), delay.lag)
        return lags

    def _collect_signal_units(self) -> dict[str, str]:
        """Every signal's unit: what producers declare, plus the rates.

        `rate:<pool>` is the engine's own signal, so the engine states its
        unit rather than waiting for a module to: it is the pool's unit per
        minute, because that is what the right-hand side is in.
        """
        units: dict[str, str] = {
            f"{RATE_PREFIX}{pool}": f"{self._blood.unit(pool)}/min"
            for pool in self._pool_names
        }
        for key, module in self._modules.items():
            declared = module.signal_units()
            unknown = sorted(set(declared) - module.provided_signals())
            if unknown:
                raise KeyError(
                    f"module {key!r} declares units for signal(s) it does not "
                    f"publish: {unknown}. Its signals are "
                    f"{sorted(module.provided_signals())}."
                )
            units.update(declared)
        return units

    def _check_signal_units(self) -> dict[str, tuple[tuple[str, float, float], ...]]:
        """Compare each consumer's expected unit against the published one.

        Silence on either side is not an error: a module that declares no
        unit makes no claim, and inventing one for it would be the guess this
        project refuses. Where both sides speak and disagree, the consumer
        must have declared a conversion that starts at the published unit and
        ends at the expected one -- see
        `backend.digital_human.state.quantities`.

        Returns, per module, the conversions to apply in the right-hand side,
        resolved here so the hot loop does no lookups it can avoid.
        """
        resolved: dict[str, tuple[tuple[str, float, float], ...]] = {}

        for key, module in self._modules.items():
            required = module.required_signals()
            expected = module.required_signal_units()
            conversions = module.signal_conversions()

            for label, declared in (
                ("units", set(expected)),
                ("conversions", set(conversions)),
            ):
                unknown = sorted(declared - required)
                if unknown:
                    raise KeyError(
                        f"module {key!r} declares signal {label} for signal(s) "
                        f"it does not consume: {unknown}. It requires "
                        f"{sorted(required)}."
                    )

            applied: list[tuple[str, float, float]] = []
            for signal in sorted(required):
                wanted = expected.get(signal)
                published = self._signal_units.get(signal)
                if wanted is None or published is None:
                    continue
                conversion = conversions.get(signal)
                quantity = Quantity(value=1.0, unit=published)
                try:
                    quantity.to(wanted, conversion)
                except UnitMismatch as mismatch:
                    raise UnitMismatch(
                        f"signal {signal!r} into module {key!r}: {mismatch}"
                    ) from None
                if conversion is not None:
                    applied.append((signal, conversion.factor, conversion.offset))
            resolved[key] = tuple(applied)

        return resolved

    def signal_units(self) -> dict[str, str]:
        """Every signal in this system and the unit it carries."""
        return dict(self._signal_units)

    def _aggregate_quantities(self) -> dict[str, AggregateQuantity]:
        """Merge every module's share of each conserved quantity into one book.

        Pools union: the gut says glucose is stored in plasma, the periphery
        says it is also stored in tissue, and both are right. Rates carry the
        module they came from, because a validator reads each from that
        module's own `get_outputs` and two modules may use the same key.
        """
        pools: dict[str, set[str]] = {}
        produces: dict[str, list[tuple[str, str]]] = {}
        disposes: dict[str, list[tuple[str, str]]] = {}

        for key, module in self._modules.items():
            reported = set(module.get_outputs())
            for quantity in module.conserved_quantities():
                unknown = sorted((quantity.produces | quantity.disposes) - reported)
                if unknown:
                    raise KeyError(
                        f"module {key!r} declares rate(s) {unknown} for "
                        f"quantity {quantity.name!r}, but its get_outputs() "
                        f"reports {sorted(reported)}. A declared rate nobody "
                        f"reports silently counts as zero."
                    )
                unknown_pools = sorted(
                    p for p in quantity.pools if p not in self._blood
                )
                if unknown_pools:
                    raise KeyError(
                        f"module {key!r} says quantity {quantity.name!r} is "
                        f"stored in pool(s) the blood compartment does not "
                        f"have: {unknown_pools}"
                    )
                pools.setdefault(quantity.name, set()).update(quantity.pools)
                produces.setdefault(quantity.name, []).extend(
                    (key, rate) for rate in sorted(quantity.produces)
                )
                disposes.setdefault(quantity.name, []).extend(
                    (key, rate) for rate in sorted(quantity.disposes)
                )

        # Over the union of names, not over `pools`: a module may declare a
        # quantity by its rates alone, with the pools named elsewhere.
        names = set(pools) | set(produces) | set(disposes)
        return {
            name: AggregateQuantity(
                name=name,
                pools=frozenset(pools.get(name, ())),
                produces=tuple(produces.get(name, ())),
                disposes=tuple(disposes.get(name, ())),
            )
            for name in sorted(names)
        }

    def conserved_quantities(self) -> dict[str, AggregateQuantity]:
        """Every quantity this system's modules declare, merged by name."""
        return dict(self._quantities)

    def _resolve_order(self) -> list[tuple[str, ...]]:
        """Order modules into stages a right-hand side can walk.

        A stage of one module is the ordinary case: its signals' producers
        have all run. A stage of several is a cycle whose members every one
        opted into solving implicitly; they are evaluated together, to a
        fixed point, by `assemble_rhs`. A cycle nobody opted into still
        raises, because a cycle is a mistake until a module says otherwise.
        """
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
                    own = module.contributed_pools() | {
                        end for pair in module.transported_pairs() for end in pair
                    }
                    if pool in own:
                        raise SignalCycle(
                            f"module {key!r} requires {signal!r} while also "
                            f"contributing to pool {pool!r}: a module cannot "
                            f"depend on a rate it is still changing"
                        )
                    for other, other_module in self._modules.items():
                        # Transport changes a pool without that pool
                        # appearing in contributed_pools, so a transporter
                        # left out here would leave the consumer reading a
                        # rate of zero and nothing would say so.
                        touched = other_module.contributed_pools() | {
                            end
                            for pair in other_module.transported_pairs()
                            for end in pair
                        }
                        if pool in touched:
                            predecessors[key].add(other)
                    continue

                if signal not in providers:
                    raise KeyError(
                        f"module {key!r} requires signal {signal!r}, which no "
                        f"module publishes. Providers available: "
                        f"{sorted(providers)}"
                    )
                if signal in module.delayed_signals():
                    # No edge: the value this module wants is already in the
                    # history, so the producer need not go first. This is
                    # what lets a delay close a loop the engine would
                    # otherwise refuse -- see tests/coupling/test_delays.py.
                    continue
                predecessors[key].add(providers[signal])

        stages: list[tuple[str, ...]] = []
        remaining = {key: set(deps) for key, deps in predecessors.items()}
        while remaining:
            ready = sorted(key for key, deps in remaining.items() if not deps)
            if not ready:
                group = self._implicit_group(remaining)
                stages.append(group)
                for key in group:
                    del remaining[key]
                for deps in remaining.values():
                    deps.difference_update(group)
                continue
            for key in ready:
                stages.append((key,))
                del remaining[key]
            for deps in remaining.values():
                deps.difference_update(ready)
        return stages

    def _implicit_group(self, remaining: dict[str, set[str]]) -> tuple[str, ...]:
        """The next cycle to solve, if every module in it agreed to be solved.

        Not everything still waiting: a module downstream of a cycle is stuck
        too, and folding it into the group would make it iterate as part of an
        algebraic system it has nothing to do with. The group is a strongly
        connected component -- the modules that genuinely need each other --
        and specifically one whose own dependencies are all inside it, so it
        can be solved before anything that waits on it.

        Solving a subset of a cycle is not possible; it is one algebraic
        system. So the opt-in has to be unanimous within the component, and a
        single holdout puts the whole thing back to being an error.
        """
        components = _strongly_connected(remaining)
        ready = [
            component
            for component in components
            if len(component) > 1
            and all(
                predecessor in component
                for key in component
                for predecessor in remaining[key]
            )
        ]
        if not ready:
            raise SignalCycle(
                f"signal dependencies form a cycle: {self._describe(remaining)}. "
                f"No cycle in it can be solved first, which means the cycles "
                f"themselves depend on each other."
            )

        component = min(ready, key=sorted)
        holdouts = sorted(
            key
            for key in component
            if Capability.IMPLICIT_SIGNALS not in self._modules[key].capabilities()
        )
        if holdouts:
            raise SignalCycle(
                f"signal dependencies form a cycle: {self._describe(remaining)}. "
                f"Module(s) {holdouts} in the cycle {sorted(component)} have "
                f"not declared {Capability.IMPLICIT_SIGNALS.value!r}, and a "
                f"cycle is solved as one system or not at all."
            )
        return tuple(sorted(component))

    def _describe(self, remaining: dict[str, set[str]]) -> str:
        return ", ".join(
            f"{key} ({self._modules[key].name}) waiting on {sorted(remaining[key])}"
            for key in sorted(remaining)
        )

    def _check_implicit_guesses(self) -> None:
        """Every cyclic signal needs a starting value from the one who makes it."""
        for stage, signals in self._group_signals.items():
            for key in stage:
                module = self._modules[key]
                guesses = set(module.implicit_signal_guess())
                mine = module.provided_signals() & signals
                missing = sorted(mine - guesses)
                if missing:
                    raise KeyError(
                        f"module {key!r} takes part in the signal cycle "
                        f"{sorted(stage)} but gives no starting value for "
                        f"{missing}. The iteration has to begin somewhere, and "
                        f"only the module that publishes a signal knows a "
                        f"plausible value for it."
                    )
                stray = sorted(guesses - module.provided_signals())
                if stray:
                    raise KeyError(
                        f"module {key!r} gives a starting value for signal(s) "
                        f"it does not publish: {stray}"
                    )

    # -- layout ------------------------------------------------------------

    def required_max_step(self) -> float | None:
        """The tightest step-size constraint any module declares.

        A declared delay contributes its lag. The history a delayed signal is
        read from is built from right-hand-side evaluations, so a solver step
        longer than the lag leaves the whole delay window with nothing
        recorded in it; capping at the lag guarantees at least one point
        inside. A module needing better accuracy than that declares its own
        tighter `max_step`, and the tightest still wins.
        """
        declared = [
            step
            for step in (module.max_step() for module in self._modules.values())
            if step is not None
        ]
        declared.extend(self._delays.values())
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

    def implicit_groups(self) -> tuple[frozenset[str], ...]:
        """Cycles this system solves to a fixed point, if any.

        Empty for every system that declares no cycle, which is how a reader
        can tell at a glance that a result did not depend on this feature.
        """
        return tuple(frozenset(stage) for stage in self._stages if len(stage) > 1)

    def pool_names(self) -> list[str]:
        """The shared pools, in state-vector order."""
        return list(self._pool_names)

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
        """Build the combined derivative function.

        Clears any recorded signal history: a right-hand side is built once
        per integration, and the history belongs to the integration rather
        than to the engine. `SignalHistory.record` already discards anything
        at or after each new time, so a re-run from the same start would
        overwrite it anyway -- but a run starting later would not, and the
        sensitivity sweep re-runs one engine many times.
        """
        for history in self._history.values():
            history.clear()

        def evaluate(
            key: str,
            t: float,
            y: np.ndarray,
            pools: dict[str, float],
            published: dict[str, float],
            derivative: np.ndarray,
        ) -> OrganDerivatives:
            """Run one module and hand back what it returned.

            Accumulating the result into `derivative` is the caller's job,
            because an implicit group evaluates its members repeatedly while
            settling and only the settled pass may contribute.
            """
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
            delayed = module.delayed_signals()
            signals = {
                name: (
                    self._history[name].at(t - delayed[name].lag, delayed[name].initial)
                    if name in delayed
                    else float(derivative[self._pool_index[name[len(RATE_PREFIX) :]]])
                    if name.startswith(RATE_PREFIX)
                    else published[name]
                )
                for name in module.required_signals()
            }

            for signal, factor, offset in self._applied_conversions[key]:
                signals[signal] = signals[signal] * factor + offset

            return module.step(t, inputs, state, signals)

        def accumulate(
            key: str,
            t: float,
            result: OrganDerivatives,
            published: dict[str, float],
            derivative: np.ndarray,
        ) -> None:
            variables = self._organ_variables[key]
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
            # Applied here, inside the same module's turn, so a module
            # that switches from two fluxes to one transfer adds its
            # contributions in the same order and the sum is unchanged
            # to the last bit. See tests/validation/test_equivalence.py.
            for (source, target), rate in result.transport.items():
                derivative[self._pool_index[source]] -= rate
                derivative[self._pool_index[target]] += rate
            published.update(result.signals)
            for signal, value in result.signals.items():
                history = self._history.get(signal)
                if history is not None:
                    history.record(t, value)

        def settle(
            group: tuple[str, ...],
            t: float,
            y: np.ndarray,
            pools: dict[str, float],
            published: dict[str, float],
            derivative: np.ndarray,
        ) -> None:
            """Iterate a cyclic group of modules until its signals stop moving.

            Plain Picard iteration: seed every cyclic signal with the
            guesses the modules declared, sweep the group, and repeat until
            nothing changes by more than the tolerance. It converges when
            the loop is a contraction, which covers a feedback loop with
            gain below one, and it does not converge otherwise -- a stronger
            solver would, at the cost of a root-find inside every
            right-hand-side evaluation. A loop that will not settle raises
            and names the signals, which is a better answer than a number
            nobody can defend.
            """
            for key in group:
                for signal, guess in self._modules[key].implicit_signal_guess().items():
                    published.setdefault(signal, guess)

            cyclic = sorted(self._group_signals[group])
            for _sweep in range(IMPLICIT_MAX_SWEEPS):
                before = {signal: published.get(signal, 0.0) for signal in cyclic}
                for key in group:
                    result = evaluate(key, t, y, pools, published, derivative)
                    published.update(result.signals)
                worst = max(
                    (
                        abs(published[signal] - before[signal])
                        / max(1.0, abs(published[signal]))
                        for signal in cyclic
                    ),
                    default=0.0,
                )
                if worst <= IMPLICIT_TOLERANCE:
                    break
            else:
                raise ImplicitSignalsDidNotConverge(
                    f"the signal cycle {sorted(group)} did not settle in "
                    f"{IMPLICIT_MAX_SWEEPS} sweeps; the signals involved are "
                    f"{cyclic} and the last values were "
                    f"{ {s: published.get(s) for s in cyclic} }. Picard "
                    f"iteration converges for a loop with gain below one; "
                    f"this loop does not have one."
                )

            # One settled pass, so each module contributes exactly once.
            for key in group:
                accumulate(
                    key,
                    t,
                    evaluate(key, t, y, pools, published, derivative),
                    published,
                    derivative,
                )

        def rhs(t: float, y: np.ndarray) -> np.ndarray:
            derivative = np.zeros(self._width, dtype=float)
            pools = {name: float(y[index]) for name, index in self._pool_index.items()}
            published: dict[str, float] = {}

            for stage in self._stages:
                if len(stage) == 1:
                    key = stage[0]
                    accumulate(
                        key,
                        t,
                        evaluate(key, t, y, pools, published, derivative),
                        published,
                        derivative,
                    )
                else:
                    settle(stage, t, y, pools, published, derivative)

            return derivative

        return rhs

    def _event_specs(
        self,
    ) -> tuple[tuple[str, str, StateEvent], ...]:
        """Every declared event, labelled by the module that declared it."""
        specs: list[tuple[str, str, StateEvent]] = []
        for key in self._order:
            for event in self._modules[key].events():
                specs.append((f"{key}.{event.name}", key, event))
        return tuple(specs)

    def _solver_events(
        self, specs: tuple[tuple[str, str, StateEvent], ...]
    ) -> list[Callable[[float, np.ndarray], float]]:
        """Wrap each declared trigger as a function of the whole state vector.

        The module sees only its own state and the pools, exactly as it does
        in `step`. The solver sees a scalar whose zero it can bracket.
        """
        wrapped: list[Callable[[float, np.ndarray], float]] = []
        for _label, key, event in specs:

            def trigger(
                t: float, y: np.ndarray, key: str = key, event: StateEvent = event
            ) -> float:
                unpacked = self.unpack(y)
                return float(event.trigger(t, unpacked.pools, unpacked.organs[key]))

            trigger.terminal = event.terminal  # type: ignore[attr-defined]
            trigger.direction = event.direction  # type: ignore[attr-defined]
            wrapped.append(trigger)
        return wrapped

    def _apply_event(
        self,
        label: str,
        key: str,
        event: StateEvent,
        when: float,
        state: np.ndarray,
    ) -> np.ndarray:
        """Ask the module what the crossing does, and hold it to its interface.

        The same rule as every other thing a module returns: its own
        variables, and only pools it declared. An event that could write
        anywhere would undo the isolation the whole contract is for.
        """
        unpacked = self.unpack(state)
        module = self._modules[key]
        effect = module.apply_event(
            event.name, when, unpacked.pools, unpacked.organs[key]
        )

        variables = self._organ_variables[key]
        unknown = sorted(set(effect.state) - set(variables))
        if unknown:
            raise KeyError(
                f"event {label!r} sets state variable(s) {unknown}, which "
                f"module {key!r} does not own. Its own variables are "
                f"{sorted(variables)}."
            )
        writable = module.contributed_pools() | {
            end for pair in module.transported_pairs() for end in pair
        }
        unknown_pools = sorted(set(effect.pools) - writable)
        if unknown_pools:
            raise KeyError(
                f"event {label!r} sets pool(s) {unknown_pools}, which module "
                f"{key!r} never declared. An event is not a way around the "
                f"interface; declare the pool or leave it alone."
            )

        updated = np.array(state, dtype=float, copy=True)
        offset = self._slices[key].start
        for position, variable in enumerate(variables):
            if variable in effect.state:
                updated[offset + position] = effect.state[variable]
        for pool, value in effect.pools.items():
            updated[self._pool_index[pool]] = value
        return updated

    def _run_with_events(
        self,
        bounds: list[float],
        t_eval: np.ndarray,
        rhs: Callable[[float, np.ndarray], np.ndarray],
        names: list[str],
        specs: tuple[tuple[str, str, StateEvent], ...],
        solver_kwargs: dict[str, Any],
    ) -> Trajectory:
        """Integrate between breakpoints, stopping and restarting at events.

        Each breakpoint segment is integrated; if a terminal event fires
        inside it, the output is kept up to that moment, the module's effect
        is applied, and the segment resumes from there. Output points that
        coincide with an event time are reported once, by the part of the run
        that reached them first -- the same rule segmentation already uses
        for a point sitting exactly on a breakpoint.
        """
        wrapped = self._solver_events(specs)
        labels = [label for label, _key, _event in specs]

        state = self.initial_vector()
        remaining = t_eval
        times: list[np.ndarray] = []
        values: list[np.ndarray] = []
        fired: list[tuple[str, float]] = []
        # Counts terminal stops only. A non-terminal event may fire in every
        # segment without that being a loop.
        stops = 0

        for left, right in pairwise(bounds):
            inside = (remaining >= left) & (remaining <= right)
            wanted = remaining[inside]
            remaining = remaining[~inside]
            cursor = left

            while True:
                still_wanted = wanted[wanted >= cursor]
                sampled = np.unique(np.concatenate([[cursor], still_wanted, [right]]))
                segment = integrate(
                    rhs=rhs,
                    y0=state,
                    t_span=(cursor, right),
                    t_eval=sampled,
                    names=names,
                    events=wrapped,
                    event_names=labels,
                    **solver_kwargs,
                )

                terminal = [
                    (label, when)
                    for label, when in segment.events
                    for spec_label, _key, event in specs
                    if spec_label == label and event.terminal
                ]
                fired.extend(segment.events)

                reached = segment.time
                keep = np.isin(reached, still_wanted)
                if keep.any():
                    times.append(reached[keep])
                    values.append(segment.y[:, keep])
                state = segment.y[:, -1]

                if not terminal:
                    break

                stops += 1
                if stops > MAX_EVENT_FIRINGS:
                    raise IntegrationFailed(
                        f"more than {MAX_EVENT_FIRINGS} terminal events fired "
                        f"in one run; the last were {terminal}. A module whose "
                        f"effect does not move its own trigger away from zero "
                        f"re-fires at the same instant for ever, and a hang is "
                        f"a worse failure than an error."
                    )

                # The earliest: the solver stops at the first terminal
                # crossing, and if two coincide the earlier one is the one
                # the solution actually reached.
                label, when = min(terminal, key=lambda item: item[1])
                key, event = next((k, e) for lbl, k, e in specs if lbl == label)
                state = self._apply_event(label, key, event, when, state)
                cursor = float(when)
                wanted = wanted[wanted > when]
                if cursor >= right:
                    break

        if not times:
            raise ValueError(
                f"no requested output time falls inside "
                f"{(bounds[0], bounds[-1])}; nothing to report"
            )
        order = np.argsort(np.concatenate(times), kind="stable")
        return Trajectory(
            time=np.concatenate(times)[order],
            y=np.concatenate(values, axis=1)[:, order],
            names=names,
            events=tuple(fired),
        )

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

        specs = self._event_specs()
        if specs:
            # Only when some module declares an event. A system with none --
            # the glucose reference system included -- takes exactly the path
            # it took before events existed, so the equivalence result cannot
            # move because of a feature it does not use.
            return self._run_with_events(
                bounds=[start, *interior, end],
                t_eval=t_eval,
                rhs=rhs,
                names=names,
                specs=specs,
                solver_kwargs=solver_kwargs,
            )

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
