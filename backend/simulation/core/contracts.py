"""The organ simulator contract.

Every organ in EVA implements this and nothing wider. The base class is not a
convenience: `step` is concrete and does the enforcing, so an organ physically
cannot reach outside its declared interface.

- Inputs arrive as a `MappingProxyType`, so an organ that tries to write to
  another module's view of a shared pool raises `TypeError`.
- An organ must declare the pools it reads (`required_pools`) and the pools it
  contributes to (`contributed_pools`). A flux to anything else raises
  `KeyError`.

That is the design's section 4 anti-goal made structural: the coupling engine
is the only path between modules, and no organ can opt out of it.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from collections.abc import Mapping
from dataclasses import dataclass, field
from types import MappingProxyType
from typing import ClassVar

from backend.digital_human.state.quantities import UnitConversion
from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.simulation.core.capability import Capability
from backend.simulation.core.conservation import ConservedQuantity
from backend.simulation.core.delay import Delay
from backend.simulation.core.events import EventEffect, StateEvent
from backend.simulation.core.evidence import EvidenceTier

__all__ = ["OrganDerivatives", "OrganSimulator"]


@dataclass(frozen=True)
class OrganDerivatives:
    """What one organ contributes at one instant.

    `derivatives` maps each of the organ's own state variables to its d/dt.
    `fluxes` maps a shared pool to this organ's signed contribution to it:
    positive adds to the pool, negative draws from it.
    `transport` maps an ordered pool pair to a single transfer rate. It is
    not shorthand for two fluxes: the engine applies the one number with
    opposite signs, so the transfer conserves mass bit-exactly rather than
    because the author remembered a minus sign.
    """

    derivatives: Mapping[str, float]
    fluxes: Mapping[str, float] = field(default_factory=dict)
    signals: Mapping[str, float] = field(default_factory=dict)
    #: `(source, target) -> rate`: one number the engine subtracts from the
    #: source and adds to the target, so the two sides cannot disagree.
    transport: Mapping[tuple[str, str], float] = field(default_factory=dict)


class OrganSimulator(ABC):
    """Base class for every organ module."""

    name: ClassVar[str] = ""

    _parameters: ParameterSet | None = None
    _initial_state: OrganState | None = None

    # -- lifecycle ---------------------------------------------------------

    def initialize(self, parameters: ParameterSet, initial_state: OrganState) -> None:
        """Bind parameters and the starting state."""
        self._parameters = parameters
        self._initial_state = initial_state

    @property
    def parameters(self) -> ParameterSet:
        if self._parameters is None:
            raise RuntimeError(f"{self.name}: initialize() was never called")
        return self._parameters

    # -- declaration -------------------------------------------------------

    @abstractmethod
    def required_pools(self) -> frozenset[str]:
        """Shared pools this organ reads."""

    @abstractmethod
    def contributed_pools(self) -> frozenset[str]:
        """Shared pools this organ adds to or draws from."""

    def provided_signals(self) -> frozenset[str]:
        """Derived quantities this organ publishes for other modules.

        A signal is a value, not a pool: it is recomputed each evaluation and
        never integrated. The pancreas publishes its secretion rate this way,
        because the liver's insulin extraction depends on it and no shared
        pool carries it.
        """
        return frozenset()

    def required_signals(self) -> frozenset[str]:
        """Signals this organ consumes.

        `rate:<pool>` is supplied by the engine and means the summed derivative
        of that pool, available once every contributor to it has evaluated.
        """
        return frozenset()

    def signal_units(self) -> Mapping[str, str]:
        """Units for the signals this module publishes.

        A signal is the one value that crosses between modules with no unit
        recorded anywhere: `provided_signals` returns bare names. A producer
        that switched from mg/dL to mmol/L would change every result
        downstream and break nothing. Declaring the unit lets the engine
        check it against what each consumer expects.
        """
        return {}

    def required_signal_units(self) -> Mapping[str, str]:
        """Units this module expects for the signals it consumes.

        Checked against the producer's declaration at assembly. The engine
        supplies `rate:<pool>` itself, in the pool's own unit per minute.
        """
        return {}

    def signal_conversions(self) -> Mapping[str, UnitConversion]:
        """Conversions this module declares for signals it consumes.

        The default is none, and a mismatch without one raises: EVA does not
        convert silently. A conversion here is the explicit alternative --
        it names both units, the factor, and why converting is correct, and
        it applies to this consumer's view of the signal only. The producer
        and every other consumer still see the published value.
        """
        return {}

    def delayed_signals(self) -> Mapping[str, Delay]:
        """Signals this module reads as they stood some time ago.

        Keyed by the signal's own name: the module still declares it in
        `required_signals`, and the engine hands it the delayed value in
        place of the current one. A delayed dependency creates no ordering
        constraint, because the value it wants already exists -- which is
        how a delay legitimately breaks a cycle the engine would otherwise
        refuse. See `backend.simulation.core.delay` for what the history
        costs in accuracy.
        """
        return {}

    def implicit_signal_guess(self) -> Mapping[str, float]:
        """Starting values for cyclic signals this module publishes.

        Declaring any of these, together with `Capability.IMPLICIT_SIGNALS`,
        is how a module opts into having a signal cycle solved rather than
        refused. Every module in the cycle must opt in, because they are
        solved together, and each must supply a starting value for every
        cyclic signal it publishes -- the iteration has to begin somewhere,
        and the module is the only thing that knows a plausible value.
        """
        return {}

    def non_negative_state(self) -> frozenset[str]:
        """This module's own state variables that are masses.

        Masses cannot go negative; a negative one means the model is wrong,
        not that the tolerance is loose. Not every state variable qualifies:
        remote insulin action and the beta-cell's dynamic signal are
        deviations from basal and legitimately go negative, so the engine
        cannot assume the whole vector. Default: none, so a module that says
        nothing is not policed on a guess. See ledger Ruling 59.
        """
        return frozenset()

    # -- standing ----------------------------------------------------------

    def evidence(self) -> EvidenceTier:
        """How much evidence stands behind this module's equations.

        The default is the weakest tier, not the strongest: a module that
        says nothing about its standing is treated as unvalidated, so a run
        that includes it declares as much in its output. Before this existed
        the registry was the only source, and a module nobody had written an
        entry for contributed to runs that admitted nothing about it.
        """
        return EvidenceTier.UNVALIDATED

    # -- capabilities ------------------------------------------------------

    def capabilities(self) -> frozenset[Capability]:
        """Contract V2 features this module claims to use.

        Checked at assembly against `used_capabilities`, which is derived
        from the declarations themselves. A claim that disagrees with the
        code in either direction is refused.
        """
        return frozenset()

    def used_capabilities(self) -> frozenset[Capability]:
        """Features this module's own declarations show it using.

        Derived, never restated by the author -- that is what makes
        `capabilities` checkable rather than decorative.
        """
        used: set[Capability] = set()
        if self.transported_pairs():
            used.add(Capability.TRANSPORT)
        if self.conserved_quantities():
            used.add(Capability.CONSERVATION)
        if self.signal_conversions():
            used.add(Capability.UNIT_CONVERSION)
        if self.events():
            used.add(Capability.STATE_EVENTS)
        if self.delayed_signals():
            used.add(Capability.DELAYED_SIGNALS)
        if self.implicit_signal_guess():
            used.add(Capability.IMPLICIT_SIGNALS)
        return frozenset(used)

    def transported_pairs(self) -> frozenset[tuple[str, str]]:
        """Ordered pool pairs this module moves mass between.

        A transport is one transfer, not two fluxes that happen to cancel.
        Declaring `(source, target)` lets the engine subtract from the source
        and add to the target from a single returned rate, so the two sides
        cannot drift apart in a sign error. Pools named here need not appear
        in `contributed_pools`: the transfer is the declaration.
        """
        return frozenset()

    def conserved_quantities(self) -> tuple[ConservedQuantity, ...]:
        """Quantities whose book this module helps keep.

        Each names the pools this module says store the quantity and the
        `get_outputs` keys by which it reports adding the quantity to the
        system or removing it. The engine unions these across modules, and
        `backend.validation.conservation` closes the book without knowing
        what an organ is.
        """
        return ()

    def breakpoints(self) -> tuple[float, ...]:
        """Times at which this module's inputs change discontinuously.

        A module whose right-hand side has a narrow feature -- a one-minute
        drug infusion, a short meal -- must say where, because an adaptive
        solver will otherwise step straight over it and report success.
        Tolerance control cannot catch that: away from the feature the solution
        really is smooth, so the solver is right to take long steps and wrong
        about what it skipped.

        The engine splits the integration at these times, which keeps each
        segment smooth and leaves the solver free to take long steps within it.
        Capping the step size instead works and is ruinously slow; see ledger
        Ruling 57.
        """
        return ()

    def events(self) -> tuple[StateEvent, ...]:
        """Crossings this module wants found, as functions of state.

        For a discontinuity whose time the solution decides, which
        `breakpoints` cannot express because nothing knows it in advance.
        The engine stops at a terminal one, asks `apply_event` what it does,
        and restarts; a non-terminal one is recorded and changes nothing.
        """
        return ()

    def apply_event(
        self,
        name: str,
        t: float,
        pools: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> EventEffect:
        """What the terminal event `name` does to the state at time `t`.

        Called only for a terminal event this module declared. The returned
        values are absolute and are held to this module's interface: its own
        variables, and only pools it contributes to or transports.

        `signals` carries the signals this module requires and the ones it
        publishes, evaluated at `t`. An effect may legitimately depend on a
        derived quantity -- the left ventricle records the systemic arterial
        pressure at the instant the aortic valve shuts, and that pressure is
        the arteries' assignment rule, not anybody's state. Undeclared
        signals are absent, not merely unmentioned: an event is held to the
        same interface as `step`.
        """
        raise NotImplementedError(
            f"{self.name}: event {name!r} is terminal, so it must say what it "
            f"does. Implement apply_event, or declare the event non-terminal."
        )

    def max_step(self) -> float | None:
        """Longest solver step this module can tolerate, if any.

        Prefer `breakpoints` for a discontinuity. This remains for a module
        whose right-hand side is continuous but has genuinely fine structure
        throughout, where segmentation does not apply.
        """
        return None

    @abstractmethod
    def initial_state(self) -> OrganState:
        """This organ's own starting state, with units."""

    # -- dynamics ----------------------------------------------------------

    def step(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float] | None = None,
    ) -> OrganDerivatives:
        """Evaluate the organ at time `t`. Enforces the interface, then delegates.

        Subclasses override `_compute`, never this.
        """
        frozen_inputs = MappingProxyType(dict(inputs))
        frozen_signals = MappingProxyType(dict(signals or {}))

        missing = sorted(self.required_pools() - frozen_inputs.keys())
        if missing:
            raise KeyError(
                f"{self.name}: required pool(s) not supplied: {missing}. "
                f"The coupling engine must provide every declared input."
            )

        missing_signals = sorted(self.required_signals() - frozen_signals.keys())
        if missing_signals:
            raise KeyError(
                f"{self.name}: required signal(s) not supplied: {missing_signals}. "
                f"The coupling engine must evaluate their producers first."
            )

        result = self._compute(t, frozen_inputs, state, frozen_signals)

        undeclared = sorted(set(result.fluxes) - self.contributed_pools())
        if undeclared:
            raise KeyError(
                f"{self.name}: returned flux to undeclared pool(s): {undeclared}. "
                f"Declare them in contributed_pools() or stop writing to them."
            )

        undeclared_transport = sorted(set(result.transport) - self.transported_pairs())
        if undeclared_transport:
            raise KeyError(
                f"{self.name}: returned a transfer between undeclared pool "
                f"pair(s): {undeclared_transport}. Declare them in "
                f"transported_pairs(), in the direction the mass moves."
            )

        undeclared_signals = sorted(set(result.signals) - self.provided_signals())
        if undeclared_signals:
            raise KeyError(
                f"{self.name}: published undeclared signal(s): "
                f"{undeclared_signals}. Declare them in provided_signals()."
            )
        return result

    @abstractmethod
    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        """The organ's own equations.

        `inputs` and `signals` are read-only by construction.
        """

    # -- reporting ---------------------------------------------------------

    @abstractmethod
    def get_outputs(self) -> Mapping[str, float]:
        """Derived quantities other layers may read (fluxes, rates)."""

    @abstractmethod
    def validate(self) -> None:
        """Raise if the organ's parameters or state are self-inconsistent."""

    def serialize(self) -> dict:
        """A reproducible description of this organ's configuration."""
        return {
            "name": self.name,
            "class": type(self).__name__,
            "required_pools": sorted(self.required_pools()),
            "contributed_pools": sorted(self.contributed_pools()),
            "required_signals": sorted(self.required_signals()),
            "provided_signals": sorted(self.provided_signals()),
            "evidence": self.evidence().value,
            "capabilities": sorted(c.value for c in self.capabilities()),
            "transported_pairs": sorted(self.transported_pairs()),
            "conserved_quantities": sorted(q.name for q in self.conserved_quantities()),
            "implicit_signal_guess": dict(sorted(self.implicit_signal_guess().items())),
            "delayed_signals": {
                signal: {
                    "lag": delay.lag,
                    "initial": delay.initial,
                    "note": delay.note,
                }
                for signal, delay in sorted(self.delayed_signals().items())
            },
            "events": [
                {
                    "name": event.name,
                    "direction": event.direction,
                    "terminal": event.terminal,
                    "note": event.note,
                }
                for event in self.events()
            ],
            "signal_units": dict(sorted(self.signal_units().items())),
            "required_signal_units": dict(sorted(self.required_signal_units().items())),
            "signal_conversions": {
                signal: {
                    "from": conversion.from_unit,
                    "to": conversion.to_unit,
                    "factor": conversion.factor,
                    "offset": conversion.offset,
                    "note": conversion.note,
                }
                for signal, conversion in sorted(self.signal_conversions().items())
            },
            "parameters": (self._parameters.model_dump() if self._parameters else None),
            "initial_state": (
                self._initial_state.model_dump() if self._initial_state else None
            ),
        }
