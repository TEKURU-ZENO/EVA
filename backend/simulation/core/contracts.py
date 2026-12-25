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

from backend.digital_human.state.schema import OrganState, ParameterSet

__all__ = ["OrganDerivatives", "OrganSimulator"]


@dataclass(frozen=True)
class OrganDerivatives:
    """What one organ contributes at one instant.

    `derivatives` maps each of the organ's own state variables to its d/dt.
    `fluxes` maps a shared pool to this organ's signed contribution to it:
    positive adds to the pool, negative draws from it.
    """

    derivatives: Mapping[str, float]
    fluxes: Mapping[str, float] = field(default_factory=dict)
    signals: Mapping[str, float] = field(default_factory=dict)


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
            "parameters": (
                self._parameters.model_dump() if self._parameters else None
            ),
            "initial_state": (
                self._initial_state.model_dump() if self._initial_state else None
            ),
        }
