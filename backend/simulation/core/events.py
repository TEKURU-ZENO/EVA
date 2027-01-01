"""Events a module declares as a function of state.

`breakpoints()` covers the discontinuity a module can predict: a meal at
t=30, an infusion that ends at t=1. It cannot cover a crossing whose time the
solution itself decides -- glucose passing the renal threshold, a stomach
emptying, a dose taken because a level fell. A module that simply returns a
discontinuous right-hand side at such a point hands the solver a function it
is entitled to step over while reporting success, which is the same failure
breakpoints exist to prevent.

A `StateEvent` is the crossing, written as a function whose zero is the
event. The engine finds it with the solver's own root-finding, stops there if
the event is terminal, asks the module what the crossing does, and restarts.
An `EventEffect` is that answer, and it is held to the same interface as
everything else a module returns: its own state variables, and only pools it
declared.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass, field

from backend.digital_human.state.schema import OrganState

__all__ = ["EventEffect", "StateEvent"]

#: `(t, pools, state, signals) -> value`. The event is where this crosses zero.
#:
#: `signals` holds the signals this module declared it requires, plus the ones
#: it publishes itself, evaluated at the probed instant. It is there because
#: the cardiovascular reference's crossings are between *pressures*, and a
#: pressure in that model is an assignment rule owned by a compartment, not a
#: state variable. A trigger restricted to pools would have to recompute
#: another module's equation to find its own event.
EventTrigger = Callable[
    [float, Mapping[str, float], OrganState, Mapping[str, float]], float
]


@dataclass(frozen=True)
class StateEvent:
    """A crossing the engine should find, and what kind it is.

    `direction` follows `solve_ivp`: +1 counts only rising crossings, -1 only
    falling, 0 either. `terminal` says whether the crossing changes the state
    discontinuously -- a terminal event stops the integration, the module's
    `apply_event` supplies the new values, and integration restarts from
    there. A non-terminal event is observed and recorded, and the solution
    runs on undisturbed.

    `note` is required. An event with no stated purpose is a root-find
    nobody can justify the cost of.
    """

    name: str
    trigger: EventTrigger
    note: str
    direction: float = 0.0
    terminal: bool = False
    #: The identifier of the published event this reproduces, where it
    #: reproduces one. Declared rather than inferred: a reference's events
    #: are often named by position and two of the cardiovascular reference's
    #: share a trigger exactly, so matching them by trigger shape would be
    #: guesswork, and an event silently dropped from a partition changes a
    #: trajectory without failing anything that names it. Empty for an event
    #: EVA defines itself.
    reproduces: str = ""

    def __post_init__(self) -> None:
        if not self.name:
            raise ValueError("an event needs a name, so a report can say which fired")
        if not self.note.strip():
            raise ValueError(
                f"event {self.name!r} has no note. Say what the crossing means; "
                f"an unexplained event is a cost with no stated benefit."
            )
        if self.direction not in (-1.0, 0.0, 1.0):
            raise ValueError(
                f"event {self.name!r}: direction must be -1, 0 or +1, "
                f"got {self.direction}"
            )
        if self.terminal and self.direction == 0.0:
            raise ValueError(
                f"event {self.name!r} is terminal and declares no direction. "
                f"A terminal event is disarmed when it fires and re-arms when "
                f"its trigger has become false again, and the direction is "
                f"what says which side of zero false is. Without it an event "
                f"whose effect does not clear its own trigger re-fires at the "
                f"same instant for ever."
            )


@dataclass(frozen=True)
class EventEffect:
    """The discrete change a terminal event makes.

    `state` names this module's own variables; `pools` names shared pools.
    Both are absolute values, not increments, because an event is a jump to
    a known condition rather than another contribution to a sum. The engine
    rejects a variable the module does not own and a pool it never declared:
    an event is not a way around the interface.
    """

    state: Mapping[str, float] = field(default_factory=dict)
    pools: Mapping[str, float] = field(default_factory=dict)
