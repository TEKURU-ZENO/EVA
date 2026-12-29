"""A signal read as it stood some time ago, and the history that makes it so.

Two reasons a module wants this. The first is physiological: an effect that
appears minutes after its cause is a lag, and turning it into another
first-order compartment is a modelling decision rather than a transcription --
the reference model makes exactly that choice for the liver's insulin delay,
`I_d`, and a module that wants a true lag has nowhere else to put it.

The second is structural. Two modules that each need the other's *current*
value cannot both evaluate first, and the engine refuses them. If one of them
needs the other's value as it *was*, there is no such conflict: the value
already exists, so the loop closes over time and the ordering is free.

## What this costs, stated plainly

The history is built from the right-hand side's own evaluations, which an
adaptive solver makes at times it later discards. `SignalHistory.record`
therefore drops anything at or after each new time, so a retried step
overwrites the speculative future it replaces. That is correct for a forward
integrator and is an assumption, not a proof.

The delayed value is linearly interpolated between recorded evaluations, so it
carries an error first order in the solver's step. The engine caps the step at
the shortest declared lag, which guarantees the history has points inside the
delay window at all; a module needing better than that declares a tighter
`max_step`. None of this makes EVA a delay-differential solver, and a result
that depends finely on a lag should be checked against one.
"""

from __future__ import annotations

from bisect import bisect_left
from dataclasses import dataclass, field

__all__ = ["Delay", "SignalHistory"]


@dataclass(frozen=True)
class Delay:
    """How far back a consumer reads a signal, and what it saw before the run.

    `initial` is the value for every time before the start, which the run
    knows nothing about. It is required rather than defaulted to zero: zero
    is a claim about the past, and a wrong one for most physiological
    signals.
    """

    lag: float
    initial: float
    note: str

    def __post_init__(self) -> None:
        if not self.lag > 0.0:
            raise ValueError(
                f"a delay's lag must be positive, got {self.lag}. A zero lag "
                f"is the undelayed signal; ask for that instead."
            )
        if not self.note.strip():
            raise ValueError(
                "a delay has no note. Say what the lag represents: a lag "
                "chosen for numerical convenience is a modelling claim in "
                "disguise."
            )


@dataclass
class SignalHistory:
    """What one signal was, at the times the right-hand side was evaluated."""

    times: list[float] = field(default_factory=list)
    values: list[float] = field(default_factory=list)

    def record(self, t: float, value: float) -> None:
        """Note the signal's value at `t`, discarding anything at or after it.

        The discard is what makes this usable under an adaptive solver: a
        rejected step leaves behind evaluations at times the accepted
        solution never passes through, and keeping them would interpolate
        the delayed value through a path that was abandoned.
        """
        cut = bisect_left(self.times, t)
        if cut < len(self.times):
            del self.times[cut:]
            del self.values[cut:]
        self.times.append(t)
        self.values.append(value)

    def at(self, t: float, initial: float) -> float:
        """The signal at `t`, interpolated, or `initial` before the record.

        Beyond the last recorded time the last value is held rather than
        extrapolated: extrapolating a delayed signal past everything that is
        known invents data, and holding is at least a value that happened.
        """
        if not self.times or t <= self.times[0]:
            return initial
        if t >= self.times[-1]:
            return self.values[-1]
        index = bisect_left(self.times, t)
        if self.times[index] == t:
            return self.values[index]
        left_t, right_t = self.times[index - 1], self.times[index]
        left_v, right_v = self.values[index - 1], self.values[index]
        span = right_t - left_t
        if span <= 0.0:
            return right_v
        return left_v + (right_v - left_v) * (t - left_t) / span

    def clear(self) -> None:
        self.times.clear()
        self.values.clear()
