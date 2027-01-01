"""Events whose trigger or effect depends on a derived quantity.

Contract V2's events see pools and the module's own state. That covers a
crossing a module can read off the state vector, which is what the draining
tank in `test_events.py` needs. It does not cover the crossing the
cardiovascular reference actually declares.

`MODEL2202160001` has ten events. Four of them read a *derived* quantity:
the pulmonary venous pressure crossing the left ventricular pressure, the
systemic venous pressure crossing the right ventricular pressure, and the
two that record a peak flow at the start of systole. Pressure is not state
in that model -- it is `G * (V - w)`, an assignment rule owned by the
compartment -- so a module that had to find such a crossing from pools alone
would have to recompute another module's equation. One equation in two
places is exactly what the organ decomposition exists to prevent.

Two of its event effects read one too: the left ventricle records the
systemic arterial pressure at the moment the aortic valve shuts, and that
pressure belongs to the arteries.

So an event sees signals, on the same terms as `step`: the ones the module
declared it requires, plus the ones it publishes itself. Not the whole
published set -- an event is not a way around the interface, and that rule
is the only reason the interface is worth reading.
"""

import numpy as np
import pytest

from backend.digital_human.state.schema import OrganState, Pool
from backend.simulation.core.capability import Capability
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.core.events import EventEffect, StateEvent
from backend.simulation.coupling.blood import BloodCompartment
from backend.simulation.coupling.engine import CouplingEngine

THRESHOLD = 50.0
DRAIN = 0.02


class Gauge(OrganSimulator):
    """Publishes a derived reading of the tank, which it does not own."""

    name = "gauge"

    def required_pools(self) -> frozenset[str]:
        return frozenset({"plasma_glucose"})

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def provided_signals(self) -> frozenset[str]:
        return frozenset({"reading"})

    def signal_units(self):
        return {"reading": "mL"}

    def initial_state(self) -> OrganState:
        return OrganState(variables={}, units={})

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        # Twice the pool, so a test can tell the signal from the pool.
        return OrganDerivatives(
            derivatives={}, signals={"reading": 2.0 * inputs["plasma_glucose"]}
        )

    def get_outputs(self):
        return {}

    def validate(self) -> None:
        return None


class Tank(OrganSimulator):
    """Drains the pool; refills when the *gauge* says it is half empty."""

    name = "tank"

    def capabilities(self) -> frozenset[Capability]:
        return frozenset({Capability.STATE_EVENTS})

    def required_pools(self) -> frozenset[str]:
        return frozenset({"plasma_glucose"})

    def contributed_pools(self) -> frozenset[str]:
        return frozenset({"plasma_glucose"})

    def required_signals(self) -> frozenset[str]:
        return frozenset({"reading"})

    def required_signal_units(self):
        return {"reading": "mL"}

    def events(self) -> tuple[StateEvent, ...]:
        return (
            StateEvent(
                name="refill",
                trigger=lambda t, pools, state, signals: (
                    signals["reading"] - 2.0 * THRESHOLD
                ),
                direction=-1.0,
                terminal=True,
                note="the gauge, not the pool, decides when to refill",
            ),
        )

    def apply_event(self, name, t, pools, state, signals) -> EventEffect:
        # Half the signal, which is the pool: a round trip through a value
        # this module could not have computed for itself.
        return EventEffect(pools={"plasma_glucose": signals["reading"]})

    def initial_state(self) -> OrganState:
        return OrganState(variables={}, units={})

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        return OrganDerivatives(
            derivatives={},
            fluxes={"plasma_glucose": -DRAIN * inputs["plasma_glucose"]},
        )

    def get_outputs(self):
        return {}

    def validate(self) -> None:
        return None


class Eavesdropper(Tank):
    """Reads a signal at its event that it never declared requiring."""

    name = "eavesdropper"

    def required_signals(self) -> frozenset[str]:
        return frozenset()

    def required_signal_units(self):
        return {}

    def events(self) -> tuple[StateEvent, ...]:
        return (
            StateEvent(
                name="refill",
                trigger=lambda t, pools, state, signals: (
                    pools["plasma_glucose"] - THRESHOLD
                ),
                direction=-1.0,
                terminal=True,
                note="triggered on the pool, but the effect peeks at a signal",
            ),
        )

    def apply_event(self, name, t, pools, state, signals) -> EventEffect:
        return EventEffect(pools={"plasma_glucose": signals["reading"]})


def _engine(tank: OrganSimulator) -> CouplingEngine:
    return CouplingEngine(
        modules={"gauge": Gauge(), tank.name: tank},
        blood=BloodCompartment(
            pools={
                "plasma_glucose": Pool(name="plasma_glucose", value=100.0, unit="mL")
            }
        ),
    )


def test_an_event_trigger_sees_the_signals_the_module_requires() -> None:
    """The crossing is found where the *signal* crosses, not the pool.

    The gauge reads twice the pool and the trigger looks for 2 * THRESHOLD,
    so the refill lands at the same place the pool-triggered version would.
    What the test pins is that the trigger was handed a signal at all: with
    `signals["reading"]` absent it raises instead of firing.
    """
    engine = _engine(Tank())
    expected = float(np.log(100.0 / THRESHOLD) / DRAIN)

    result = engine.run(
        t_span=(0.0, expected * 1.5),
        t_eval=np.linspace(0.0, expected * 1.5, 61),
        rtol=1e-10,
        atol=1e-12,
    )

    fired = [when for label, when in result.events if label == "tank.refill"]
    assert fired, f"the signal-triggered refill never fired: {result.events}"
    assert fired[0] == pytest.approx(expected, rel=1e-6)


def test_an_event_effect_sees_the_signals_the_module_requires() -> None:
    """The refill value comes from the signal, so it is twice the threshold."""
    engine = _engine(Tank())
    expected = float(np.log(100.0 / THRESHOLD) / DRAIN)

    result = engine.run(
        t_span=(0.0, expected * 1.5),
        t_eval=np.array([expected * 1.000001]),
        rtol=1e-10,
        atol=1e-12,
    )

    index = result.names.index("plasma_glucose")
    # The gauge read 2 * 50 at the crossing, and the effect set the pool to
    # that: the tank jumped *up* to 100, which it could not have computed
    # from its own state.
    assert result.y[index, 0] == pytest.approx(100.0, rel=1e-4)


def test_an_event_cannot_read_a_signal_the_module_never_declared() -> None:
    """Same rule as `step`: undeclared means unavailable, not available anyway.

    Handing every event the whole published set would make `required_signals`
    advisory, and a module's declared interface is the only reason reading it
    tells you anything.
    """
    engine = _engine(Eavesdropper())

    with pytest.raises(KeyError, match="reading"):
        engine.run(
            t_span=(0.0, 100.0),
            t_eval=np.linspace(0.0, 100.0, 11),
            rtol=1e-10,
            atol=1e-12,
        )


class Doubler(OrganSimulator):
    """Refills to exactly twice the level it crossed at.

    The effect is *relative* to the state at the crossing, which is the only
    way to tell whether the engine handed the event the state at the event.
    An absolute effect -- the draining tank's `level := FULL` -- lands in the
    same place whatever state it was shown, so no test built on one can see
    the difference.
    """

    name = "doubler"

    def capabilities(self) -> frozenset[Capability]:
        return frozenset({Capability.STATE_EVENTS})

    def required_pools(self) -> frozenset[str]:
        return frozenset()

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def events(self) -> tuple[StateEvent, ...]:
        return (
            StateEvent(
                name="double",
                trigger=lambda t, pools, state, signals: (
                    state.variables["level"] - THRESHOLD
                ),
                direction=-1.0,
                terminal=True,
                note="doubles the level at the moment it falls past the mark",
            ),
        )

    def apply_event(self, name, t, pools, state, signals) -> EventEffect:
        return EventEffect(state={"level": 2.0 * state.variables["level"]})

    def initial_state(self) -> OrganState:
        return OrganState(variables={"level": 100.0}, units={"level": "mL"})

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        return OrganDerivatives(
            derivatives={"level": -DRAIN * state.variables["level"]}
        )

    def get_outputs(self):
        return {}

    def validate(self) -> None:
        return None


def test_an_event_effect_sees_the_state_at_the_crossing() -> None:
    """Not the state at the last output point before it.

    `solve_ivp` stops at a terminal event but returns only the `t_eval`
    points it reached, so the last column of the segment is the last
    *requested* sample, which is earlier than the crossing by however coarse
    the sampling is. Handing that to `apply_event` -- and resuming from it --
    rewinds the state while advancing the clock. The sampling here is
    deliberately coarse, so a wrong answer is wrong by a wide margin.
    """
    engine = CouplingEngine(
        modules={"doubler": Doubler()},
        blood=BloodCompartment(
            pools={"plasma_glucose": Pool(name="plasma_glucose", value=0.0, unit="mL")}
        ),
    )
    crossing = float(np.log(100.0 / THRESHOLD) / DRAIN)

    result = engine.run(
        t_span=(0.0, crossing * 1.2),
        # Four points over the whole run: the nearest sample before the
        # crossing is far from it.
        t_eval=np.array([0.0, crossing * 0.5, crossing * 1.1, crossing * 1.2]),
        rtol=1e-11,
        atol=1e-13,
    )

    index = result.names.index("doubler.level")
    # Doubled from THRESHOLD at the crossing, then drained for the remaining
    # 0.1 * crossing.
    expected = 2.0 * THRESHOLD * float(np.exp(-DRAIN * 0.1 * crossing))
    assert result.y[index, result.time.tolist().index(crossing * 1.1)] == pytest.approx(
        expected, rel=1e-6
    )
