"""When a terminal event may fire again.

Contract V2's events had no answer to this, and the cardiovascular reference
asks it on every beat. Six of its ten events are *recorders*: they capture a
flow at the instant a valve opens or systole begins and change nothing that
their own trigger reads. A root-finder that restarts exactly at the crossing
sees the trigger still at zero, finds the same root again, and does so for
ever -- which is what the partitioned reference did on its first run, hitting
the firing cap at t=0.09 s.

SBML answers it with re-arming: a trigger that has fired does not fire again
until it has become false. EVA answers it the same way, and the direction is
what makes "false" definable, so a terminal event must declare one.

Two things follow, and both are tested here: an event whose effect does not
clear its own trigger fires once and then lies dormant, and an event whose
effect does clear it fires once per crossing, however coarse the sampling.
Coincident crossings are also tested: two events on the same instant are both
applied, because applying only the earlier one leaves the other on the wrong
side of its own trigger and it is never seen again.
"""

import numpy as np
import pytest

from backend.digital_human.state.schema import OrganState, Pool
from backend.simulation.core.capability import Capability
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.core.events import EventEffect, StateEvent
from backend.simulation.coupling.blood import BloodCompartment
from backend.simulation.coupling.engine import CouplingEngine

DRAIN = 0.02
THRESHOLD = 50.0
START = 100.0


class Recorder(OrganSimulator):
    """Records the level when it falls past the mark, and changes nothing else.

    The shape of all six of the reference's recorder events: the effect
    writes a variable that the trigger does not read, so the trigger is still
    at zero when the integration resumes.
    """

    name = "recorder"

    def capabilities(self) -> frozenset[Capability]:
        return frozenset({Capability.STATE_EVENTS})

    def required_pools(self) -> frozenset[str]:
        return frozenset()

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def events(self) -> tuple[StateEvent, ...]:
        return (
            StateEvent(
                name="mark",
                trigger=lambda t, pools, state, signals: (
                    state.variables["level"] - THRESHOLD
                ),
                direction=-1.0,
                terminal=True,
                note="records the level at the crossing and nothing else",
            ),
        )

    def apply_event(self, name, t, pools, state, signals) -> EventEffect:
        return EventEffect(state={"recorded": state.variables["level"]})

    def initial_state(self) -> OrganState:
        return OrganState(
            variables={"level": START, "recorded": 0.0},
            units={"level": "mL", "recorded": "mL"},
        )

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        return OrganDerivatives(
            derivatives={
                "level": -DRAIN * state.variables["level"],
                "recorded": 0.0,
            }
        )

    def get_outputs(self):
        return {}

    def validate(self) -> None:
        return None


class Sawtooth(Recorder):
    """Refills on the crossing, so the trigger clears and re-arms each time."""

    name = "sawtooth"

    def apply_event(self, name, t, pools, state, signals) -> EventEffect:
        return EventEffect(state={"level": START, "recorded": t})


def _engine(module: OrganSimulator) -> CouplingEngine:
    return CouplingEngine(
        modules={module.name: module},
        blood=BloodCompartment(
            pools={"plasma_glucose": Pool(name="plasma_glucose", value=0.0, unit="mL")}
        ),
    )


def test_a_recorder_event_fires_once_and_then_lies_dormant() -> None:
    """Its effect never clears its trigger, so it never fires again.

    Before re-arming this hit the firing cap and raised. Firing once is the
    answer the reference needs: the recorder captured the crossing, and there
    is not another crossing to capture.
    """
    engine = _engine(Recorder())
    crossing = float(np.log(START / THRESHOLD) / DRAIN)

    result = engine.run(
        t_span=(0.0, crossing * 3.0),
        t_eval=np.linspace(0.0, crossing * 3.0, 61),
        rtol=1e-10,
        atol=1e-12,
    )

    fired = [when for label, when in result.events if label == "recorder.mark"]
    assert len(fired) == 1, f"fired {len(fired)} times: {fired}"
    assert fired[0] == pytest.approx(crossing, rel=1e-6)
    assert result["recorder.recorded"][-1] == pytest.approx(THRESHOLD, rel=1e-6)


def test_an_event_that_clears_its_trigger_fires_once_per_crossing() -> None:
    """Re-arming must not suppress a genuine second crossing.

    The refill takes the level back above the mark, so the trigger becomes
    false and the event re-arms. Three periods, three firings.
    """
    engine = _engine(Sawtooth())
    period = float(np.log(START / THRESHOLD) / DRAIN)

    result = engine.run(
        t_span=(0.0, period * 3.5),
        t_eval=np.linspace(0.0, period * 3.5, 71),
        rtol=1e-10,
        atol=1e-12,
    )

    fired = [when for label, when in result.events if label == "sawtooth.mark"]
    assert len(fired) == 3, f"expected three crossings, got {fired}"
    assert fired == pytest.approx([period, 2 * period, 3 * period], rel=1e-5)


class Twin(Recorder):
    """Fires on the same crossing as `Recorder`, from another module."""

    name = "twin"


def test_two_events_on_the_same_instant_are_both_applied() -> None:
    """Applying only the earlier one loses the other for good.

    Both ventricles of the reference record a peak flow on `Systole == 1`,
    the same instant from two modules. If the engine applies one and resumes,
    the other's trigger is already on the far side of zero, no sign change
    remains, and it never fires -- so the second recorder would hold its
    initial value for the whole run.
    """
    engine = CouplingEngine(
        modules={"recorder": Recorder(), "twin": Twin()},
        blood=BloodCompartment(
            pools={"plasma_glucose": Pool(name="plasma_glucose", value=0.0, unit="mL")}
        ),
    )
    crossing = float(np.log(START / THRESHOLD) / DRAIN)

    result = engine.run(
        t_span=(0.0, crossing * 2.0),
        t_eval=np.linspace(0.0, crossing * 2.0, 41),
        rtol=1e-10,
        atol=1e-12,
    )

    assert result["recorder.recorded"][-1] == pytest.approx(THRESHOLD, rel=1e-6)
    assert result["twin.recorded"][-1] == pytest.approx(THRESHOLD, rel=1e-6)


def test_a_terminal_event_must_say_which_way_it_crosses() -> None:
    """Without a direction there is no definition of having become false.

    A non-terminal event may leave it at zero: nothing is re-armed, because
    nothing stopped.
    """
    with pytest.raises(ValueError, match="direction"):
        StateEvent(
            name="ambiguous",
            trigger=lambda t, pools, state, signals: 0.0,
            note="terminal, but does not say which way",
            terminal=True,
        )

    StateEvent(
        name="observed",
        trigger=lambda t, pools, state, signals: 0.0,
        note="non-terminal, so re-arming does not arise",
        terminal=False,
    )
