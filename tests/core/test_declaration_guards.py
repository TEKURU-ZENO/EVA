"""The refusals in contract V2's declaration types.

Every V2 declaration carries a guard: a conserved quantity that names nothing,
a conversion with no reason, an event with an impossible direction. Each guard
is either reachable or dead code, and the only way to know which is to reach
it. These tests do that, one line each, and they are the reason the guards can
be trusted to be doing the work their messages claim.
"""

import pytest

from backend.digital_human.state.quantities import Quantity, UnitConversion
from backend.digital_human.state.schema import OrganState
from backend.simulation.core.conservation import ConservedQuantity
from backend.simulation.core.contracts import OrganSimulator
from backend.simulation.core.delay import Delay, SignalHistory
from backend.simulation.core.events import StateEvent

# -- conserved quantities -------------------------------------------------


def test_a_conserved_quantity_needs_a_name():
    with pytest.raises(ValueError, match="name"):
        ConservedQuantity(name="", pools=frozenset({"a"}))


def test_a_rate_cannot_be_both_production_and_disposal():
    with pytest.raises(ValueError, match="both"):
        ConservedQuantity(
            name="sugar", produces=frozenset({"flow"}), disposes=frozenset({"flow"})
        )


def test_a_quantity_that_names_nothing_says_nothing():
    with pytest.raises(ValueError, match="says nothing"):
        ConservedQuantity(name="sugar")


# -- unit conversions -------------------------------------------------------


def test_a_conversion_needs_both_units_named():
    with pytest.raises(ValueError, match="both units"):
        UnitConversion(from_unit="", to_unit="mmol/L", factor=1.0, note="why")


def test_a_conversion_to_the_same_unit_converts_nothing():
    with pytest.raises(ValueError, match="itself"):
        UnitConversion(from_unit="mg/dL", to_unit="mg/dL", factor=1.0, note="why")


def test_a_conversion_with_factor_zero_discards_the_value():
    with pytest.raises(ValueError, match="discards"):
        UnitConversion(from_unit="mg/dL", to_unit="mmol/L", factor=0.0, note="why")


def test_a_quantity_needs_a_unit():
    with pytest.raises(ValueError, match="no unit"):
        Quantity(value=1.0, unit="")


# -- events ------------------------------------------------------------------


def test_an_event_direction_must_be_one_of_three_values():
    with pytest.raises(ValueError, match="direction"):
        StateEvent(name="x", trigger=lambda t, p, s: 0.0, note="why", direction=2.0)


def test_a_terminal_event_that_says_nothing_about_its_effect_refuses_to_run():
    """The default `apply_event` is a refusal, not a silent no-op.

    A terminal event whose module forgot to implement it would otherwise
    stop the integration, change nothing, and restart from the same state --
    an infinite loop that looks like a hang.
    """

    class Forgetful(OrganSimulator):
        name = "forgetful"

        def required_pools(self):
            return frozenset()

        def contributed_pools(self):
            return frozenset()

        def initial_state(self):
            return OrganState(variables={}, units={})

        def _compute(self, t, inputs, state, signals):
            raise AssertionError("not reached")

        def get_outputs(self):
            return {}

        def validate(self):
            return None

    with pytest.raises(NotImplementedError, match="apply_event"):
        Forgetful().apply_event(
            "whatever", 0.0, {}, OrganState(variables={}, units={}), {}
        )


# -- delays --------------------------------------------------------------------


def test_history_holds_its_last_value_rather_than_extrapolating():
    """Past everything known, holding is at least a value that happened."""
    history = SignalHistory()
    history.record(0.0, 1.0)
    history.record(1.0, 2.0)

    assert history.at(5.0, initial=-99.0) == 2.0


def test_history_returns_a_recorded_value_exactly():
    history = SignalHistory()
    history.record(0.0, 1.0)
    history.record(1.0, 2.0)
    history.record(2.0, 3.0)

    assert history.at(1.0, initial=-99.0) == 2.0


def test_history_interpolates_between_two_records():
    history = SignalHistory()
    history.record(0.0, 0.0)
    history.record(2.0, 4.0)

    assert history.at(1.5, initial=-99.0) == pytest.approx(3.0)


def test_a_retried_step_overwrites_the_future_it_replaces():
    """The assumption the delay rests on, written as a test.

    An adaptive solver evaluates ahead of the point it accepts and then
    discards those evaluations. Keeping them would interpolate the delayed
    signal along a path the solution never took.
    """
    history = SignalHistory()
    history.record(0.0, 0.0)
    history.record(3.0, 30.0)  # a speculative step the solver will reject
    history.record(1.0, 10.0)  # the accepted step, earlier

    assert history.times == [0.0, 1.0]
    assert history.values == [0.0, 10.0]


def test_a_delay_declares_its_own_lag_and_reason():
    delay = Delay(lag=5.0, initial=1.0, note="a real lag")

    assert delay.lag == 5.0
    assert delay.initial == 1.0
