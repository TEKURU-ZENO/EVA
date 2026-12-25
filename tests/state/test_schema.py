"""Typed state, and the provenance rule every parameter must satisfy."""

import pytest
from pydantic import ValidationError

from backend.digital_human.state.schema import (
    DigitalHumanState,
    OrganState,
    ParameterSet,
    Pool,
)


def _cited(**values: float) -> ParameterSet:
    return ParameterSet(
        values=values,
        units=dict.fromkeys(values, "mg/kg/min"),
        citation="Dalla Man 2007, Table 1",
    )


def test_unknown_parameter_key_rejected():
    """A mistyped field must fail loudly, not fall back to a default.

    Review Focus 3: pydantic ignores unknown keys unless told otherwise, and
    one silently-ignored typo would invalidate every downstream result while
    the suite stayed green.
    """
    with pytest.raises(ValidationError):
        ParameterSet(
            values={"k_abs": 0.1},
            units={"k_abs": "1/min"},
            citation="Dalla Man 2007",
            citaton="typo",  # noqa: F821 - deliberate misspelling
        )

    with pytest.raises(ValidationError):
        OrganState(variables={"Q_gut": 0.0}, units={"Q_gut": "mg/kg"}, extras={})


def test_parameter_without_citation_or_unsourced_marker_rejected():
    with pytest.raises(ValidationError) as excinfo:
        ParameterSet(values={"e_max": 0.3}, units={"e_max": "1"})

    assert "e_max" in str(excinfo.value)


def test_parameter_marked_unsourced_is_accepted():
    """An honest 'we made this up' is allowed; an unattributed number is not."""
    params = ParameterSet(
        values={"e_max": 0.3},
        units={"e_max": "1"},
        unsourced=["e_max"],
    )
    assert params.is_unsourced("e_max")


def test_parameter_units_must_cover_every_value():
    with pytest.raises(ValidationError):
        ParameterSet(values={"k_abs": 0.1, "k_max": 0.05}, units={"k_abs": "1/min"},
                     citation="Dalla Man 2007")


def test_state_round_trips():
    state = DigitalHumanState(
        time_min=0.0,
        organs={
            "liver": OrganState(
                variables={"I_1": 25.0, "I_d": 25.0},
                units={"I_1": "pmol/L", "I_d": "pmol/L"},
            )
        },
        pools={
            "plasma_glucose": Pool(
                name="plasma_glucose", value=94.6809, unit="mg/dL"
            )
        },
        provenance={"plasma_glucose": "BIOMD0000000379 initial assignment"},
    )

    restored = DigitalHumanState.model_validate_json(state.model_dump_json())

    assert restored == state


def test_pool_carries_its_unit():
    pool = Pool(name="plasma_insulin", value=25.0, unit="pmol/L")
    assert pool.unit == "pmol/L"
