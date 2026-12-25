"""Units are checked at module boundaries and never coerced."""

import pytest

from backend.digital_human.state.units import UnitMismatch, check_units


def test_unit_mismatch_raises():
    with pytest.raises(UnitMismatch) as excinfo:
        check_units("mg/dL", "mmol/L", "plasma glucose")

    message = str(excinfo.value)
    assert "plasma glucose" in message
    assert "mg/dL" in message
    assert "mmol/L" in message


def test_matching_units_pass():
    check_units("mg/dL", "mg/dL", "plasma glucose")


def test_mismatch_is_never_silently_converted():
    """mg/dL and mmol/L differ by a known factor; EVA still refuses.

    Silent conversion is how a unit bug becomes a plausible-looking number.
    The spec requires mismatches to raise, not to be reconciled.
    """
    with pytest.raises(UnitMismatch):
        check_units("mg/dL", "mmol/L", "glucose handed to the liver")
