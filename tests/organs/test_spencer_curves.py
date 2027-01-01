"""The Spencer dissociation curves, checked against an unrelated source.

This is the part of WP-05 that the work package singles out: oxygen and
carbon dioxide have to be related by concentration, partial pressure and
haemoglobin binding rather than mixed in one pool. The curves come from
Spencer (1979) by way of the pinned modules; the check comes from
Severinghaus (1979), which fits the same standard curve with a different
equation from different data.

Agreement between the two is evidence the transcription is right that does
not depend on the encoding it was transcribed from.
"""

from __future__ import annotations

import numpy as np
import pytest

from backend.organs.respiratory.spencer import (
    SPENCER_CONSTANTS,
    oxygen_saturation,
    partial_pressures,
    severinghaus_saturation,
)
from backend.simulation.standards.respiratory_reference import PASCAL_PER_MMHG

#: Standard conditions for both curves: 37 C, pH 7.40, PCO2 40 mmHg.
STANDARD_PCO2_PA = 40.0 * PASCAL_PER_MMHG


def test_the_constants_are_read_from_the_pinned_module() -> None:
    """Not restated here, so they cannot drift from the reference."""
    assert SPENCER_CONSTANTS["k_1"] == pytest.approx(1998.5)
    assert SPENCER_CONSTANTS["h_1"] == pytest.approx(0.3836)
    assert SPENCER_CONSTANTS["C_O2_sat"] == pytest.approx(0.20448, rel=1e-3)


def test_severinghaus_is_half_saturated_at_its_own_p50() -> None:
    """Where the published equation puts P50, not where a textbook does.

    Solving S = 0.5 gives P^3 + 150 P = 23400, so P50 = 26.86 mmHg. The
    textbook figure is 26.6, and the 0.26 mmHg difference is worth 0.005
    saturation -- inside the equation's own stated accuracy of +/-0.0055, so
    the two do not disagree. Asserted at the equation's value because that is
    what this function computes.
    """
    assert severinghaus_saturation(26.86) == pytest.approx(0.5, abs=5e-4)
    assert 0.49 < severinghaus_saturation(26.6) < 0.50


@pytest.mark.parametrize("p_o2_mmhg", [20.0, 30.0, 40.0, 60.0, 80.0, 100.0])
def test_spencer_agrees_with_severinghaus_across_the_curve(p_o2_mmhg: float) -> None:
    """The library's own offline check says within 0.03 saturation."""
    spencer = oxygen_saturation(p_o2_mmhg * PASCAL_PER_MMHG, STANDARD_PCO2_PA)
    standard = severinghaus_saturation(p_o2_mmhg)

    assert abs(spencer - standard) < 0.03


@pytest.mark.parametrize("p_o2_mmhg", [60.0, 80.0, 100.0, 120.0])
def test_the_two_curves_agree_closely_on_the_flat_part(p_o2_mmhg: float) -> None:
    """Above 50 mmHg the library records agreement below 0.007."""
    spencer = oxygen_saturation(p_o2_mmhg * PASCAL_PER_MMHG, STANDARD_PCO2_PA)
    standard = severinghaus_saturation(p_o2_mmhg)

    assert abs(spencer - standard) < 0.007


def test_saturation_rises_with_oxygen_tension() -> None:
    pressures = np.linspace(5.0, 150.0, 40) * PASCAL_PER_MMHG
    saturations = [oxygen_saturation(p, STANDARD_PCO2_PA) for p in pressures]

    assert np.all(np.diff(saturations) > 0.0)


def test_the_bohr_effect_has_the_published_direction() -> None:
    """More carbon dioxide unloads oxygen at the same tension."""
    tension = 40.0 * PASCAL_PER_MMHG

    low = oxygen_saturation(tension, 20.0 * PASCAL_PER_MMHG)
    high = oxygen_saturation(tension, 60.0 * PASCAL_PER_MMHG)

    assert high < low


def test_the_inversion_round_trips_against_the_forward_curve() -> None:
    """Contents in, pressures out, and back again."""
    content_o2, content_co2 = 0.19, 0.49

    p_o2, p_co2 = partial_pressures(content_o2, content_co2)
    recovered = oxygen_saturation(p_o2, p_co2) * SPENCER_CONSTANTS["C_O2_sat"]

    assert recovered == pytest.approx(content_o2, rel=1e-6)


def test_the_inversion_matches_the_reference_at_its_own_resting_point() -> None:
    """The arterial point the rig settles at, from the reference run."""
    p_o2, _ = partial_pressures(0.20321, 0.32183)

    assert p_o2 / PASCAL_PER_MMHG == pytest.approx(141.9, rel=0.02)


def test_content_above_saturation_does_not_make_the_pressure_infinite() -> None:
    """The cap is a numerical device, and it has to hold."""
    p_o2, _ = partial_pressures(SPENCER_CONSTANTS["C_O2_sat"] * 1.05, 0.48)

    assert np.isfinite(p_o2)
    assert p_o2 > 0.0
