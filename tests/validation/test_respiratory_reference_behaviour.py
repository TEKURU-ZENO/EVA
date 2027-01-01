"""Does the composed reference reproduce the behaviour the library claims?

The acceptance test for WP-05's reference. The library ships target arterial
partial pressures for its own pulmonary_GE harness, sourced to Albanese's
thesis Table 2-12, and compares against them with a relative RMS error under
0.1. EVA composes the modules itself, so this asks whether EVA's composition
lands on the same behaviour.

Two things had to be got right before it did, and both are recorded in the
tests rather than in a comment, because each was a wrong answer first:

- The targets describe the library's *rig*, not a closed loop. The rig holds
  the mixed-venous point fixed; the closed loop produces it from tissue. Run
  against the loop, arterial P_CO2 comes out at 16 mmHg, and the comparison
  is measuring a different experiment rather than a disagreement.
- The targets are arterial and the library compares them against the
  pre-shunt capillary, because its harness had no arterial node -- its own
  SOURCES.md says so, and that "with a 1.7% shunt, arterial P_O2 would be a
  few mmHg lower". EVA's rig has the arterial sink, so it compares arterial
  with arterial.
"""

from __future__ import annotations

import numpy as np
import pytest

from backend.simulation.standards.respiratory_reference import (
    PASCAL_PER_MMHG,
    normal_blood_gas_targets,
    simulate_respiratory_reference,
)

#: The library's own threshold for this comparison, from its SOURCES.md.
NRMSE_THRESHOLD = 0.1


def _nrmse(measured: np.ndarray, target: float) -> float:
    return float(np.sqrt(np.mean((measured - target) ** 2)) / target)


@pytest.fixture(scope="module")
def rig() -> dict[str, np.ndarray]:
    return simulate_respiratory_reference(t_end=180.0, samples=1801, composition="rig")


@pytest.fixture(scope="module")
def loop() -> dict[str, np.ndarray]:
    return simulate_respiratory_reference(t_end=180.0, samples=1801, composition="loop")


def test_the_rig_integrates_over_the_validation_window(rig) -> None:
    assert rig["time"][0] == 0.0
    assert rig["time"][-1] == pytest.approx(180.0)


def test_every_reported_variable_stays_finite(rig) -> None:
    unstable = [name for name, series in rig.items() if not np.all(np.isfinite(series))]

    assert unstable == []


def test_arterial_oxygen_partial_pressure_matches_the_pinned_target(rig) -> None:
    targets = normal_blood_gas_targets()
    window = (rig["time"] >= targets["t"][0]) & (rig["time"] <= targets["t"][-1])
    measured = rig["gas_transport_simple_type.P_O2_out"][window] / PASCAL_PER_MMHG

    deviation = _nrmse(measured, float(np.mean(targets["P_O2_mmHg"])))

    assert deviation < NRMSE_THRESHOLD, f"arterial P_O2 nrmse {deviation:.4f}"


def test_arterial_carbon_dioxide_partial_pressure_matches_the_pinned_target(
    rig,
) -> None:
    targets = normal_blood_gas_targets()
    window = (rig["time"] >= targets["t"][0]) & (rig["time"] <= targets["t"][-1])
    measured = rig["gas_transport_simple_type.P_CO2_out"][window] / PASCAL_PER_MMHG

    deviation = _nrmse(measured, float(np.mean(targets["P_CO2_mmHg"])))

    assert deviation < NRMSE_THRESHOLD, f"arterial P_CO2 nrmse {deviation:.4f}"


def test_the_shunt_lowers_arterial_oxygen_below_capillary(rig) -> None:
    """The gradient the 1.7% shunt exists to produce.

    Without it the capillary value would be the arterial value and the
    comparison above would be against the wrong quantity.
    """
    window = rig["time"] >= 150.0
    capillary = np.mean(rig["pulmonary_GE_type.P_O2_p"][window]) / PASCAL_PER_MMHG
    arterial = (
        np.mean(rig["gas_transport_simple_type.P_O2_out"][window]) / PASCAL_PER_MMHG
    )

    assert capillary > arterial
    assert 5.0 < capillary - arterial < 15.0


def test_the_targets_are_read_from_the_pinned_csv(rig) -> None:
    """The comparison cannot drift from the library's own numbers."""
    targets = normal_blood_gas_targets()

    assert targets["P_O2_mmHg"][0] == 100.0
    assert targets["P_CO2_mmHg"][0] == 40.0
    assert len(targets["t"]) == 31


def test_the_closed_loop_is_hypocapnic_because_its_tissue_is_a_brain(loop) -> None:
    """A finding about the library, pinned so it is not rediscovered.

    tissue_GE_simple is parameterised for a brain compartment -- its own
    q_0 note says "Ursino2001AnIntegratedModel_divided_into_brain_compartments"
    -- and its metabolic rates are about 10.8 mL/min of oxygen against a
    whole body's 250. Ventilating that with a whole body's minute volume
    blows off carbon dioxide, so the closed loop settles far below 40 mmHg.
    This is a correct consequence of the pinned parameters, not a composition
    error, and it is why the rig rather than the loop carries the
    reproduction claim.
    """
    window = loop["time"] >= 150.0
    arterial = (
        np.mean(loop["gas_transport_simple_type.P_CO2_out"][window]) / PASCAL_PER_MMHG
    )

    assert arterial < 25.0
