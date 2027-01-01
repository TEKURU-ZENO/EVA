"""Is the reproduced model a body?

`test_cardiovascular_equivalence.py` answers a different question: does EVA's
partition compute what the published file computes. It would pass just as
well if the published file described a heart beating twice a second at a mean
pressure of 400 mmHg. Reproduction fidelity and physiological validity are
independent claims, and only the first is settled by agreeing with a file.

So this module checks the assembled system against resting human
haemodynamics. The bounds are textbook consensus ranges for a healthy adult
at rest -- Boron & Boulpaep, *Medical Physiology*, and Guyton & Hall,
*Textbook of Medical Physiology* -- not measurements from a cohort, and they
are deliberately wide. A failure here means something is wrong by an
unmistakable margin: a unit error, a sign, a pressure in the wrong
circulation. Passing is a plausibility gate, not a validation against data,
and nothing in EVA should cite it as one.

The checks are also a regression net the equivalence test cannot be: they
read the quantities a clinician would, so a change that kept every equation
faithful while breaking the coupling -- a transport wired to the wrong pool,
a pressure published in the wrong units -- shows up here as a heart rate of
zero rather than as a diffuse disagreement in forty variables.
"""

from __future__ import annotations

import numpy as np
import pytest

from backend.organs.cardiovascular.system import cardiovascular_system

#: Eight cardiac cycles: long enough that every event has fired several
#: times and the systolic and diastolic extremes are both sampled.
T_END = 6.0
SAMPLES = 1201


@pytest.fixture(scope="module")
def resting() -> dict[str, np.ndarray]:
    engine = cardiovascular_system()
    times = np.linspace(0.0, T_END, SAMPLES)
    trajectory = engine.run(t_span=(0.0, T_END), t_eval=times, rtol=1e-9, atol=1e-12)
    observed = dict(engine.observables(trajectory))
    for name in (
        "left_ventricular_volume",
        "right_ventricular_volume",
        "cardiac_cycle_length",
        "left_ventricle.SV",
    ):
        observed[name] = trajectory[name]
    return observed


#: `name -> (low, high, unit)`. One table rather than one assertion each, so
#: the whole physiological claim is readable in one place and a reviewer can
#: check the bounds against a textbook without reading test bodies.
RESTING_RANGES: dict[str, tuple[float, float, str]] = {
    "heart_rate": (60.0, 100.0, "beats/min"),
    "mean_arterial_pressure": (70.0, 105.0, "mmHg"),
    "cardiac_output": (4.0, 8.0, "L/min"),
    "left_ejection_fraction": (50.0, 70.0, "%"),
    "right_atrial_pressure": (0.0, 8.0, "mmHg"),
    "total_blood_volume": (4000.0, 6000.0, "mL"),
    "plasma_sodium_concentration": (135.0, 145.0, "mmol/L"),
    "haematocrit": (37.0, 50.0, "%"),
    # 90-140 mL/min per 1.73 m^2, expressed here in L/min as the model does.
    "glomerular_filtration_rate": (0.08, 0.14, "L/min"),
    "renal_blood_flow": (0.8, 1.4, "L/min"),
    "filtration_fraction": (0.12, 0.25, "fraction"),
}


@pytest.mark.parametrize(
    ("quantity", "bounds"), RESTING_RANGES.items(), ids=list(RESTING_RANGES)
)
def test_a_resting_quantity_lies_in_its_physiological_range(
    resting, quantity, bounds
) -> None:
    low, high, unit = bounds
    values = resting[quantity]

    assert np.all(np.isfinite(values)), f"{quantity} is not finite"
    assert low <= float(np.min(values)), (
        f"{quantity} falls to {np.min(values):.4g} {unit}, below {low} {unit}"
    )
    assert float(np.max(values)) <= high, (
        f"{quantity} reaches {np.max(values):.4g} {unit}, above {high} {unit}"
    )


def test_the_arterial_pressure_waveform_has_a_plausible_pulse(resting) -> None:
    """Systolic, diastolic and the gap between them.

    A mean pressure in range says nothing about whether the heart is
    pulsatile: a model with a stuck aortic valve would hold a steady 90 and
    pass the table above. Pulse pressure is the quantity that fails if the
    ventricle has stopped ejecting in beats.
    """
    pressure = resting["systemic_arterial_pressure"]
    systolic, diastolic = float(np.max(pressure)), float(np.min(pressure))

    assert 100.0 <= systolic <= 140.0, f"systolic {systolic:.1f} mmHg"
    assert 60.0 <= diastolic <= 90.0, f"diastolic {diastolic:.1f} mmHg"
    assert 30.0 <= systolic - diastolic <= 55.0, (
        f"pulse pressure {systolic - diastolic:.1f} mmHg"
    )


def test_the_pulmonary_circulation_runs_at_a_fraction_of_the_systemic(
    resting,
) -> None:
    """The single most diagnostic relation in a two-circuit model.

    The lungs take the whole cardiac output at roughly a sixth of the
    pressure. If the two circulations were ever swapped, mixed up in the
    coupling, or given each other's elastances, every quantity could still
    sit in some plausible range while this ratio inverted.
    """
    systemic = float(np.mean(resting["systemic_arterial_pressure"]))
    pulmonary = float(np.mean(resting["pulmonary_arterial_pressure"]))

    assert 10.0 <= pulmonary <= 20.0, f"mean pulmonary pressure {pulmonary:.1f} mmHg"
    assert 4.0 <= systemic / pulmonary <= 10.0, (
        f"systemic:pulmonary pressure ratio {systemic / pulmonary:.1f}"
    )


def test_both_ventricles_move_the_same_volume_per_beat(resting) -> None:
    """Two pumps in series must agree, or a circuit empties.

    Over eight beats a persistent imbalance of even a few percent would
    drain one circulation into the other, so this is a strong check on the
    four transports that connect them -- and the one that would fail if a
    transport were wired to the wrong pool.
    """
    left = resting["left_ventricular_volume"]
    right = resting["right_ventricular_volume"]
    left_stroke = float(np.max(left) - np.min(left))
    right_stroke = float(np.max(right) - np.min(right))

    assert left_stroke == pytest.approx(right_stroke, rel=0.05), (
        f"left ejects {left_stroke:.1f} mL per beat, right {right_stroke:.1f} mL"
    )
    # And the volumes themselves are a ventricle's, not an atrium's.
    assert 90.0 <= float(np.max(left)) <= 160.0, "end-diastolic volume"
    assert 20.0 <= float(np.min(left)) <= 60.0, "end-systolic volume"


def test_cardiac_output_is_the_product_of_rate_and_stroke_volume(resting) -> None:
    """An internal consistency check the reference does not assert itself.

    `CO`, `Heart_Rate` and `SV` are three separate assignment rules. Nothing
    in the file requires them to be consistent, and a mistake in any one
    would leave the other two looking fine. Reproducing all three faithfully
    does not establish that the reference got this right -- so it is checked,
    and the reference passes.
    """
    rate = float(np.mean(resting["heart_rate"]))
    stroke = float(np.mean(resting["left_ventricle.SV"]))
    output = float(np.mean(resting["cardiac_output"]))

    assert output == pytest.approx(rate * stroke / 1000.0, rel=1e-3), (
        f"CO {output:.3f} L/min against HR {rate:.1f} x SV {stroke:.1f} mL"
    )


def test_the_kidneys_take_about_a_fifth_of_the_cardiac_output(resting) -> None:
    """The renal fraction, which ties the two halves of the model together.

    Renal blood flow is computed from pressures and resistances in the
    glomerulus module; cardiac output from stroke volume and rate in the left
    ventricle. Nothing connects them but the shared arterial pressure, so
    their ratio coming out at the textbook fifth is evidence that the
    cardiovascular and renal partitions are coupled correctly and not merely
    each self-consistent.
    """
    fraction = float(
        np.mean(resting["renal_blood_flow"]) / np.mean(resting["cardiac_output"])
    )

    assert 0.15 <= fraction <= 0.30, f"renal fraction of cardiac output {fraction:.3f}"


def test_oxygen_delivery_covers_resting_consumption(resting) -> None:
    """A body that does not deliver enough oxygen is not at a steady state.

    Resting oxygen consumption is about 250 mL/min and delivery about four
    times that. The model's `gO_2` is in L/min; if the extraction ratio came
    out near one, the oxygen debt would be accumulating and the heart rate
    drive with it, so this also guards the metabolic feedback arm.
    """
    delivery = float(np.mean(resting["oxygen_delivery"]))

    assert 0.7 <= delivery <= 1.5 * 4.0, f"oxygen delivery {delivery:.3f} L/min"
    # Arterial oxygen content, 0.20 mL O2 per mL blood at normal haematocrit.
    content = float(np.mean(resting["arterial_oxygen_content"]))
    assert 0.15 <= content <= 0.23, f"arterial oxygen content {content:.3f}"


def test_the_resting_state_is_steady_rather_than_drifting(resting) -> None:
    """Beat-to-beat reproducibility, which a transient would break.

    The slow variables -- body water, sodium, the angiotensin peptides -- are
    at their own steady state, so over eight beats the haemodynamics should
    repeat. A model still settling would pass every range above while its
    first beat and its last differed, and the equivalence test would not
    notice because the reference drifts identically.
    """
    pressure = resting["systemic_arterial_pressure"]
    half = len(pressure) // 2
    first, second = pressure[:half], pressure[half:]

    assert float(np.mean(first)) == pytest.approx(float(np.mean(second)), rel=1e-3)
    assert float(np.ptp(first)) == pytest.approx(float(np.ptp(second)), rel=0.02)
    # The heart rate is set by a drive that integrates; it must not be moving.
    assert float(np.ptp(resting["heart_rate"])) < 0.1
