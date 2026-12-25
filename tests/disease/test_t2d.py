"""The type 2 diabetes scenario.

This is a labelled perturbation, not a published parameter set: see the module
docstring and ledger Ruling 48. The tests below check that the perturbation
behaves like the disease it claims to represent, and -- just as importantly --
that it never claims to be sourced.
"""

import numpy as np
import pytest

from backend.disease.metabolic.t2d import (
    T2D_PARAMETERS,
    T2D_SPEC,
    DiseaseSpec,
    apply_t2d,
)
from backend.experiments.config import BASELINE_CONFIG, build_baseline
from backend.organs.gastrointestinal.gut import Meal
from backend.simulation.parameters.sets import NORMAL_SUBJECT

#: Long enough for the unfed system to settle.
FASTING_MINUTES = 6000.0


def _fasting_glucose(parameters) -> float:
    config = BASELINE_CONFIG.model_copy(
        update={
            "name": "fasting",
            "parameters": parameters,
            "meal": Meal(dose_mg=0.0, start_min=0.0, duration_min=0.0),
            "t_end_min": FASTING_MINUTES,
        }
    )
    trajectory = build_baseline(config).run(
        t_span=(0.0, FASTING_MINUTES),
        t_eval=np.array([0.0, FASTING_MINUTES]),
        rtol=1e-9,
        atol=1e-11,
    )
    return float(trajectory["plasma_glucose"][-1]) / parameters.require("V_G")


def _meal_response(parameters, minutes: float = 600.0):
    config = BASELINE_CONFIG.model_copy(
        update={"name": "meal", "parameters": parameters, "t_end_min": minutes}
    )
    trajectory = build_baseline(config).run(
        t_span=(0.0, minutes),
        t_eval=np.linspace(0.0, minutes, int(minutes) + 1),
        rtol=1e-9,
        atol=1e-11,
    )
    return trajectory.time, trajectory["plasma_glucose"] / parameters.require("V_G")


def test_fasting_glucose_elevated_vs_baseline():
    """Reduced insulin sensitivity and beta-cell response raise fasting glucose."""
    normal = _fasting_glucose(NORMAL_SUBJECT)
    diabetic = _fasting_glucose(T2D_PARAMETERS)

    assert diabetic > normal, (
        f"T2D fasting glucose {diabetic:.2f} does not exceed normal {normal:.2f}"
    )


def test_postprandial_excursion_larger_and_slower():
    """A bigger peak, and still elevated when the normal subject has returned."""
    _, normal = _meal_response(NORMAL_SUBJECT)
    times, diabetic = _meal_response(T2D_PARAMETERS)

    assert diabetic.max() > normal.max(), "peak not higher"

    normal_baseline = normal[0]
    diabetic_baseline = diabetic[0]

    def minutes_to_return(curve: np.ndarray, start: float) -> float:
        peak = int(np.argmax(curve))
        threshold = start + 0.1 * (curve.max() - start)
        below = np.flatnonzero(curve[peak:] <= threshold)
        return float(times[peak + below[0]]) if below.size else float(times[-1])

    assert minutes_to_return(diabetic, diabetic_baseline) > minutes_to_return(
        normal, normal_baseline
    ), "excursion not slower to resolve"


def test_every_changed_parameter_is_tiered():
    """No perturbed value may inherit the published set's citation."""
    assert T2D_SPEC.evidence_tier == "perturbation, not a sourced parameter set"
    assert T2D_SPEC.changed_parameters, "a disease that changes nothing is not one"

    for key in T2D_SPEC.changed_parameters:
        assert key in T2D_PARAMETERS.values, f"{key!r} is not a model parameter"
        assert T2D_PARAMETERS.is_unsourced(key), (
            f"{key!r} was perturbed but is not marked unsourced"
        )


def test_unchanged_parameters_keep_their_provenance():
    """The perturbation must not taint the parameters it did not touch."""
    for key, value in NORMAL_SUBJECT.values.items():
        if key in T2D_SPEC.changed_parameters:
            continue
        assert T2D_PARAMETERS.values[key] == value
        assert not T2D_PARAMETERS.is_unsourced(key)


def test_apply_is_pure():
    """Applying the disease must not mutate the set it was given."""
    before = dict(NORMAL_SUBJECT.values)
    apply_t2d(NORMAL_SUBJECT)

    assert NORMAL_SUBJECT.values == before
    assert NORMAL_SUBJECT.unsourced == []


def test_spec_rejects_an_unknown_tier():
    with pytest.raises(ValueError):
        DiseaseSpec(
            name="made up",
            mechanism="none",
            changed_parameters={"V_mX": 0.01},
            evidence_tier="definitely published, trust me",
        )


def test_apply_rejects_a_parameter_the_model_does_not_have():
    spec = DiseaseSpec(
        name="typo",
        mechanism="a mistyped parameter name must not create a new parameter",
        changed_parameters={"V_mx": 0.01},
        evidence_tier="perturbation, not a sourced parameter set",
    )

    with pytest.raises(KeyError):
        spec.apply(NORMAL_SUBJECT)


def test_t2d_crosses_the_renal_threshold():
    """The scenario where EVA's kidney departs from the curated SBML.

    The curated file hardcodes renal excretion to zero. EVA implements the
    paper's threshold form, which changes nothing in the baseline because
    plasma glucose mass peaks at 308 mg/kg against a threshold of 339. This
    scenario reaches 378, so the kidney does something here that the reference
    model cannot -- which is the divergence predicted in ledger Ruling 27, not
    a regression.
    """
    config = BASELINE_CONFIG.model_copy(
        update={"name": "t2d-renal", "parameters": T2D_PARAMETERS, "t_end_min": 600.0}
    )
    engine = build_baseline(config)
    trajectory = engine.run(
        t_span=(0.0, 600.0),
        t_eval=np.linspace(0.0, 600.0, 601),
        rtol=1e-9,
        atol=1e-11,
    )

    threshold = T2D_PARAMETERS.require("k_e2")
    assert trajectory["plasma_glucose"].max() > threshold

    kidney = engine._modules["kidney"]
    excreted = []
    for step in range(len(trajectory.time)):
        kidney.step(
            float(trajectory.time[step]),
            {"plasma_glucose": float(trajectory["plasma_glucose"][step])},
            kidney.initial_state(),
            {},
        )
        excreted.append(kidney.get_outputs()["excretion"])

    assert max(excreted) > 0.0, "above threshold the kidney must excrete"
