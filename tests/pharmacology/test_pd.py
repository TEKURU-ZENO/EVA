"""Emax pharmacodynamics, and its effect on the liver."""

import pytest

from backend.digital_human.state.schema import OrganState
from backend.organs.circulatory.distribution import PLASMA_INSULIN_CONCENTRATION
from backend.organs.hepatic.liver import LIVER_PARAMETERS, Liver
from backend.pharmacology.intervention import METFORMIN_PD_COMPONENT
from backend.pharmacology.pd.emax import emax_effect

E_MAX = 0.4
EC50 = 2.0


def test_emax_bounds():
    """Zero at no drug, half-maximal at EC50, never reaching E_max."""
    assert emax_effect(0.0, E_MAX, EC50) == 0.0
    assert emax_effect(EC50, E_MAX, EC50) == pytest.approx(E_MAX / 2)

    for concentration in (10.0, 100.0, 1e6):
        effect = emax_effect(concentration, E_MAX, EC50)
        assert effect < E_MAX
    assert emax_effect(1e6, E_MAX, EC50) == pytest.approx(E_MAX, rel=1e-5)


def test_emax_is_monotone():
    effects = [emax_effect(c, E_MAX, EC50) for c in (0.0, 0.5, 2.0, 8.0, 32.0)]
    assert effects == sorted(effects)


def test_emax_rejects_a_negative_concentration():
    with pytest.raises(ValueError):
        emax_effect(-1.0, E_MAX, EC50)


def test_emax_rejects_a_zero_ec50():
    with pytest.raises(ValueError):
        emax_effect(1.0, E_MAX, 0.0)


def _liver_egp(suppression: float | None) -> float:
    liver = Liver(
        suppression_signal=METFORMIN_PD_COMPONENT if suppression is not None else None
    )
    liver.initialize(LIVER_PARAMETERS, liver.initial_state())

    signals = {PLASMA_INSULIN_CONCENTRATION: 25.0}
    if suppression is not None:
        signals[METFORMIN_PD_COMPONENT] = suppression

    liver.step(
        0.0,
        {
            "plasma_glucose": 178.0,
            "portal_insulin": 3.6,
            "liver_insulin": 4.5,
        },
        OrganState(
            variables={"I_1": 25.0, "I_d": 25.0},
            units={"I_1": "pmol/L", "I_d": "pmol/L"},
        ),
        signals,
    )
    return liver.get_outputs()["egp"]


def test_effect_reduces_egp():
    """Under drug, with every other input identical, production is lower."""
    without = _liver_egp(None)
    with_drug = _liver_egp(0.25)

    assert with_drug < without
    assert with_drug == pytest.approx(without * 0.75, rel=1e-12)


def test_liver_without_a_drug_declares_no_drug_signal():
    """The baseline liver's interface must be untouched by this feature."""
    plain = Liver()
    assert METFORMIN_PD_COMPONENT not in plain.required_signals()

    treated = Liver(suppression_signal=METFORMIN_PD_COMPONENT)
    assert METFORMIN_PD_COMPONENT in treated.required_signals()


def test_full_suppression_cannot_make_egp_negative():
    assert _liver_egp(1.0) == 0.0
    with pytest.raises(ValueError):
        _liver_egp(1.5)


def test_a_treated_scenario_actually_lowers_glucose():
    """The intervention must change the simulation, not only its label.

    A configuration naming a drug once produced an engine with no drug in it:
    the run record said "metformin, unvalidated" and the numbers were the
    untreated subject's. See ledger Ruling 54.
    """
    import numpy as np

    from backend.experiments.config import BASELINE_CONFIG, build_baseline
    from backend.pharmacology.intervention import Intervention

    def peak(config):
        trajectory = build_baseline(config).run(
            t_span=(0.0, 420.0),
            t_eval=np.linspace(0.0, 420.0, 421),
            rtol=1e-9,
            atol=1e-11,
        )
        return float(trajectory["plasma_glucose"].max())

    treated = BASELINE_CONFIG.model_copy(
        update={
            "name": "treated",
            "interventions": [
                Intervention(
                    drug="metformin",
                    dose_mg=500.0,
                    times_min=[0.0],
                    target="egp",
                )
            ],
        }
    )

    assert peak(treated) < peak(BASELINE_CONFIG), (
        "the drug is configured but changes nothing"
    )


def test_an_intervention_on_another_target_is_not_silently_applied_to_egp():
    """An unrecognised target must not quietly become a liver effect."""
    from backend.experiments.config import BASELINE_CONFIG, build_baseline
    from backend.pharmacology.intervention import Intervention

    elsewhere = BASELINE_CONFIG.model_copy(
        update={
            "name": "other-target",
            "interventions": [
                Intervention(
                    drug="something",
                    dose_mg=100.0,
                    times_min=[0.0],
                    target="renal-excretion",
                )
            ],
        }
    )
    engine = build_baseline(elsewhere)

    assert "pharmacokinetics" not in engine.evaluation_order()
    assert METFORMIN_PD_COMPONENT not in engine._modules["liver"].required_signals()
