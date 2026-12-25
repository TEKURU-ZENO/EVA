"""Comparing scenarios on a common protocol."""

import pytest

from backend.experiments.compare import (
    COMPARISON_PROTOCOL,
    build_comparison_scenarios,
    compare_scenarios,
)
from backend.experiments.runner import run_experiment
from backend.pharmacology.intervention import METFORMIN_PD_COMPONENT


@pytest.fixture(scope="module")
def report(tmp_path_factory):
    out = tmp_path_factory.mktemp("comparison")
    records = [
        run_experiment(scenario, out)
        for scenario in build_comparison_scenarios().values()
    ]
    return compare_scenarios(records)


def test_the_drug_lowers_glucose_relative_to_untreated_disease(report):
    """The only ordering this model actually supports.

    The plan expected healthy < treated < disease. It does not hold, and
    tuning the drug's unsourced E_max until it did would be fitting a
    placeholder to a desired narrative. What the model supports is that the
    intervention lowers glucose relative to untreated disease; where it lands
    relative to a healthy subject is a statement about E_max, which is a number
    this project chose. See ledger Ruling 58.
    """
    fasting = {row.scenario: row.fasting_glucose_mg_dl for row in report.rows}

    assert fasting["baseline"] < fasting["disease"], fasting
    assert fasting["treated"] < fasting["disease"], fasting


def test_the_illustrative_dose_overcorrects(report):
    """Recorded, not fixed: the placeholder drug is too strong.

    At the illustrative E_max the treated arm's fasting glucose falls below the
    healthy subject's -- a real drug at a real dose would not. This test exists
    so the over-correction is a documented property of the unvalidated
    parameters rather than something a reader discovers from a plot.
    """
    fasting = {row.scenario: row.fasting_glucose_mg_dl for row in report.rows}

    assert fasting["treated"] < fasting["baseline"], (
        "the over-correction has changed; if the drug parameters were "
        "calibrated, update this test and the registry's notes together"
    )


def test_report_carries_unvalidated_flag(report):
    """The treated row must name the component it rests on."""
    treated = next(row for row in report.rows if row.scenario == "treated")

    assert treated.unvalidated_components
    assert any(
        METFORMIN_PD_COMPONENT in component
        for component in treated.unvalidated_components
    ), treated.unvalidated_components


def test_baseline_row_carries_no_flag(report):
    baseline = next(row for row in report.rows if row.scenario == "baseline")
    assert baseline.unvalidated_components == []


def test_report_unions_every_flag(report):
    """The report as a whole declares everything any scenario depended on."""
    from_rows = {c for row in report.rows for c in row.unvalidated_components}

    assert set(report.unvalidated_components) == from_rows
    assert report.rests_on_unvalidated_components is True


def test_metrics_are_measured_from_the_meal(report):
    """Peak and time-to-peak are relative to when the subject ate."""
    for row in report.rows:
        assert row.peak_glucose_mg_dl > row.fasting_glucose_mg_dl
        assert row.time_to_peak_min > 0.0
        assert row.auc_above_fasting_mg_dl_min > 0.0


def test_disease_excursion_exceeds_baseline(report):
    rows = {row.scenario: row for row in report.rows}

    assert (
        rows["disease"].peak_glucose_mg_dl > rows["baseline"].peak_glucose_mg_dl
    )
    assert (
        rows["disease"].auc_above_fasting_mg_dl_min
        > rows["baseline"].auc_above_fasting_mg_dl_min
    )


def test_comparison_rejects_an_empty_record_list():
    with pytest.raises(ValueError):
        compare_scenarios([])


def test_protocol_feeds_the_meal_after_a_fasting_period():
    """Fasting glucose is only meaningful if there is a period to measure."""
    assert COMPARISON_PROTOCOL["meal_start_min"] > 0.0
    assert (
        COMPARISON_PROTOCOL["t_end_min"] > COMPARISON_PROTOCOL["meal_start_min"]
    )
