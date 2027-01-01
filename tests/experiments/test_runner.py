"""The experiment runner: a result nobody can trace is not a result."""

import json

import numpy as np
import pytest

from backend.experiments.config import BASELINE_CONFIG
from backend.experiments.record import RunRecord, load_trajectory
from backend.experiments.runner import replay, run_experiment
from backend.simulation.standards.sbml_reference import ReferenceDrift

#: A short run: these tests are about provenance and replay, not physiology.
SHORT = BASELINE_CONFIG.model_copy(update={"name": "runner-test", "t_end_min": 60.0})


@pytest.fixture
def run(tmp_path):
    return run_experiment(SHORT, tmp_path)


def test_replay_reproduces_trajectory(run, tmp_path):
    """The record alone must be enough to get the same numbers back."""
    original = load_trajectory(run.trajectory_path)
    replayed = replay(tmp_path / f"{run.run_id}.json")

    assert replayed.names == original.names
    for name in original.names:
        np.testing.assert_allclose(replayed[name], original[name], rtol=1e-12, atol=0.0)


def test_record_captures_environment(run):
    assert run.git_commit, "no source provenance recorded"
    assert run.package_versions, "no package versions recorded"
    assert run.reference_sha256, "the pinned reference was not recorded"

    for package in ("numpy", "scipy", "pydantic"):
        assert package in run.package_versions
        assert run.package_versions[package]


def test_replay_fails_on_reference_drift(run, tmp_path):
    """A record whose pinned reference no longer matches is void.

    This is the end-to-end form of the checksum guard: the claim a run makes
    rests on the reference it was validated against, so a replay must refuse
    rather than quietly produce numbers against a different file.
    """
    record_path = tmp_path / f"{run.run_id}.json"
    stored = json.loads(record_path.read_text())
    stored["reference_sha256"] = "0" * 64
    record_path.write_text(json.dumps(stored))

    with pytest.raises(ReferenceDrift):
        replay(record_path)


def test_record_round_trips_through_json(run, tmp_path):
    reloaded = RunRecord.model_validate_json(
        (tmp_path / f"{run.run_id}.json").read_text()
    )

    assert reloaded.run_id == run.run_id
    assert reloaded.config.name == SHORT.name
    assert reloaded.config.meal.dose_mg == SHORT.meal.dose_mg
    assert reloaded.config.parameters.values == SHORT.parameters.values
    assert reloaded.created_utc == run.created_utc


def test_baseline_declares_no_unvalidated_components(run):
    """The baseline is the reproduced model; nothing in it is unvalidated."""
    assert run.unvalidated_components == []


def test_run_writes_both_record_and_trajectory(run, tmp_path):
    assert (tmp_path / f"{run.run_id}.json").is_file()
    assert run.trajectory_path.is_file()
    assert run.trajectory_path.suffix == ".npz"


def test_trajectory_loads_without_executing_stored_code(run):
    """The stored trajectory must not need allow_pickle to read.

    A result file that can execute code when opened is not a data file.
    """
    with np.load(run.trajectory_path, allow_pickle=False) as data:
        assert "values" in data
        assert "names" in data


def test_a_treated_run_declares_the_drug_parameters_it_actually_used(tmp_path):
    """The record must list every unsourced value that was in force.

    `build_baseline` merges the drug's illustrative parameters into the set the
    modules receive, but the record's unsourced list was computed from the
    scenario's own parameters, which do not contain them. A treated run
    therefore declared the four T2D perturbations and stayed silent about the
    four unsourced pharmacokinetic values that shaped its trajectory.
    """
    from backend.experiments.config import BASELINE_CONFIG
    from backend.experiments.runner import run_experiment
    from backend.pharmacology.intervention import Intervention

    treated = BASELINE_CONFIG.model_copy(
        update={
            "name": "declares-pk",
            "t_end_min": 30.0,
            "interventions": [
                Intervention(
                    drug="metformin", dose_mg=500.0, times_min=[0.0], target="egp"
                )
            ],
        }
    )
    record = run_experiment(treated, tmp_path)

    declared = " ".join(record.unvalidated_components)
    for parameter in ("k_a", "k_e", "V_d", "F"):
        assert parameter in declared, (
            f"{parameter} was in force and is unsourced, but the record does "
            f"not say so: {record.unvalidated_components}"
        )


def test_each_unsourced_parameter_is_its_own_declared_component(tmp_path):
    """One component per parameter, so a union across scenarios is exact.

    `compare_scenarios` unions the component lists of several runs. When a
    run declared its unsourced parameters as one prose sentence, two
    scenarios with overlapping-but-different sets produced two sentences
    that both survived the union and read as a duplicated caveat:

        - unsourced parameter values in use: F, K, V_d, V_mX, beta, k_a, ...
        - unsourced parameter values in use: K, V_mX, beta, k_p3

    Both were true and neither was a repeat, but a reader cannot tell that,
    and merging the two sentences would have claimed the untreated scenario
    used the drug's parameters. Naming one component per parameter makes the
    list a set of facts, so the union deduplicates correctly and claims no
    more than it knows.
    """
    from backend.experiments.compare import (
        build_comparison_scenarios,
        compare_scenarios,
    )
    from backend.experiments.runner import run_experiment

    # `tmp_path`, not a context manager: the records point at trajectory
    # files on disk and the comparison reads them, so the directory has to
    # outlive both.
    records = [
        run_experiment(scenario, tmp_path)
        for scenario in build_comparison_scenarios().values()
    ]
    report = compare_scenarios(records)

    prose = [
        component
        for component in report.unvalidated_components
        if component.startswith("unsourced parameter values")
    ]
    assert not prose, f"still declared as one sentence: {prose}"

    named = [
        component
        for component in report.unvalidated_components
        if component.startswith("unsourced parameter value:")
    ]
    assert named, "no run declared an unsourced parameter"
    assert len(named) == len(set(named)), f"a parameter is declared twice: {named}"
    for component in named:
        parameter = component.removeprefix("unsourced parameter value:").strip()
        assert parameter and " " not in parameter, (
            f"{component!r} should name exactly one parameter"
        )

    # The union must be exactly what some run declared, and no more: a merge
    # that pooled the two scenarios' sets would add the drug's parameters to
    # a run that never saw them.
    per_run = {
        component
        for record in records
        for component in record.unvalidated_components
        if component.startswith("unsourced parameter value:")
    }
    assert set(named) == per_run


def test_a_scenario_using_only_published_parameters_declares_none():
    """The other half of the claim: the label is earned, not automatic.

    If every run declared something, the flag would carry no information.
    The baseline uses the published set unchanged and must come back clean,
    which is also what makes a flagged scenario worth reading.
    """
    from backend.experiments.config import BASELINE_CONFIG, build_baseline
    from backend.experiments.runner import _unvalidated_components

    components = _unvalidated_components(
        BASELINE_CONFIG, build_baseline(BASELINE_CONFIG)
    )

    assert components == []
