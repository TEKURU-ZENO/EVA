"""One-at-a-time parameter sweeps."""

import pytest

from backend.experiments.config import BASELINE_CONFIG
from backend.experiments.sensitivity import sweep

SHORT = BASELINE_CONFIG.model_copy(update={"name": "sweep-test", "t_end_min": 60.0})


def test_sweep_runs_one_experiment_per_value(tmp_path):
    values = (0.04, 0.047, 0.055)
    records = sweep(SHORT, "V_mX", values, tmp_path)

    assert len(records) == len(values)
    assert len({record.run_id for record in records}) == len(values)
    for record, value in zip(records, values, strict=True):
        assert record.config.parameters.require("V_mX") == value


def test_sweep_rejects_unknown_parameter(tmp_path):
    """A mistyped name must raise, not sweep nothing."""
    with pytest.raises(KeyError):
        sweep(SHORT, "V_mx", (0.04, 0.047), tmp_path)


def test_sweep_marks_swept_values_unsourced(tmp_path):
    """A swept value is no longer the published one and must not claim to be."""
    records = sweep(SHORT, "V_mX", (0.04,), tmp_path)

    assert records[0].config.parameters.is_unsourced("V_mX")
    assert any(
        "unsourced parameter" in component
        for component in records[0].unvalidated_components
    )


def test_sweep_rejects_an_empty_value_list(tmp_path):
    with pytest.raises(ValueError):
        sweep(SHORT, "V_mX", (), tmp_path)


def test_sweep_leaves_the_original_config_untouched(tmp_path):
    before = dict(SHORT.parameters.values)
    sweep(SHORT, "V_mX", (0.04, 0.055), tmp_path)

    assert SHORT.parameters.values == before
