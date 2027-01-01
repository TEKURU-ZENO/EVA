"""The pinned endocrine references: what they are, and that they still run.

Three axes, three published models, each checksummed. These tests are the
drift gate -- a reference whose bytes change voids every claim that cites it
-- and the record of what each model does, measured rather than asserted from
its paper.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

from backend.simulation.standards import endocrine_reference as reference
from backend.simulation.standards.sbml_reference import ReferenceDrift


def test_three_axes_are_pinned() -> None:
    assert set(reference.AXES) == {"hpa", "growth_hormone", "calcium"}


def test_each_axis_records_where_it_came_from() -> None:
    for key in reference.AXES:
        axis = reference.axis(key)
        assert axis.model_id
        assert axis.pubmed.isdigit()
        assert "doi:" in axis.citation
        assert len(axis.sha256) == 64
        assert axis.curation_status in {"CURATED", "NON_CURATED"}


def test_only_the_calcium_axis_is_curated() -> None:
    # Two of the three are non-curated, which bounds what may be claimed from
    # them. A test rather than a comment so that a later swap cannot quietly
    # upgrade the wording.
    curated = {
        k for k in reference.AXES if reference.axis(k).curation_status == "CURATED"
    }
    assert curated == {"calcium"}


def test_an_unknown_axis_is_an_error_not_a_default() -> None:
    with pytest.raises(KeyError, match="thyroid"):
        reference.axis("thyroid")


def test_the_axes_with_no_model_are_named_and_explained() -> None:
    missing = reference.not_pinned()
    assert set(missing) == {"thyroid", "catecholamines"}
    for reason in missing.values():
        assert len(reason) > 40


def test_every_axis_states_its_time_in_hours() -> None:
    # Read from each SBML's own unit definitions, not typed in. Every one of
    # the three is in hours, which the bare numbers do not show: `onset=2` is
    # the second hour, and `t_end=1440` is sixty days.
    for key in reference.AXES:
        assert reference.axis(key).time_unit == "hour", key


def test_every_pinned_file_matches_its_checksum() -> None:
    for key in reference.AXES:
        reference.verify(key)


def test_a_drifted_reference_is_refused(tmp_path: Path) -> None:
    forged = tmp_path / "model.xml"
    forged.write_bytes(b"<sbml/>")
    with pytest.raises(ReferenceDrift):
        reference.verify("hpa", path=forged)


# --- what each reference actually does --------------------------------------


def test_the_hpa_axis_runs_and_oscillates() -> None:
    trace = reference.simulate("hpa", t_end=48.0, samples=97)
    assert set(trace) >= {"time", "c", "a", "o", "r"}
    for name, series in trace.items():
        assert np.isfinite(series).all(), name
    # Corticotropin-releasing hormone is not flat: the axis has dynamics of
    # its own, which is the reason for pinning it rather than a constant.
    assert trace["c"].max() - trace["c"].min() > 0.1
    # The glucocorticoid receptor rises from its initial value -- the
    # mechanism Gupta added, and the reason this model was chosen.
    assert trace["r"][-1] > trace["r"][0]


def test_cortisol_stays_positive_and_bounded() -> None:
    trace = reference.simulate("hpa", t_end=48.0, samples=97)
    assert trace["o"].min() > 0.0
    assert trace["o"].max() < 1.0


def test_growth_hormone_responds_to_the_secretagogue_bolus() -> None:
    # The experiment the deposit actually encodes, in its own unit, hours: a
    # bolus from the second hour lasting 0.2 h. Growth hormone peaks near
    # 80.4 ng/mL and falls back to 5.511801.
    trace = reference.simulate("growth_hormone", t_end=60.0, samples=1201)
    growth_hormone = trace["GH"]
    assert np.isfinite(growth_hormone).all()
    assert growth_hormone.max() == pytest.approx(80.4, rel=3e-3)
    at_peak = trace["time"][growth_hormone.argmax()]
    assert at_peak == pytest.approx(2.245, abs=0.01)
    assert growth_hormone[-1] == pytest.approx(5.511801, rel=1e-6)


def test_the_bolus_peak_is_lost_on_a_coarse_output_grid() -> None:
    # Not a quirk of the solver: the spike is sharp, and the output grid
    # decides whether it is seen at all. Pinned because a benchmark sampling
    # every half-hour would report half the peak and look settled.
    coarse = reference.simulate("growth_hormone", t_end=60.0, samples=121)
    fine = reference.simulate("growth_hormone", t_end=60.0, samples=1201)
    assert coarse["GH"].max() == pytest.approx(40.04, rel=1e-3)
    assert coarse["GH"].max() < 0.55 * fine["GH"].max()


def test_the_growth_hormone_deposit_does_not_oscillate() -> None:
    # A test for an absence, because the paper is about spontaneous
    # pulsatility and this encoding has none: after the bolus every state is
    # constant. Pinned so that no later claim of pulsatility can cite this
    # reference without this test failing first.
    trace = reference.simulate("growth_hormone", t_end=300.0, samples=301)
    settled = trace["time"] >= 30.0
    for name, expected in (
        ("GH", 5.511801),
        ("GHRH", 0.045854),
        ("SRIF_PeV", 226.1369),
    ):
        series = trace[name][settled]
        assert series.max() - series.min() < 1e-6, name
        assert series[0] == pytest.approx(expected, rel=1e-5), name


def test_the_growth_hormone_encoding_starts_from_rest() -> None:
    # Recorded because it is a trap: the deposit starts every state at zero,
    # so an early sample is a start-up transient and not a physiological
    # state. Anything comparing against this must skip the transient.
    trace = reference.simulate("growth_hormone", t_end=300.0, samples=301)
    assert trace["GH"][0] == pytest.approx(0.0, abs=1e-12)
    assert trace["GHRH"][0] == pytest.approx(0.0, abs=1e-12)


def test_the_calcium_axis_holds_its_baseline_until_the_first_dose() -> None:
    trace = reference.simulate("calcium", t_end=12.0, samples=721)
    # Parathyroid hormone in pg/mL, drifting 0.03% over half a day.
    assert trace["PTH"][0] == pytest.approx(53.9, rel=1e-6)
    assert trace["PTH"].min() == pytest.approx(53.8822, rel=1e-4)
    assert np.isfinite(trace["P"]).all()
    assert abs(trace["P"][-1] - trace["P"][0]) / trace["P"][0] < 1e-3


def test_the_calcium_deposit_carries_a_teriparatide_protocol() -> None:
    # The deposit is a drug experiment, not a baseline: three 20 microgram
    # subcutaneous doses, the first at hour 12 and then every 24 hours.
    # Sampling every minute, because the peak arrives 21 minutes after a dose.
    trace = reference.simulate("calcium", t_end=96.0, samples=5761)
    time, hormone = trace["time"], trace["PTH"]

    peaks = []
    for low, high in ((11.5, 13.5), (35.5, 37.5), (59.5, 61.5)):
        window = (time >= low) & (time <= high)
        index = hormone[window].argmax()
        peaks.append((time[window][index], hormone[window][index]))

    for (at, value), expected_time, expected_peak in zip(
        peaks, (12.35, 36.35, 60.35), (427.14, 426.67, 426.22), strict=True
    ):
        assert at == pytest.approx(expected_time, abs=0.02)
        assert value == pytest.approx(expected_peak, rel=1e-4)

    # Three doses, not four: nothing fires in the fourth day's window.
    fourth = (time >= 83.5) & (time <= 85.5)
    assert hormone[fourth].max() < 60.0


def test_the_coarse_grid_hides_the_dose_and_fakes_a_steady_state() -> None:
    # The same trap as the growth-hormone peak, and worse here because what it
    # hides is a 427 pg/mL drug response that a reader would call homeostasis.
    coarse = reference.simulate("calcium", t_end=1440.0, samples=97)
    assert coarse["PTH"].max() == pytest.approx(53.9, rel=1e-4)
    fine = reference.simulate("calcium", t_end=96.0, samples=5761)
    assert fine["PTH"].max() > 400.0


def test_the_calcium_axis_reports_the_bone_cells() -> None:
    # Remodelling, not just chemistry: WP-07 asks for mechanisms, and the
    # osteoblast and osteoclast pools are why this model supplies one.
    trace = reference.simulate("calcium", t_end=96.0, samples=577)
    for name in ("OB", "OC"):
        assert name in trace, name
        assert trace[name].min() > 0.0
    # Intermittent parathyroid hormone recruits osteoclasts over three days.
    assert trace["OC"][-1] > trace["OC"][0]


def test_a_run_asks_for_a_tolerance_it_can_state() -> None:
    # A fresh runtime per call: reusing one while reassigning its tolerances
    # silently corrupts a comparison, a hazard the cardiovascular reference
    # already pins and this one inherits.
    loose = reference.simulate("hpa", t_end=12.0, samples=13, relative_tolerance=1e-6)
    tight = reference.simulate("hpa", t_end=12.0, samples=13, relative_tolerance=1e-10)
    for name in ("c", "a", "o", "r"):
        assert loose[name] == pytest.approx(tight[name], rel=1e-4), name


def test_samples_and_end_time_are_respected() -> None:
    trace = reference.simulate("hpa", t_end=24.0, samples=25)
    assert trace["time"].size == 25
    assert math.isclose(trace["time"][-1], 24.0, rel_tol=1e-9)
