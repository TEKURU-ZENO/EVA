"""The pinned cardiovascular reference, and the caveats it travels with.

The manifest makes claims that matter more than the bytes: that the model is
partitioned by organ, how its instantaneous output behaves across solver
tolerances, and which of its observables are gated and therefore unusable in
a pointwise criterion. Prose in a manifest is an assertion; these tests make
them checkable, so a future libroadrunner that changes any of them fails here
instead of quietly invalidating what the manifest says.

On tolerance, the manifest was initially wrong and the tests below are what
corrected it. The instantaneous output *is* reproducible across tolerances,
to about 1e-9, and the appearance that it was not came from reusing one
`RoadRunner` while reassigning `integrator.relative_tolerance`, which leaves
the comparison measuring the solver's state rather than the model's. Every
run here constructs a fresh instance for that reason, and the manifest's
`measurement_protocol` records it. Had that not been chased down, the
pointwise equivalence claim in
`tests/validation/test_cardiovascular_equivalence.py` would have looked
impossible and the partition would have been held to a weaker,
cycle-averaged criterion instead.
"""

import json
import shutil
from pathlib import Path

import numpy as np
import pytest
import roadrunner

from backend.simulation.standards.sbml_reference import (
    ReferenceDrift,
    verify_checksum,
)

REPO = Path(__file__).resolve().parents[2]
MODEL = REPO / "models" / "published" / "cardiovascular" / "MODEL2202160001_flat.xml"
MANIFEST = REPO / "models" / "published" / "cardiovascular" / "manifest.json"


@pytest.fixture(scope="module")
def manifest() -> dict:
    return json.loads(MANIFEST.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def runtime() -> roadrunner.RoadRunner:
    return roadrunner.RoadRunner(str(MODEL))


def test_checksum_matches_manifest():
    verify_checksum(MODEL, MANIFEST)


def test_checksum_mismatch_raises(tmp_path):
    corrupted = tmp_path / MODEL.name
    shutil.copy(MODEL, corrupted)
    data = bytearray(corrupted.read_bytes())
    data[-2] ^= 0x01
    corrupted.write_bytes(bytes(data))

    with pytest.raises(ReferenceDrift):
        verify_checksum(corrupted, MANIFEST)


def test_the_reference_is_recorded_as_non_curated(manifest):
    """The weaker provenance is in the manifest, not only in a commit message."""
    assert manifest["curation_status"] == "NON_CURATED"
    assert "non-curated" in manifest["curation_note"]


def test_the_model_loads_and_simulates(runtime):
    runtime.reset()
    result = np.array(runtime.simulate(0, 5, 101))
    assert result.shape[0] == 101
    assert np.all(np.isfinite(result))


def test_the_manifest_structure_matches_the_file(manifest, runtime):
    """A manifest that drifts from its model is worse than none."""
    structure = manifest["structure"]
    assert len(runtime.model.getGlobalParameterIds()) == structure["parameters"]
    # Every rate rule shows up as a time-course selection; +1 for time itself.
    assert len(runtime.timeCourseSelections) == structure["state_variables"] + 1


def test_every_state_variable_is_attributed_to_an_organ(manifest, runtime):
    """The partition is read from the file, so it cannot be wishful."""
    declared = {
        f"{module}__{name}"
        for module, info in manifest["organ_attribution"].items()
        for name in info["state_variables"]
    }
    integrated = set(runtime.timeCourseSelections) - {"time"}
    assert declared == integrated


def _run(rtol: float, selections: list[str], t_end: float, n: int) -> np.ndarray:
    """One run on a FRESH RoadRunner.

    Fresh is the whole point. Reusing an instance and reassigning the
    tolerance between runs leaves CVODE state behind, and the comparison
    stops meaning anything -- see the manifest's `measurement_protocol`.
    """
    runner = roadrunner.RoadRunner(str(MODEL))
    runner.integrator.relative_tolerance = rtol
    runner.integrator.absolute_tolerance = 1e-14
    runner.timeCourseSelections = selections
    return np.array(runner.simulate(0, t_end, n))


def test_the_model_converges_as_the_tolerance_tightens():
    """The manifest's central claim, measured rather than asserted.

    Convergence is what makes this reference able to anchor an equivalence
    claim at all. If it ever stops converging, every claim citing it is void
    and this test is where that surfaces.
    """
    selections = ["time", "Left_ventricle__V_HL", "Right_ventricle__V_HR"]
    base = _run(1e-12, selections, 5, 101)

    deviations = []
    for rtol in (1e-6, 1e-8, 1e-10):
        run = _run(rtol, selections, 5, 101)
        deviations.append(float(np.abs(run[:, 1:] - base[:, 1:]).max()))

    assert deviations == sorted(deviations, reverse=True), (
        f"deviation from the converged run did not shrink monotonically as "
        f"the tolerance tightened: {deviations}"
    )
    assert deviations[-1] < 1e-3, (
        f"at rtol 1e-10 the run still differs from rtol 1e-12 by "
        f"{deviations[-1]:.3e} mL"
    )


def test_the_gated_peak_flows_are_the_only_pointwise_exceptions():
    """Two observables cannot converge, and the manifest says which.

    Each reads either zero or its full value, so a sample landing either side
    of a valve transition flips it. Naming them here keeps a future
    equivalence criterion from quietly including them.
    """
    gated = ["Left_ventricle__F_HLAL_p", "Right_ventricle__F_HRAR_p"]
    tight = _run(1e-12, ["time", *gated], 5, 101)
    looser = _run(1e-11, ["time", *gated], 5, 101)

    for column, name in enumerate(gated, start=1):
        values = set(np.round(tight[:, column], 3))
        assert 0.0 in values, f"{name} was expected to be gated off at times"
        assert len(values) > 1, f"{name} never opens, so it is not gated"

        both_open = (tight[:, column] != 0.0) & (looser[:, column] != 0.0)
        assert both_open.any(), f"{name} is never open in both runs"
        open_deviation = float(
            np.abs(tight[both_open, column] - looser[both_open, column]).max()
        )
        assert open_deviation < 1.0, (
            f"{name} disagrees by {open_deviation:.3e} even where both runs "
            f"have the valve open, so gating is not the whole story"
        )


def test_reusing_a_runner_across_tolerances_corrupts_the_comparison():
    """The protocol trap, pinned so nobody rediscovers it the hard way.

    This is not a property anyone should rely on; it is a hazard. Asserting
    it keeps the manifest's `measurement_protocol` note honest, and it is why
    every comparison above builds a new RoadRunner.
    """
    selections = ["time", "Left_ventricle__V_HL"]
    clean = float(
        np.abs(
            _run(1e-6, selections, 5, 101)[:, 1] - _run(1e-12, selections, 5, 101)[:, 1]
        ).max()
    )

    shared = roadrunner.RoadRunner(str(MODEL))
    reused = []
    for rtol in (1e-6, 1e-12):
        shared.reset()
        shared.integrator.relative_tolerance = rtol
        shared.integrator.absolute_tolerance = 1e-14
        shared.timeCourseSelections = selections
        reused.append(np.array(shared.simulate(0, 5, 101))[:, 1])
    dirty = float(np.abs(reused[0] - reused[1]).max())

    assert dirty > clean * 5, (
        f"reusing one runner gave {dirty:.3e} and fresh runners gave "
        f"{clean:.3e}; if these now agree, the hazard is gone and the "
        f"manifest's measurement_protocol note should be revisited"
    )


def test_the_cycle_average_is_reproducible_across_tolerances():
    """Cycle-averaged flow, the quantity a physiologist would quote."""
    means = []
    for rtol in (1e-6, 1e-12):
        out = _run(rtol, ["time", "Left_ventricle__F_HLAL"], 60, 1201)
        means.append(float(out[out[:, 0] >= 30.0, 1].mean()))

    spread = abs(means[0] - means[1]) / abs(means[1])
    assert spread < 1e-2, (
        f"mean aortic flow differed by {spread:.3e} across tolerances; the "
        "manifest claims cycle-averaged quantities are reproducible"
    )


def test_every_reference_event_is_claimed_by_exactly_one_eva_event():
    """Provenance for the hybrid half of the model, declared not inferred.

    Ten events is small enough that a missing one is easy to overlook and
    expensive to find: an event that never fires changes a trajectory
    quietly, and six of these write variables no equation reads, so five of
    the ten could be dropped with no test failing except the pointwise
    comparison, which would then be mysterious.

    Matching EVA's events to the reference's by trigger shape would be
    guesswork -- two of them share a trigger exactly. So each EVA event names
    the reference event it reproduces, and this test checks the claim is a
    bijection.
    """
    from backend.organs.cardiovascular.system import cardiovascular_modules
    from backend.registry.cardiovascular_traceability import _model

    model = _model()
    reference = {model.getEvent(index).getId() for index in range(model.getNumEvents())}
    assert len(reference) == 10

    claimed: dict[str, str] = {}
    for key, module in cardiovascular_modules().items():
        for event in module.events():
            assert event.reproduces, f"{key}.{event.name} claims no reference event"
            assert event.reproduces not in claimed, (
                f"{key}.{event.name} and {claimed[event.reproduces]} both claim "
                f"{event.reproduces}"
            )
            claimed[event.reproduces] = f"{key}.{event.name}"

    assert set(claimed) == reference, (
        f"unclaimed: {sorted(reference - set(claimed))}; "
        f"claimed but absent from the reference: {sorted(set(claimed) - reference)}"
    )
