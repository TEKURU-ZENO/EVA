"""Numerical validation: the answer must not depend on how it was computed."""

import numpy as np
import pytest

from backend.experiments.config import BASELINE_CONFIG, build_baseline
from backend.validation.numerical import convergence_report


def _glucose(points: int, rtol: float, atol: float) -> tuple[np.ndarray, np.ndarray]:
    times = np.linspace(0.0, BASELINE_CONFIG.t_end_min, points)
    trajectory = build_baseline(BASELINE_CONFIG).run(
        t_span=(0.0, BASELINE_CONFIG.t_end_min),
        t_eval=times,
        rtol=rtol,
        atol=atol,
    )
    return times, trajectory["plasma_glucose"]


def test_results_converge_under_tolerance_refinement():
    """Tightening the solver by 100x must not move the answer."""
    report = convergence_report(BASELINE_CONFIG, tolerances=(1e-7, 1e-9, 1e-11))

    assert report["converged"], report
    for coarse, deviation in report["deviations"].items():
        assert deviation < 1e-6, f"rtol {coarse} deviates by {deviation:.3e}"


def test_result_independent_of_output_grid():
    """Asking for more output points must not change the solution.

    `t_eval` selects where the solution is reported, not where it is computed.
    If doubling the grid moves the shared points, the reported values are
    being shaped by the sampling.
    """
    coarse_times, coarse = _glucose(421, 1e-9, 1e-11)
    fine_times, fine = _glucose(841, 1e-9, 1e-11)

    shared = np.searchsorted(fine_times, coarse_times)
    np.testing.assert_allclose(fine[shared], coarse, rtol=1e-9)


def test_convergence_report_names_the_reference_tolerance():
    report = convergence_report(BASELINE_CONFIG, tolerances=(1e-8, 1e-10))

    assert report["reference_rtol"] == 1e-10
    assert set(report["deviations"]) == {1e-8}


def test_convergence_report_rejects_a_single_tolerance():
    """One tolerance cannot demonstrate convergence to anything."""
    with pytest.raises(ValueError):
        convergence_report(BASELINE_CONFIG, tolerances=(1e-9,))
