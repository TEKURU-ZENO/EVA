"""The integrator must never hand back a run that did not converge.

`solve_ivp` reports failure in `.success` and returns whatever it managed to
compute. A wrapper that passes that through would let a non-converged run
reach a plot, a comparison report, or the coverage registry looking exactly
like a real result. Review Focus 1 and 2.
"""

import numpy as np
import pytest

from backend.simulation.solvers.integrator import (
    IntegrationFailed,
    NonPhysicalState,
    Trajectory,
    integrate,
)


def test_matches_analytic_solution():
    t_eval = np.linspace(0.0, 10.0, 101)
    traj = integrate(
        rhs=lambda t, y: -0.5 * y,
        y0=np.array([1.0]),
        t_span=(0.0, 10.0),
        t_eval=t_eval,
        rtol=1e-12,
        atol=1e-14,
        names=["y"],
    )

    expected = np.exp(-0.5 * t_eval)
    np.testing.assert_allclose(traj.y[0], expected, rtol=1e-9)
    assert traj.y.shape == (1, t_eval.size)
    assert traj.names == ["y"]


def test_failed_integration_raises():
    """A blow-up must raise, not return the part that worked.

    An infinite derivative does not make LSODA report failure: it makes LSODA
    halve its step forever chasing a tolerance it can never meet, so the run
    hangs rather than failing. The guard in `integrate` rejects a non-finite
    derivative where it is produced, which is why this test terminates at all.
    """

    def exploding(t, y):
        return np.array([np.inf]) if t > 1.0 else np.array([1.0])

    with pytest.raises(IntegrationFailed) as excinfo:
        integrate(
            rhs=exploding,
            y0=np.array([1.0]),
            t_span=(0.0, 10.0),
            t_eval=np.linspace(0.0, 10.0, 51),
            names=["y"],
        )

    message = str(excinfo.value)
    assert "non-finite derivative" in message
    assert "'y'" in message or "y" in message


def test_nan_detected():
    def nan_producing(t, y):
        return np.array([np.nan]) if t > 1.0 else np.array([1.0])

    with pytest.raises(IntegrationFailed):
        integrate(
            rhs=nan_producing,
            y0=np.array([1.0]),
            t_span=(0.0, 10.0),
            t_eval=np.linspace(0.0, 10.0, 51),
            names=["y"],
        )


def test_negative_state_detected():
    """Glucose cannot be negative; reaching it means the model is wrong."""
    with pytest.raises(NonPhysicalState) as excinfo:
        integrate(
            rhs=lambda t, y: np.array([-1.0]),
            y0=np.array([1.0]),
            t_span=(0.0, 10.0),
            t_eval=np.linspace(0.0, 10.0, 51),
            names=["plasma_glucose"],
            non_negative=[0],
        )

    assert "plasma_glucose" in str(excinfo.value)


def test_stiff_system_integrates():
    """A stiff pair must integrate at default settings, not silently stall."""

    def stiff(t, y):
        return np.array([-1000.0 * y[0] + y[1], -0.1 * y[1]])

    traj = integrate(
        rhs=stiff,
        y0=np.array([1.0, 1.0]),
        t_span=(0.0, 50.0),
        t_eval=np.linspace(0.0, 50.0, 51),
        names=["fast", "slow"],
    )

    assert isinstance(traj, Trajectory)
    assert np.all(np.isfinite(traj.y))
    np.testing.assert_allclose(traj.y[1], np.exp(-0.1 * traj.time), rtol=1e-5)


def test_trajectory_lookup_by_name():
    traj = integrate(
        rhs=lambda t, y: -0.5 * y,
        y0=np.array([1.0]),
        t_span=(0.0, 1.0),
        t_eval=np.linspace(0.0, 1.0, 11),
        names=["y"],
    )

    np.testing.assert_array_equal(traj["y"], traj.y[0])
    with pytest.raises(KeyError):
        traj["not_a_variable"]


def test_names_must_match_state_width():
    with pytest.raises(ValueError):
        integrate(
            rhs=lambda t, y: -0.5 * y,
            y0=np.array([1.0, 2.0]),
            t_span=(0.0, 1.0),
            t_eval=np.linspace(0.0, 1.0, 11),
            names=["only_one"],
        )
