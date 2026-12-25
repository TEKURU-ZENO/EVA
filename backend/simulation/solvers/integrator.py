"""Numerical integration, with failure treated as failure.

`scipy.integrate.solve_ivp` signals trouble by returning `success=False`
alongside whatever it managed to compute. Passing that through would let a
non-converged run reach a plot or a results table indistinguishable from a
real one, so this wrapper raises instead, and never returns a partial
trajectory.

It also rejects states that are physically impossible. A negative glucose mass
is not a small numerical blemish; it means the model being integrated is
wrong, and the only safe response is to stop.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp

__all__ = ["IntegrationFailed", "NonPhysicalState", "Trajectory", "integrate"]

#: How far below zero a non-negative variable may stray before it is an error.
#: Tight enough to catch a real sign error, loose enough to tolerate a solver
#: brushing zero from above.
NEGATIVE_TOLERANCE = 1e-6


class IntegrationFailed(Exception):
    """The solver did not converge, or produced a non-finite value."""


class NonPhysicalState(Exception):
    """A variable declared non-negative went negative."""


@dataclass(frozen=True)
class Trajectory:
    """A completed, validated integration.

    `y` has shape `(n_vars, n_times)`; `names[i]` labels row `i`.
    """

    time: np.ndarray
    y: np.ndarray
    names: list[str]

    def __getitem__(self, name: str) -> np.ndarray:
        try:
            return self.y[self.names.index(name)]
        except ValueError:
            raise KeyError(
                f"{name!r} is not a variable of this trajectory; "
                f"available: {self.names}"
            ) from None

    def as_dict(self) -> dict[str, np.ndarray]:
        return {name: self.y[i] for i, name in enumerate(self.names)}


def integrate(
    rhs: Callable[[float, np.ndarray], np.ndarray],
    y0: np.ndarray,
    t_span: tuple[float, float],
    t_eval: np.ndarray,
    names: Sequence[str],
    rtol: float = 1e-8,
    atol: float = 1e-10,
    method: str = "LSODA",
    non_negative: Sequence[int] | None = None,
    max_step: float | None = None,
) -> Trajectory:
    """Integrate `rhs` over `t_span`, or raise.

    Returns a `Trajectory` only when the solver converged, every value is
    finite, and every index in `non_negative` stayed non-negative.

    `max_step` caps the solver's step size. It exists for right-hand sides
    with narrow features -- a one-minute drug infusion inside a multi-day run,
    say -- which an adaptive solver will otherwise step straight over while
    reporting success. Tolerance control cannot catch that: away from the
    feature the solution really is smooth, so the solver is right to take long
    steps and wrong about what it skipped.
    """
    y0 = np.asarray(y0, dtype=float)
    t_eval = np.asarray(t_eval, dtype=float)
    names = list(names)

    if len(names) != y0.size:
        raise ValueError(
            f"{len(names)} names for {y0.size} state variables: "
            f"every variable must be named, so failures can say which one."
        )

    def guarded_rhs(t: float, y: np.ndarray) -> np.ndarray:
        """Reject a non-finite derivative at once rather than let LSODA grind.

        A solver handed an infinite derivative keeps halving its step in
        pursuit of a tolerance it can never meet, and does not give up: an
        `inf` right-hand side hangs indefinitely rather than reporting
        failure. An infinite or NaN derivative is a model error, knowable the
        moment it is produced, so it is raised here with the time and the
        variable that caused it.
        """
        derivative = np.asarray(rhs(t, y), dtype=float)
        if not np.all(np.isfinite(derivative)):
            offenders = [
                names[i] for i in np.flatnonzero(~np.isfinite(derivative))
            ]
            raise IntegrationFailed(
                f"the right-hand side returned a non-finite derivative at "
                f"t={t:.6g} for: {offenders}. Values: "
                f"{derivative[~np.isfinite(derivative)]}"
            )
        return derivative

    try:
        solution = solve_ivp(
            fun=guarded_rhs,
            t_span=t_span,
            y0=y0,
            t_eval=t_eval,
            rtol=rtol,
            atol=atol,
            method=method,
            **({} if max_step is None else {"max_step": max_step}),
        )
    except IntegrationFailed:
        raise
    except Exception as error:  # scipy raises on some non-finite right-hand sides
        raise IntegrationFailed(
            f"the solver raised while integrating over {t_span}: {error}"
        ) from error

    if not solution.success:
        raise IntegrationFailed(
            f"integration over {t_span} did not converge "
            f"(method={method}, rtol={rtol}, atol={atol}): {solution.message}"
        )

    if not np.all(np.isfinite(solution.y)):
        offenders = [
            names[i]
            for i in range(solution.y.shape[0])
            if not np.all(np.isfinite(solution.y[i]))
        ]
        raise IntegrationFailed(
            f"integration produced non-finite values in: {offenders}. "
            f"The solver reported success, which makes this worse, not better."
        )

    if solution.y.shape[1] != t_eval.size:
        raise IntegrationFailed(
            f"solver returned {solution.y.shape[1]} points for "
            f"{t_eval.size} requested; refusing to return a partial trajectory."
        )

    if non_negative:
        for index in non_negative:
            minimum = float(solution.y[index].min())
            if minimum < -NEGATIVE_TOLERANCE:
                raise NonPhysicalState(
                    f"{names[index]} reached {minimum:.6g}, which is negative. "
                    f"A non-negative quantity going negative means the model is "
                    f"wrong, not that the tolerance is too tight."
                )

    return Trajectory(time=solution.t, y=solution.y, names=names)
