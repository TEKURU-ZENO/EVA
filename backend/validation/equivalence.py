"""Comparing a simulated trajectory against a reference one."""

from __future__ import annotations

import numpy as np

__all__ = ["max_relative_deviation"]


def max_relative_deviation(
    simulated: np.ndarray, reference: np.ndarray, *, floor: float = 1e-12
) -> float:
    """Largest relative difference between two trajectories, point by point.

    Relative to the reference, with a floor on the denominator so that a
    reference value of exactly zero -- the gut compartments start or end
    there -- gives a finite answer instead of infinity. Where the reference is
    below the floor the comparison becomes absolute, which is the honest
    reading: there is no meaningful relative error against zero.
    """
    simulated = np.asarray(simulated, dtype=float)
    reference = np.asarray(reference, dtype=float)

    if simulated.shape != reference.shape:
        raise ValueError(
            f"cannot compare trajectories of shape {simulated.shape} and "
            f"{reference.shape}; they must be sampled at the same times"
        )
    if not np.all(np.isfinite(simulated)):
        raise ValueError("the simulated trajectory contains non-finite values")
    if not np.all(np.isfinite(reference)):
        raise ValueError("the reference trajectory contains non-finite values")

    denominator = np.maximum(np.abs(reference), floor)
    return float(np.max(np.abs(simulated - reference) / denominator))
