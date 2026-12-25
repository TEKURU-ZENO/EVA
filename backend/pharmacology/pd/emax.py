"""Emax pharmacodynamics.

The standard saturating concentration-effect relationship: no effect without
drug, half the maximum at EC50, approaching but never reaching the maximum.

**Unvalidated.** The shape is the textbook one; the parameters it is used with
in this project are illustrative, not fitted.
"""

from __future__ import annotations

__all__ = ["emax_effect"]


def emax_effect(concentration: float, e_max: float, ec50: float) -> float:
    """Fractional effect of a drug at a given concentration.

    Raises on a negative concentration or a non-positive EC50 rather than
    returning a number: both mean the caller has a unit or wiring error, and
    the formula would otherwise return something plausible-looking.
    """
    if concentration < 0.0:
        raise ValueError(
            f"concentration cannot be negative, got {concentration}. "
            f"A negative concentration usually means a flux sign is wrong."
        )
    if ec50 <= 0.0:
        raise ValueError(
            f"EC50 must be positive, got {ec50}. At zero the effect would be "
            f"maximal at every concentration including none."
        )
    return e_max * concentration / (ec50 + concentration)
