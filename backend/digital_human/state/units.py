"""Unit declarations and boundary checks.

Units are strings, checked where values cross a module boundary, and never
carried into the integrator: the right-hand side works in raw floats, so a
unit object in the hot loop would cost performance and buy nothing.

The rule the design fixes is that a mismatch *raises*. EVA never converts
silently, because silent conversion is how a unit bug turns into a number
that looks plausible and is wrong.
"""

from __future__ import annotations

__all__ = ["UnitMismatch", "check_units"]


class UnitMismatch(Exception):
    """A value crossed a boundary carrying a unit the receiver did not expect."""


def check_units(expected: str, actual: str, context: str) -> None:
    """Raise `UnitMismatch` unless `actual` is exactly `expected`.

    `context` names the quantity, so the message says what was wrong rather
    than only that something was.
    """
    if expected != actual:
        raise UnitMismatch(
            f"{context}: expected {expected}, got {actual}. "
            f"EVA does not convert units at boundaries — fix the producer or "
            f"declare the conversion explicitly."
        )
