"""A value that carries its unit, and the only conversion EVA performs.

`units.py` fixes the rule: a unit mismatch raises, because silent conversion
is how a unit bug turns into a number that looks plausible and is wrong. That
rule is kept here exactly. What this module adds is the escape its own error
message already pointed at -- "declare the conversion explicitly" -- and makes
that declaration a thing with a type.

A `Quantity` never enters the right-hand side. The integrator works in raw
floats and a unit object in the hot loop would cost performance and buy
nothing; see `units.py`. Quantities live at declaration boundaries, where the
cost is paid once per assembly rather than once per solver evaluation.
"""

from __future__ import annotations

from dataclasses import dataclass

from backend.digital_human.state.units import UnitMismatch

__all__ = ["Quantity", "UnitConversion"]


@dataclass(frozen=True)
class UnitConversion:
    """One declared, reasoned conversion between two units.

    `factor` and `offset` give `to = from * factor + offset`, which covers
    scale changes and the one affine case that matters (temperature). The
    `note` is required and must say why converting here is correct; a bare
    factor with no reason is a silent conversion with extra steps.
    """

    from_unit: str
    to_unit: str
    factor: float
    note: str
    offset: float = 0.0

    def __post_init__(self) -> None:
        if not self.from_unit or not self.to_unit:
            raise ValueError("a conversion needs both units named")
        if self.from_unit == self.to_unit:
            raise ValueError(
                f"a conversion from {self.from_unit!r} to itself converts "
                f"nothing; remove it"
            )
        if self.factor == 0.0:
            raise ValueError(
                f"a conversion {self.from_unit!r} -> {self.to_unit!r} with "
                f"factor zero discards the value"
            )
        if not self.note.strip():
            raise ValueError(
                f"the conversion {self.from_unit!r} -> {self.to_unit!r} has no "
                f"note. Say why converting here is correct: an unexplained "
                f"factor is the silent conversion this project refuses."
            )

    def apply(self, value: float) -> float:
        return value * self.factor + self.offset


@dataclass(frozen=True)
class Quantity:
    """A number and the unit it is in."""

    value: float
    unit: str

    def __post_init__(self) -> None:
        if not self.unit:
            raise ValueError(f"the value {self.value} was given no unit")

    def to(self, unit: str, conversion: UnitConversion | None = None) -> Quantity:
        """This quantity in `unit`.

        Returns self when `unit` is already the unit. Otherwise a conversion
        is required, and it must start where this quantity is and end where
        it is asked to go -- a conversion pointing the wrong way is the bug
        this type exists to catch, not an inconvenience to work around.
        """
        # Validated before the short circuit on purpose. A conversion handed
        # in that does not start where this value is, is a declaration bug,
        # and returning self would hide it until the units differed.
        if conversion is not None and (
            conversion.from_unit != self.unit or conversion.to_unit != unit
        ):
            raise UnitMismatch(
                f"the conversion given goes {conversion.from_unit} -> "
                f"{conversion.to_unit}, but this value is in {self.unit} and "
                f"was asked for in {unit}"
            )
        if unit == self.unit:
            return self
        if conversion is None:
            raise UnitMismatch(
                f"cannot express {self.value} {self.unit} in {unit}: no "
                f"conversion was given. EVA does not convert units silently; "
                f"declare a UnitConversion and say why it is correct."
            )
        return Quantity(value=conversion.apply(self.value), unit=unit)
