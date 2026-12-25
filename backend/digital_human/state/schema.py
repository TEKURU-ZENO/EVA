"""Typed state and parameter schemas.

Two invariants are enforced here rather than trusted:

1. **No unknown keys.** Every model forbids extras, so a mistyped field fails
   at construction instead of falling back to a default and quietly
   invalidating everything downstream.
2. **No unattributed numbers.** A `ParameterSet` value must either be covered
   by a citation or be named in `unsourced`. "We made this up" is allowed;
   staying silent about it is not.
"""

from __future__ import annotations

from pydantic import BaseModel, ConfigDict, model_validator

__all__ = ["DigitalHumanState", "OrganState", "ParameterSet", "Pool"]

_STRICT = ConfigDict(extra="forbid")


class Pool(BaseModel):
    """A quantity shared between organs, owned by the coupling engine."""

    model_config = _STRICT

    name: str
    value: float
    unit: str


class OrganState(BaseModel):
    """One organ's own state variables and their units.

    Variables live in a dict rather than as declared fields because each organ
    has a different set; `extra="forbid"` therefore guards the model's own
    shape, and a mistyped *variable* name surfaces as a missing key in `step`,
    which raises. See ledger Ruling 1.
    """

    model_config = _STRICT

    variables: dict[str, float]
    units: dict[str, str]

    @model_validator(mode="after")
    def _units_cover_variables(self) -> OrganState:
        missing = sorted(set(self.variables) - set(self.units))
        if missing:
            raise ValueError(f"state variables declare no unit: {missing}")
        return self


class ParameterSet(BaseModel):
    """Model parameters with mandatory provenance."""

    model_config = _STRICT

    values: dict[str, float]
    units: dict[str, str]
    citation: str | None = None
    unsourced: list[str] = []

    @model_validator(mode="after")
    def _every_value_is_attributed(self) -> ParameterSet:
        missing_units = sorted(set(self.values) - set(self.units))
        if missing_units:
            raise ValueError(f"parameters declare no unit: {missing_units}")

        if self.citation is None:
            unattributed = sorted(set(self.values) - set(self.unsourced))
            if unattributed:
                raise ValueError(
                    f"parameters have neither a citation nor an `unsourced` "
                    f"marker: {unattributed}. Every number in EVA is traceable "
                    f"or explicitly admitted to be a guess."
                )

        unknown = sorted(set(self.unsourced) - set(self.values))
        if unknown:
            raise ValueError(f"`unsourced` names parameters not present: {unknown}")
        return self

    def is_unsourced(self, key: str) -> bool:
        """True when this value is explicitly marked as not evidence-backed."""
        return key in self.unsourced

    def require(self, key: str) -> float:
        """Fetch a parameter, raising rather than defaulting if absent."""
        try:
            return self.values[key]
        except KeyError:
            raise KeyError(
                f"parameter {key!r} is not in this set; "
                f"available: {sorted(self.values)}"
            ) from None


class DigitalHumanState(BaseModel):
    """The whole simulated subject at one instant."""

    model_config = _STRICT

    time_min: float
    organs: dict[str, OrganState]
    pools: dict[str, Pool]
    provenance: dict[str, str] = {}
