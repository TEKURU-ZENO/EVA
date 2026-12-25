"""Interventions applied to a simulated subject.

Everything in this package is **unvalidated**. The pharmacokinetic and
pharmacodynamic machinery is structurally correct -- the one-compartment model
reproduces its own closed form to 1e-8 -- but no parameter in it has been
fitted to or checked against clinical data. `evidence_tier` is typed as a
literal with one permitted value so that an unvalidated component cannot be
labelled anything else by a later edit.
"""

from __future__ import annotations

from typing import Final, Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator

__all__ = ["METFORMIN_PD_COMPONENT", "Intervention"]

#: Name of the signal carrying metformin's fractional suppression of hepatic
#: glucose production. Defined here, in pharmacology, and imported by the
#: coverage registry and the comparison code -- the registry depends on
#: pharmacology, never the reverse. See ledger Ruling 2.
METFORMIN_PD_COMPONENT: Final[str] = "metformin_egp_suppression"


class Intervention(BaseModel):
    """A drug given to a simulated subject."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    drug: str = Field(min_length=1)
    dose_mg: float = Field(gt=0.0)
    times_min: list[float]
    target: str = Field(min_length=1)
    evidence_tier: Literal["unvalidated"] = "unvalidated"

    @field_validator("times_min")
    @classmethod
    def _at_least_one_dose_in_order(cls, times: list[float]) -> list[float]:
        if not times:
            raise ValueError("an intervention with no dosing times does nothing")
        if any(time < 0.0 for time in times):
            raise ValueError("a dose cannot be given before the simulation starts")
        if times != sorted(times):
            raise ValueError(f"dosing times must be in order, got {times}")
        return times

    @property
    def name(self) -> str:
        """How this intervention appears in a run record's unvalidated list."""
        return f"{self.drug} (tier: {self.evidence_tier})"
