"""Evidence tiers, and what a run has to admit about itself.

EVA's design is a claim about a whole human. This slice is a claim about
glucose in five organs. The registry is where the difference is written down,
so that the gap between vision and implementation is a documented fact rather
than something a reader has to infer from what is missing.
"""

from __future__ import annotations

from enum import Enum

from pydantic import BaseModel, ConfigDict, Field, model_validator

from backend.simulation.coupling.engine import CouplingEngine

__all__ = [
    "REQUIRES_LABEL",
    "CoverageEntry",
    "EvidenceTier",
    "unvalidated_components",
]


class EvidenceTier(str, Enum):
    """How much evidence stands behind a component."""

    #: Reproduces a published model to a stated tolerance, demonstrably.
    REPRODUCED = "reproduced"
    #: Uses parameters from a source, not independently calibrated here.
    PUBLISHED_PARAMETERS = "published parameters"
    #: Fitted to data by this project.
    CALIBRATED = "calibrated"
    #: Learned from data by a model whose form is not mechanistic.
    LEARNED = "learned"
    #: Structurally plausible, quantitatively unsupported.
    UNVALIDATED = "unvalidated"
    #: Named in the vision, absent from the code.
    NOT_IMPLEMENTED = "not implemented"


#: Tiers whose presence in a run must be stated in that run's output. A
#: prediction resting on these is not a prediction a reader should act on
#: without knowing.
REQUIRES_LABEL: frozenset[EvidenceTier] = frozenset(
    {EvidenceTier.UNVALIDATED, EvidenceTier.LEARNED}
)


class CoverageEntry(BaseModel):
    """One component's standing."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    component: str = Field(min_length=1)
    tier: EvidenceTier
    citation: str | None
    notes: str = Field(min_length=1)
    #: Engine module names this entry covers, so a run can be inspected.
    modules: list[str] = []

    @model_validator(mode="after")
    def _absent_components_cite_nothing(self) -> CoverageEntry:
        if self.tier is EvidenceTier.NOT_IMPLEMENTED:
            if self.citation is not None:
                raise ValueError(
                    f"{self.component!r} is not implemented, so it cannot have "
                    f"a citation: there is no code for a source to describe."
                )
            if self.modules:
                raise ValueError(
                    f"{self.component!r} is not implemented but names modules "
                    f"{self.modules}. One of the two is wrong."
                )
        if self.tier is EvidenceTier.REPRODUCED and not self.citation:
            raise ValueError(
                f"{self.component!r} claims to reproduce something, but names "
                f"nothing it reproduces."
            )
        return self


def unvalidated_components(engine: CouplingEngine) -> list[str]:
    """Components in this engine whose presence an output must declare."""
    from backend.registry.entries import REGISTRY

    present = set(engine.evaluation_order())
    return sorted(
        f"{entry.component} (tier: {entry.tier.value})"
        for entry in REGISTRY
        if entry.tier in REQUIRES_LABEL and present.intersection(entry.modules)
    )
