"""Evidence tiers, and what a run has to admit about itself.

EVA's design is a claim about a whole human. This slice is a claim about
glucose in five organs. The registry is where the difference is written down,
so that the gap between vision and implementation is a documented fact rather
than something a reader has to infer from what is missing.
"""

from __future__ import annotations

from pydantic import BaseModel, ConfigDict, Field, model_validator

from backend.simulation.core.evidence import REQUIRES_LABEL, EvidenceTier
from backend.simulation.coupling.engine import CouplingEngine

#: `EvidenceTier` and `REQUIRES_LABEL` are re-exported, not defined here. They
#: moved to `backend.simulation.core.evidence`, below both this registry and
#: the organ contract, so that a module can declare its own tier without the
#: registry and the contract importing each other -- this module imports the
#: coupling engine in order to inspect an assembled system, and the engine
#: imports the contract. Callers that imported them from here keep working,
#: and the persisted string values are unchanged. See ledger Ruling 61.
__all__ = [
    "REQUIRES_LABEL",
    "CoverageEntry",
    "EvidenceTier",
    "conflicting_evidence",
    "unvalidated_components",
]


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
    """Components in this engine whose presence an output must declare.

    Two sources, because either alone leaves a hole. The registry names
    components that may be wider or narrower than one module -- a parameter
    set, a disease scenario. Each module also declares its own tier, which
    catches the module the registry never got an entry for: before contract
    V2 such a module contributed to a run and the run admitted nothing about
    it, because the registry was the only place anyone looked.
    """
    from backend.registry.entries import REGISTRY

    present = set(engine.evaluation_order())
    labelled = sorted(
        f"{entry.component} (tier: {entry.tier.value})"
        for entry in REGISTRY
        if entry.tier in REQUIRES_LABEL and present.intersection(entry.modules)
    )

    covered = {module for entry in REGISTRY for module in entry.modules}
    for key in sorted(present):
        if key in covered:
            continue
        tier = engine.module(key).evidence()
        if tier in REQUIRES_LABEL:
            labelled.append(
                f"{key} (tier: {tier.value}, declared by the module; "
                f"no registry entry covers it)"
            )
    return labelled


def conflicting_evidence(engine: CouplingEngine) -> list[str]:
    """Modules whose declared tier contradicts the registry entry covering it.

    Two places record the same fact, so they can disagree. This is where the
    disagreement surfaces, rather than in whichever one a reader happens to
    open.
    """
    from backend.registry.entries import REGISTRY

    conflicts: list[str] = []
    for key in engine.evaluation_order():
        declared = engine.module(key).evidence()
        for entry in REGISTRY:
            if key in entry.modules and entry.tier is not declared:
                conflicts.append(
                    f"module {key!r} declares tier {declared.value!r} but the "
                    f"registry entry {entry.component!r} covering it says "
                    f"{entry.tier.value!r}"
                )
    return conflicts
