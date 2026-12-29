"""How much evidence stands behind a piece of this model.

The tier lives here, below both the registry and the organ contract, because
both need it and neither may depend on the other: `backend.registry.coverage`
imports the coupling engine in order to inspect an assembled system, and the
engine imports the contract, so a tier defined in the registry could not also
be declared by a module. See ledger Ruling 61.
"""

from __future__ import annotations

from enum import Enum

__all__ = ["REQUIRES_LABEL", "EvidenceTier"]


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
