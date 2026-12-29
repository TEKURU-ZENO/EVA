"""Renal glucose excretion.

Below a threshold the kidney reabsorbs all filtered glucose and none appears
in urine. Above it, excretion rises linearly with the excess. In a subject with
normal glucose tolerance the threshold is never reached, which is why this
module contributes exactly zero to the reference simulation.

**Provenance.** The curated SBML hardcodes `E = 0` and references neither of
its own declared parameters `k_e1` and `k_e2`. The threshold form below is the
paper's, using those two parameters -- the strongest available evidence of what
the dropped rule was, since a file does not declare a rate and a threshold for
a quantity it believes to be identically zero. The manifest records this as a
discrepancy, with the measurement showing the baseline never crosses the
threshold (plasma glucose mass peaks at 308.216 mg/kg against k_e2 = 339.0), so
EVA and the reference agree on the baseline to the last digit.

Scenarios that *do* cross it -- severe hyperglycaemia -- will diverge from this
SBML, correctly. See ledger Ruling 27.

Paper equation numbers are deliberately absent; see `gut.py` and ledger
Ruling 26.

Model: Dalla Man, Rizza & Cobelli (2007), IEEE Trans. Biomed. Eng.
54(10):1740-1749, as encoded in BioModels BIOMD0000000379.
"""

from __future__ import annotations

from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.simulation.core.capability import Capability
from backend.simulation.core.conservation import ConservedQuantity
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.core.evidence import EvidenceTier

__all__ = ["KIDNEY_PARAMETERS", "Kidney"]

_CITATION = (
    "Dalla Man, Rizza & Cobelli (2007), IEEE Trans. Biomed. Eng. "
    "54(10):1740-1749. The threshold form is the paper's; the curated "
    "BIOMD0000000379 declares k_e1 and k_e2 but references neither "
    "(see models/published/manifest.json, discrepancies)"
)

KIDNEY_PARAMETERS = ParameterSet(
    values={"k_e1": 0.0005, "k_e2": 339.0},
    units={"k_e1": "1/min", "k_e2": "mg/kg"},
    citation=_CITATION,
)


class Kidney(OrganSimulator):
    """Glucose excretion above the renal reabsorption threshold."""

    name = "kidney"

    def capabilities(self) -> frozenset[Capability]:
        return frozenset({Capability.CONSERVATION})

    def conserved_quantities(self) -> tuple[ConservedQuantity, ...]:
        """Glucose leaving in urine, above the reabsorption threshold."""
        return (
            ConservedQuantity(
                name="glucose",
                pools=frozenset(()),
                produces=frozenset(()),
                disposes=frozenset({"excretion"}),
            ),
        )

    def evidence(self) -> EvidenceTier:
        """Reproduced: these equations are the reference model's, partitioned.

        The claim is narrow and exact. The partitioned system reproduces the
        monolithic BIOMD0000000379 implementation to 1.7e-09 on plasma
        glucose; it has not been checked against the published paper, which
        was not obtainable. See research/literature/dalla_man_2007_review.md.
        """
        return EvidenceTier.REPRODUCED

    def __init__(self) -> None:
        self._outputs: dict[str, float] = {"excretion": 0.0}

    def required_pools(self) -> frozenset[str]:
        return frozenset({"plasma_glucose"})

    def contributed_pools(self) -> frozenset[str]:
        return frozenset({"plasma_glucose"})

    def initial_state(self) -> OrganState:
        """Excretion is an instantaneous function of plasma glucose."""
        return OrganState(variables={}, units={})

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        rate = self.parameters.require("k_e1")
        threshold = self.parameters.require("k_e2")
        plasma_glucose = inputs["plasma_glucose"]

        # max() rather than a branch: the rule is continuous at the threshold,
        # so the solver meets a kink rather than a jump.
        excretion = rate * max(0.0, plasma_glucose - threshold)
        self._outputs = {"excretion": excretion}

        return OrganDerivatives(derivatives={}, fluxes={"plasma_glucose": -excretion})

    def get_outputs(self) -> Mapping[str, float]:
        """Renal excretion rate, from the most recent `step`."""
        return dict(self._outputs)

    def validate(self) -> None:
        if self.parameters.require("k_e2") <= 0.0:
            raise ValueError(
                "the renal threshold k_e2 must be positive; at or below zero "
                "the kidney excretes glucose at every concentration"
            )
