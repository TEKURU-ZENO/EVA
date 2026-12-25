"""Type 2 diabetes as an explicit, labelled perturbation.

**This is not a published parameter set, and must never be presented as one.**

The plan's first step was to check the source. Two checks were made and both
came back empty:

* The source paper's type 2 diabetes section could not be read -- the paper is
  paywalled and was unavailable throughout this work (ledger Ruling 26), so any
  parameter table taken from it would have been written from memory, which this
  project's constraints forbid outright.
* BioModels curates exactly one model from this work, `BIOMD0000000379`, the
  normal subject. A search of the repository returns no diabetic variant, so
  there is no machine-readable set to transcribe either.

So the second branch of the plan's instruction applies: the disease is
implemented as an explicit perturbation of insulin sensitivity and beta-cell
responsivity, tiered `perturbation, not a sourced parameter set`. The
*directions* are standard pathophysiology -- peripheral and hepatic insulin
sensitivity fall, beta-cell responsivity falls. The *magnitudes* are a
deliberate round choice of this project's and are marked unsourced
individually, so that `is_unsourced` answers honestly per parameter and no
perturbed value inherits the published set's citation.

**What the chosen magnitudes actually produce.** Halving all four gives a
fasting plasma glucose of 100.9 mg/dL against the normal subject's 94.9, and a
post-meal peak of 201.0 mg/dL at 117 minutes against 163.9 at 70. Clinically
that is impaired glucose tolerance with a two-hour value in the diabetic range,
not frank fasting hyperglycaemia -- the fasting figure sits well below the
126 mg/dL diagnostic threshold. The scenario is named for the mechanism it
perturbs, and the phenotype it produces is milder than its name suggests.

It does cross the renal threshold (plasma glucose mass peaks at 378 mg/kg
against k_e2 = 339), so this is the scenario in which EVA's kidney does
something the curated SBML cannot, as predicted in ledger Ruling 27.

What this scenario supports: showing the qualitative shape of the disease and
exercising the machinery on a non-baseline subject. What it does not support:
any quantitative claim about a diabetic patient.
"""

from __future__ import annotations

from typing import Literal

from pydantic import BaseModel, ConfigDict, Field

from backend.digital_human.state.schema import ParameterSet
from backend.simulation.parameters.sets import NORMAL_SUBJECT

__all__ = ["T2D_PARAMETERS", "T2D_SPEC", "DiseaseSpec", "apply_t2d"]

#: The tiers a disease specification may claim. `published parameters` is
#: reserved for a set transcribed from a source; nothing may claim it without
#: one.
EvidenceTier = Literal[
    "published parameters",
    "perturbation, not a sourced parameter set",
]

#: How much each affected parameter is reduced. Round numbers, chosen rather
#: than fitted, and that is the point: a fitted-looking value invites the
#: reader to believe it came from data.
_HALVED = 0.5


class DiseaseSpec(BaseModel):
    """A named departure from a subject's parameter set."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    name: str
    mechanism: str = Field(min_length=1)
    changed_parameters: dict[str, float]
    evidence_tier: EvidenceTier

    def apply(self, base: ParameterSet) -> ParameterSet:
        """Return `base` with this disease's changes, marked unsourced.

        Raises rather than adding a parameter the model does not have: a
        mistyped name would otherwise create a value nothing reads, and the
        scenario would silently be the baseline.
        """
        unknown = sorted(set(self.changed_parameters) - set(base.values))
        if unknown:
            raise KeyError(
                f"disease {self.name!r} changes parameter(s) the model does "
                f"not have: {unknown}. Check the spelling against "
                f"{sorted(base.values)}."
            )

        sourced = self.evidence_tier == "published parameters"
        return ParameterSet(
            values={**base.values, **self.changed_parameters},
            units=dict(base.units),
            citation=(
                base.citation
                if sourced
                else (
                    f"{base.citation}. The parameters changed by "
                    f"{self.name!r} are NOT covered by that citation and are "
                    f"listed in `unsourced`: {sorted(self.changed_parameters)}"
                )
            ),
            unsourced=(
                list(base.unsourced)
                if sourced
                else sorted(set(base.unsourced) | set(self.changed_parameters))
            ),
        )


T2D_SPEC = DiseaseSpec(
    name="type-2-diabetes",
    mechanism=(
        "Peripheral insulin sensitivity, hepatic insulin sensitivity and "
        "beta-cell responsivity are each halved. V_mX reduces insulin-dependent "
        "glucose uptake, k_p3 weakens insulin's suppression of endogenous "
        "glucose production, and beta and K reduce the static and dynamic "
        "components of insulin secretion respectively. Directions are standard "
        "pathophysiology; magnitudes are this project's choice, not a "
        "measurement."
    ),
    changed_parameters={
        "V_mX": NORMAL_SUBJECT.require("V_mX") * _HALVED,
        "k_p3": NORMAL_SUBJECT.require("k_p3") * _HALVED,
        "beta": NORMAL_SUBJECT.require("beta") * _HALVED,
        "K": NORMAL_SUBJECT.require("K") * _HALVED,
    },
    evidence_tier="perturbation, not a sourced parameter set",
)


def apply_t2d(base: ParameterSet) -> ParameterSet:
    """Apply the type 2 diabetes perturbation to a parameter set."""
    return T2D_SPEC.apply(base)


#: The normal subject with the type 2 diabetes perturbation applied.
T2D_PARAMETERS: ParameterSet = apply_t2d(NORMAL_SUBJECT)
