"""Gastro-intestinal glucose absorption.

Three compartments carry an oral glucose load from the stomach to plasma:
solid stomach (`Q_sto1`), liquid stomach (`Q_sto2`) and gut (`Q_gut`). Gastric
emptying is nonlinear -- the rate falls to a minimum while the stomach is
partly full and recovers as it empties -- which is what gives the measured
glucose curve its shape.

**Provenance.** Every equation and parameter below is transcribed from the
committed `models/published/BIOMD0000000379.xml`, by rule name:

    rate rule  Q_sto1   ->  _compute, dQ_sto1
    rate rule  Q_sto2   ->  _compute, dQ_sto2
    rate rule  Q_gut    ->  _compute, dQ_gut
    assignment Q_sto    ->  _compute, stomach
    assignment k_empt   ->  _emptying_rate
    assignment aa, cc   ->  _emptying_rate
    assignment Ra       ->  _compute, appearance

The plan asked for the paper's equation numbers here. They are deliberately
absent: the paper is paywalled and was not available, so writing equation
numbers would mean writing them from memory -- exactly what this project's
constraints forbid. The SBML rule names above are the real provenance. See
`models/published/manifest.json` (`paper_cross_check`) and ledger Ruling 26.

Model: Dalla Man, Rizza & Cobelli (2007), "Meal Simulation Model of the
Glucose-Insulin System", IEEE Trans. Biomed. Eng. 54(10):1740-1749, as encoded
in BioModels BIOMD0000000379.
"""

from __future__ import annotations

import math
from collections.abc import Mapping

from pydantic import BaseModel, ConfigDict, Field, model_validator

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.simulation.core.capability import Capability
from backend.simulation.core.conservation import ConservedQuantity
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.core.evidence import EvidenceTier

__all__ = ["GUT_PARAMETERS", "Gut", "Meal"]

_CITATION = (
    "Dalla Man, Rizza & Cobelli (2007), IEEE Trans. Biomed. Eng. "
    "54(10):1740-1749, as encoded in BioModels BIOMD0000000379 "
    "(SHA-256 pinned in models/published/manifest.json)"
)

#: Parameters of the gastro-intestinal subsystem, transcribed from the SBML's
#: global parameter list. `BW` is a subject property rather than a gut
#: property, but the appearance rule divides by it, so it travels with them.
GUT_PARAMETERS = ParameterSet(
    values={
        "k_gri": 0.0558,
        "k_min": 0.008,
        "k_max": 0.0558,
        "k_abs": 0.057,
        "f": 0.9,
        "b": 0.82,
        "d": 0.01,
        "BW": 78.0,
    },
    units={
        "k_gri": "1/min",
        "k_min": "1/min",
        "k_max": "1/min",
        "k_abs": "1/min",
        "f": "dimensionless",
        "b": "dimensionless",
        "d": "dimensionless",
        "BW": "kg",
    },
    citation=_CITATION,
)


class Meal(BaseModel):
    """An oral glucose load.

    `start_min` and `duration_min` are EVA's own extension: the reference model
    has no ingestion rate at all, only an initial condition placing the whole
    dose in the solid stomach. A meal with `duration_min == 0` reproduces that
    exactly, and the equivalence test depends on it. A spread-out meal is a
    structural departure from the published model and is not validated by it --
    note also that the emptying rate's shape parameters are scaled by the full
    dose, so a dose that never sits in the stomach at once makes that scaling
    mean something the paper did not calibrate.
    """

    model_config = ConfigDict(extra="forbid", frozen=True)

    dose_mg: float = Field(ge=0.0)
    start_min: float = Field(default=0.0, ge=0.0)
    duration_min: float = Field(default=0.0, ge=0.0)

    @model_validator(mode="after")
    def _instantaneous_meals_start_at_zero(self) -> Meal:
        if self.duration_min == 0.0 and self.start_min > 0.0:
            raise ValueError(
                "a meal with duration_min == 0 arrives as an initial "
                "condition, so it cannot start at "
                f"{self.start_min} min. Give it a duration, or start it at 0."
            )
        return self

    @property
    def is_instantaneous(self) -> bool:
        return self.duration_min == 0.0


class Gut(OrganSimulator):
    """Ingestion, gastric emptying and intestinal absorption."""

    name = "gut"

    def capabilities(self) -> frozenset[Capability]:
        return frozenset({Capability.CONSERVATION})

    def conserved_quantities(self) -> tuple[ConservedQuantity, ...]:
        """Glucose entering the system from a meal, as rate of appearance.

        The gut's own compartments hold glucose on its way in, but they are
        the module's state and not shared pools, so they are not where the
        system stores glucose: `Ra` is the moment it arrives."""
        return (
            ConservedQuantity(
                name="glucose",
                pools=frozenset(()),
                produces=frozenset({"Ra"}),
                disposes=frozenset(()),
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

    def __init__(self, meal: Meal):
        self.meal = meal
        self._outputs: dict[str, float] = {"Ra": 0.0, "Q_sto": 0.0, "k_empt": 0.0}

    # -- interface ---------------------------------------------------------

    def required_pools(self) -> frozenset[str]:
        """Absorption is driven by the meal, not by what is already in blood."""
        return frozenset()

    def contributed_pools(self) -> frozenset[str]:
        return frozenset({"plasma_glucose"})

    def non_negative_state(self) -> frozenset[str]:
        """All three compartments hold glucose mass."""
        return frozenset({"Q_sto1", "Q_sto2", "Q_gut"})

    def breakpoints(self) -> tuple[float, ...]:
        """When ingestion starts and stops.

        Found while testing repeated drug dosing: an adaptive solver skips a
        narrow rectangular input entirely and still reports success. The same
        bug was latent here for any meal with a duration. See ledger Rulings 50
        and 57.
        """
        if self.meal.is_instantaneous:
            return ()
        return (
            self.meal.start_min,
            self.meal.start_min + self.meal.duration_min,
        )

    def initial_state(self) -> OrganState:
        solid = self.meal.dose_mg if self.meal.is_instantaneous else 0.0
        return OrganState(
            variables={"Q_sto1": solid, "Q_sto2": 0.0, "Q_gut": 0.0},
            units={"Q_sto1": "mg", "Q_sto2": "mg", "Q_gut": "mg"},
        )

    # -- equations ---------------------------------------------------------

    def _emptying_rate(self, stomach: float) -> float:
        """Gastric emptying rate `k_empt`, from the SBML assignment rule.

        Falls from its maximum to `k_min` while the stomach is partly full,
        then recovers: the two tanh terms are the fall and the recovery.
        """
        parameters = self.parameters
        k_min = parameters.require("k_min")
        k_max = parameters.require("k_max")
        b = parameters.require("b")
        d = parameters.require("d")
        dose = self.meal.dose_mg

        if dose == 0.0:
            # aa and cc are scaled by the dose, so an empty meal divides by
            # zero in the published formula. Nothing is emptying either way;
            # k_min is returned so the rule stays finite and the caller's
            # zero stomach contents carry the physics.
            return k_min

        aa = 5 / 2 / (1 - b) / dose
        cc = 5 / 2 / d / dose
        return k_min + ((k_max - k_min) / 2) * (
            (
                math.tanh(aa * (stomach - b * dose))
                - math.tanh(cc * (stomach - d * dose))
            )
            + 2
        )

    def _ingestion_rate(self, t: float) -> float:
        """Rate glucose enters the solid stomach. Zero for a published meal."""
        if self.meal.is_instantaneous:
            return 0.0
        if self.meal.start_min <= t < self.meal.start_min + self.meal.duration_min:
            return self.meal.dose_mg / self.meal.duration_min
        return 0.0

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        parameters = self.parameters
        k_gri = parameters.require("k_gri")
        k_abs = parameters.require("k_abs")
        f = parameters.require("f")
        body_weight = parameters.require("BW")

        q_sto1 = state.variables["Q_sto1"]
        q_sto2 = state.variables["Q_sto2"]
        q_gut = state.variables["Q_gut"]

        stomach = q_sto1 + q_sto2
        k_empt = self._emptying_rate(stomach)
        appearance = f * k_abs * q_gut / body_weight

        self._outputs = {"Ra": appearance, "Q_sto": stomach, "k_empt": k_empt}

        return OrganDerivatives(
            derivatives={
                "Q_sto1": -k_gri * q_sto1 + self._ingestion_rate(t),
                "Q_sto2": -k_empt * q_sto2 + k_gri * q_sto1,
                "Q_gut": -k_abs * q_gut + k_empt * q_sto2,
            },
            fluxes={"plasma_glucose": appearance},
        )

    # -- reporting ---------------------------------------------------------

    def get_outputs(self) -> Mapping[str, float]:
        """Rate of appearance, stomach contents and emptying rate.

        These are the values from the most recent `step`; before the first one
        they are zero.
        """
        return dict(self._outputs)

    def validate(self) -> None:
        if self.meal.dose_mg < 0.0:
            raise ValueError("a meal cannot have a negative dose")
