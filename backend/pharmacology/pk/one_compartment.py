"""One-compartment pharmacokinetics with first-order absorption.

A depot compartment absorbs into a central one, which eliminates. For a single
dose placed in the depot at time zero this has the closed-form Bateman
solution, which the tests check against to 1e-8 -- the model reproduces its own
analytic form, which is a statement about the implementation and not about any
drug.

**Unvalidated.** `ILLUSTRATIVE_PK_PARAMETERS` are round numbers chosen to give
a plausible once-or-twice-daily shape. They are not metformin's measured
pharmacokinetics, they are not fitted to anything, and every one of them is
marked unsourced. Any output depending on this module must say so.
"""

from __future__ import annotations

from collections.abc import Mapping

from pydantic import BaseModel, ConfigDict, Field, model_validator

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.pharmacology.intervention import METFORMIN_PD_COMPONENT
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator

__all__ = ["ILLUSTRATIVE_PK_PARAMETERS", "Dose", "OneCompartmentPK"]

#: Placeholder pharmacokinetics. Every value is unsourced, deliberately round,
#: and chosen for shape rather than taken from a measurement.
ILLUSTRATIVE_PK_PARAMETERS = ParameterSet(
    values={"k_a": 0.01, "k_e": 0.002, "V_d": 100.0, "F": 0.5},
    units={"k_a": "1/min", "k_e": "1/min", "V_d": "L", "F": "dimensionless"},
    unsourced=["k_a", "k_e", "V_d", "F"],
)


class Dose(BaseModel):
    """One administration of a drug."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    time_min: float = Field(ge=0.0)
    dose_mg: float = Field(gt=0.0)
    infusion_min: float = Field(default=0.0, ge=0.0)

    @model_validator(mode="after")
    def _instantaneous_doses_start_at_zero(self) -> Dose:
        if self.infusion_min == 0.0 and self.time_min > 0.0:
            raise ValueError(
                f"a dose with infusion_min == 0 enters as an initial "
                f"condition, so it cannot be given at {self.time_min} min. "
                f"Give it a short infusion window, or move it to 0."
            )
        return self


class OneCompartmentPK(OrganSimulator):
    """Depot absorption into a central compartment, with elimination.

    Publishes the fractional effect of the drug as a signal, so an organ
    consuming it needs no knowledge of pharmacology -- the same mechanism the
    liver already uses for the plasma insulin concentration.
    """

    name = "pharmacokinetics"

    def __init__(
        self,
        doses: list[Dose],
        *,
        e_max: float = 0.4,
        ec50: float = 2.0,
        signal: str = METFORMIN_PD_COMPONENT,
    ):
        if not doses:
            raise ValueError("a pharmacokinetic model with no doses simulates nothing")
        self.doses = list(doses)
        self.e_max = e_max
        self.ec50 = ec50
        self._signal = signal
        self._outputs: dict[str, float] = {"concentration": 0.0, "effect": 0.0}

    # -- interface ---------------------------------------------------------

    def required_pools(self) -> frozenset[str]:
        return frozenset()

    def contributed_pools(self) -> frozenset[str]:
        """The drug acts through a signal, not by moving a blood pool."""
        return frozenset()

    def provided_signals(self) -> frozenset[str]:
        return frozenset({self._signal})

    def non_negative_state(self) -> frozenset[str]:
        """Both compartments hold drug mass."""
        return frozenset({"depot", "central"})

    def breakpoints(self) -> tuple[float, ...]:
        """When each infusion starts and stops."""
        edges: list[float] = []
        for dose in self.doses:
            if dose.infusion_min > 0.0:
                edges.append(dose.time_min)
                edges.append(dose.time_min + dose.infusion_min)
        return tuple(sorted(set(edges)))

    def initial_state(self) -> OrganState:
        """Doses given at time zero are the depot's initial condition."""
        at_zero = (
            sum(
                dose.dose_mg * self.parameters.require("F")
                for dose in self.doses
                if dose.infusion_min == 0.0 and dose.time_min == 0.0
            )
            if self._has_parameters()
            else 0.0
        )
        return OrganState(
            variables={"depot": at_zero, "central": 0.0},
            units={"depot": "mg", "central": "mg"},
        )

    def _has_parameters(self) -> bool:
        try:
            _ = self.parameters  # the access itself is the test
        except (AttributeError, RuntimeError):
            return False
        return True

    # -- equations ---------------------------------------------------------

    def _administration_rate(self, t: float) -> float:
        """Bioavailable drug entering the depot per minute at time `t`."""
        bioavailability = self.parameters.require("F")
        rate = 0.0
        for dose in self.doses:
            if dose.infusion_min == 0.0:
                continue
            if dose.time_min <= t < dose.time_min + dose.infusion_min:
                rate += bioavailability * dose.dose_mg / dose.infusion_min
        return rate

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        from backend.pharmacology.pd.emax import emax_effect

        parameters = self.parameters
        k_a = parameters.require("k_a")
        k_e = parameters.require("k_e")
        v_d = parameters.require("V_d")

        depot = state.variables["depot"]
        central = state.variables["central"]

        concentration = max(0.0, central) / v_d
        effect = emax_effect(concentration, self.e_max, self.ec50)
        self._outputs = {"concentration": concentration, "effect": effect}

        return OrganDerivatives(
            derivatives={
                "depot": -k_a * depot + self._administration_rate(t),
                "central": k_a * depot - k_e * central,
            },
            signals={self._signal: effect},
        )

    # -- reporting ---------------------------------------------------------

    def get_outputs(self) -> Mapping[str, float]:
        """Central concentration and the fractional effect it produces."""
        return dict(self._outputs)

    def validate(self) -> None:
        if self.parameters.require("k_a") == self.parameters.require("k_e"):
            raise ValueError(
                "absorption and elimination rates are equal, where the "
                "closed-form solution is degenerate; the simulation is still "
                "correct but the analytic comparison is not available"
            )
