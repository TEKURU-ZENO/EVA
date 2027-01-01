"""Endogenous glucose production and hepatic insulin extraction.

The liver does two things in this model. It produces glucose at a rate
suppressed by glucose itself and by insulin -- the insulin signal reaching it
through two cascaded first-order lags, which is what makes production fall
slowly after a meal rather than instantly. And it extracts insulin from the
portal circulation, at a fraction that depends on how hard the pancreas is
currently secreting.

That second dependency looks like it needs the pancreas's secretion rate as a
signal, and an earlier version took it that way -- which deadlocked. The
pancreas needs the rate of change of plasma glucose, which the liver's glucose
production contributes to, so liver-waits-for-pancreas-waits-for-liver. The
cycle is real at module granularity and absent in the mathematics: the liver's
*glucose* output does not depend on secretion, only its *insulin* output does.

Rather than split one organ into two modules to express that, the liver
computes secretion from the portal insulin pool it already reads --
`S = gamma * I_po`, which is the published definition of secretion, not a
re-derivation of it. `gamma` comes from the subject's parameter set, where the
merge keeps the pancreas's copy and this one identical. See ledger Ruling 42.

**Provenance.** Transcribed from the committed
`models/published/BIOMD0000000379.xml`, by rule name:

    assignment EGP               ->  _compute, production
    rate rule  I_1               ->  _compute, dI_1
    rate rule  I_d               ->  _compute, dI_d
    assignment S                 ->  _compute, secretion
    assignment HE                ->  _compute, extraction_fraction
    assignment m_3               ->  _compute, extraction_rate
    rate rule  I_l (m_3 term)    ->  _compute, fluxes["liver_insulin"]

Two departures from the curated file, both deliberate:

* EGP is clamped at zero. The SBML's rule can go negative; the paper
  constrains it. The baseline never approaches zero (EGP ranges 0.628..1.879),
  so this changes no number the equivalence test compares, but it makes the
  clamp available to scenarios that do reach it. Note that the clamp makes EGP
  non-smooth, which can slow a stiff solver where it activates. Ledger
  Ruling 34.
* `m_1`, the insulin subsystem's liver-to-plasma transfer rate, appears both
  here and in `InsulinDistribution`, because this module's extraction formula
  references it. The two are not allowed to drift: `NORMAL_SUBJECT` is built by
  merging every module's set with a conflict check, so a disagreement is a
  failure at import rather than a silent divergence. Reading it from the other
  module's constant instead, as an earlier version did, would have made a
  scenario override of `m_1` apply to one module and not the other -- see
  ledger Ruling 41.

Paper equation numbers are deliberately absent; see `gut.py` and ledger
Ruling 26.

Model: Dalla Man, Rizza & Cobelli (2007), IEEE Trans. Biomed. Eng.
54(10):1740-1749, as encoded in BioModels BIOMD0000000379.
"""

from __future__ import annotations

from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.organs.circulatory.distribution import PLASMA_INSULIN_CONCENTRATION
from backend.simulation.core.capability import Capability
from backend.simulation.core.conservation import ConservedQuantity
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.core.evidence import EvidenceTier

__all__ = ["LIVER_PARAMETERS", "PANCREATIC_SECRETION", "Liver"]

#: The pancreas's secretion-rate signal, named here because the liver is its
#: first consumer; the pancreas imports this name rather than defining a
#: second one.
PANCREATIC_SECRETION = "pancreatic_secretion"

_CITATION = (
    "Dalla Man, Rizza & Cobelli (2007), IEEE Trans. Biomed. Eng. "
    "54(10):1740-1749, as encoded in BioModels BIOMD0000000379 "
    "(SHA-256 pinned in models/published/manifest.json)"
)

LIVER_PARAMETERS = ParameterSet(
    values={
        "k_p1": 2.7,
        "k_p2": 0.0021,
        "k_p3": 0.009,
        "k_p4": 0.0618,
        "gamma": 0.5,
        "k_i": 0.0079,
        "m_1": 0.19,
        "m_5": 0.0304,
        "m_6": 0.6471,
    },
    units={
        "k_p1": "mg/kg/min",
        "k_p2": "1/min",
        "k_p3": "mg/kg/min per pmol/L",
        "k_p4": "mg/kg/min per pmol/kg",
        "gamma": "1/min",
        "k_i": "1/min",
        "m_1": "1/min",
        "m_5": "min/kg per pmol",
        "m_6": "dimensionless",
    },
    citation=_CITATION,
)


class Liver(OrganSimulator):
    """Glucose production and insulin extraction."""

    name = "liver"

    def capabilities(self) -> frozenset[Capability]:
        return frozenset({Capability.CONSERVATION})

    def conserved_quantities(self) -> tuple[ConservedQuantity, ...]:
        """Endogenous glucose production, the other way glucose enters."""
        return (
            ConservedQuantity(
                name="glucose",
                pools=frozenset(()),
                produces=frozenset({"egp"}),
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

    def __init__(
        self,
        suppression_signal: str | None = None,
        nefa_signal: str | None = None,
        nefa_coefficient: float = 0.0,
    ) -> None:
        """`suppression_signal`, if given, names a signal carrying a
        fractional reduction of endogenous glucose production.

        It is optional so that the baseline liver's declared interface is
        exactly what it was before any drug existed: an untreated subject
        requires no pharmacology signal, and the equivalence test still sees
        the published model.

        `nefa_signal` names the delayed fatty-acid signal adipose tissue
        publishes, and `nefa_coefficient` the gain it enters production
        with. Sips 2015 writes endogenous glucose production as Dalla Man's
        expression plus `parameter_3 * species_5`, so a fatty-acid load
        raises hepatic glucose output: this is the adipose-to-liver arm
        WP-09 asks for. It is optional for the same reason the suppression
        signal is -- with it left out this organ is the published Dalla Man
        liver, and Reference Experiment 001 still sees that model.
        """
        self._suppression_signal = suppression_signal
        self._nefa_signal = nefa_signal
        self._nefa_coefficient = float(nefa_coefficient)
        self._outputs: dict[str, float] = {
            "egp": 0.0,
            "hepatic_extraction": 0.0,
            "m_3": 0.0,
        }

    # -- interface ---------------------------------------------------------

    def required_pools(self) -> frozenset[str]:
        return frozenset({"plasma_glucose", "portal_insulin", "liver_insulin"})

    def contributed_pools(self) -> frozenset[str]:
        return frozenset({"plasma_glucose", "liver_insulin"})

    def required_signals(self) -> frozenset[str]:
        signals = {PLASMA_INSULIN_CONCENTRATION}
        if self._suppression_signal is not None:
            signals.add(self._suppression_signal)
        if self._nefa_signal is not None:
            signals.add(self._nefa_signal)
        return frozenset(signals)

    def required_signal_units(self) -> dict[str, str]:
        """Only the insulin concentration.

        The suppression signal is supplied by whatever drug model is wired
        in, and its unit is that model's to state. Declaring one here would
        be this module guessing on another's behalf, which is the mismatch
        the check exists to find.
        """
        units = {PLASMA_INSULIN_CONCENTRATION: "pmol/L"}
        if self._nefa_signal is not None:
            # The deposit declares no unit for the fatty-acid signal, and
            # adipose tissue publishes it as dimensionless for that reason.
            # Declaring anything else here would fail the boundary check on
            # a disagreement this module invented.
            units[self._nefa_signal] = "dimensionless"
        return units

    def initial_state(self) -> OrganState:
        """The two insulin delay stages, at the published basal insulin."""
        basal = 25.0
        return OrganState(
            variables={"I_1": basal, "I_d": basal},
            units={"I_1": "pmol/L", "I_d": "pmol/L"},
        )

    # -- equations ---------------------------------------------------------

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        parameters = self.parameters
        k_p1 = parameters.require("k_p1")
        k_p2 = parameters.require("k_p2")
        k_p3 = parameters.require("k_p3")
        k_p4 = parameters.require("k_p4")
        k_i = parameters.require("k_i")
        gamma = parameters.require("gamma")
        m_5 = parameters.require("m_5")
        m_6 = parameters.require("m_6")
        m_1 = parameters.require("m_1")

        plasma_glucose = inputs["plasma_glucose"]
        portal_insulin = inputs["portal_insulin"]
        liver_insulin = inputs["liver_insulin"]
        insulin = signals[PLASMA_INSULIN_CONCENTRATION]

        # The published definition of secretion, from the pool this module
        # already reads. Taking it as a signal from the pancreas would make
        # the two modules deadlock; see the note above.
        secretion = gamma * portal_insulin

        delay_1 = state.variables["I_1"]
        delayed_insulin = state.variables["I_d"]

        fatty_acid_drive = (
            self._nefa_coefficient * signals[self._nefa_signal]
            if self._nefa_signal is not None
            else 0.0
        )
        production = max(
            0.0,
            k_p1
            - k_p2 * plasma_glucose
            - k_p3 * delayed_insulin
            - k_p4 * portal_insulin
            + fatty_acid_drive,
        )

        extraction_fraction = -m_5 * secretion + m_6
        if not 0.0 < extraction_fraction < 1.0:
            raise ValueError(
                f"{self.name}: hepatic extraction fraction is "
                f"{extraction_fraction}, outside (0, 1), at a secretion rate "
                f"of {secretion}. The published rate m_3 = HE * m_1 / (1 - HE) "
                f"is undefined there, so this is refused rather than returned "
                f"as a number."
            )
        extraction_rate = extraction_fraction * m_1 / (1 - extraction_fraction)

        if self._suppression_signal is not None:
            suppression = signals[self._suppression_signal]
            if not 0.0 <= suppression <= 1.0:
                raise ValueError(
                    f"{self.name}: EGP suppression is {suppression}, outside "
                    f"[0, 1]. A fraction above one would make production "
                    f"negative; below zero it would be a drug that increases "
                    f"it, which is not what this signal means."
                )
            production *= 1.0 - suppression

        self._outputs = {
            "egp": production,
            "hepatic_extraction": extraction_fraction,
            "m_3": extraction_rate,
        }

        return OrganDerivatives(
            derivatives={
                "I_1": -k_i * (delay_1 - insulin),
                "I_d": -k_i * (delayed_insulin - delay_1),
            },
            fluxes={
                "plasma_glucose": production,
                "liver_insulin": -extraction_rate * liver_insulin,
            },
        )

    # -- reporting ---------------------------------------------------------

    def get_outputs(self) -> Mapping[str, float]:
        """Endogenous glucose production and the extraction it also performs.

        Values from the most recent `step`; zero before the first one.
        `egp` is read by the balance check and by the drug model.
        """
        return dict(self._outputs)

    def validate(self) -> None:
        if self.parameters.require("k_i") <= 0.0:
            raise ValueError(
                "the insulin delay rate k_i must be positive; a zero rate "
                "freezes the delayed signal at its initial value forever"
            )
