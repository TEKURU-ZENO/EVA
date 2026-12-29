"""Pancreatic beta-cell insulin secretion.

Secretion has two parts. A *static* part tracks the glucose level through a
slow provision signal, and a *dynamic* part responds to how fast glucose is
rising -- which is why a beta cell secretes hard at the start of a meal, before
glucose has peaked.

That dynamic part is the reason this module consumes `rate:plasma_glucose`. The
published rule for secretion into the portal vein contains the whole right-hand
side of the plasma glucose equation, which is the sum of every other module's
glucose flux. No shared pool carries a derivative, so the coupling engine
supplies it once every glucose contributor has evaluated. The pancreas
contributes no glucose itself, so there is no circularity. See ledger
Ruling 28.

**Provenance.** Transcribed from the committed
`models/published/BIOMD0000000379.xml`, by rule name:

    rate rule  Y                 ->  _compute, dY
    rate rule  I_po              ->  _compute, fluxes["portal_insulin"]
    assignment S                 ->  _compute, secretion
    assignment S_po              ->  _compute, secretion_into_portal
    rate rule  I_l (+S term)     ->  _compute, fluxes["liver_insulin"]

One departure from the curated file: the provision target is floored at
`-S_b`. The SBML declares `S_b_minus = -1.8` and never references it from any
rule, leaving the target unbounded below; the paper floors it there. This is
the third parameter in the file that is declared and unused (see also `k_e1`,
`k_e2` in the kidney), which is why the omissions are treated as defects in the
curated encoding rather than as the model. The baseline never reaches the
floor -- provision ranges -0.377..7.087 against a floor of -1.8 -- so no number
the equivalence test compares changes. Ledger Ruling 37.

`V_G` appears both here and in `GlucoseDistribution`, for the reason given in
`liver.py` for `m_1`: the merge into `NORMAL_SUBJECT` checks that they agree,
and reading another module's constant would break scenario overrides.

Paper equation numbers are deliberately absent; see `gut.py` and ledger
Ruling 26.

Model: Dalla Man, Rizza & Cobelli (2007), IEEE Trans. Biomed. Eng.
54(10):1740-1749, as encoded in BioModels BIOMD0000000379.
"""

from __future__ import annotations

from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.organs.circulatory.distribution import PLASMA_GLUCOSE_CONCENTRATION
from backend.organs.hepatic.liver import PANCREATIC_SECRETION
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.core.evidence import EvidenceTier
from backend.simulation.coupling.engine import RATE_PREFIX

__all__ = ["PANCREAS_PARAMETERS", "Pancreas"]

#: The engine-supplied signal carrying the summed derivative of plasma glucose.
GLUCOSE_RATE_SIGNAL = f"{RATE_PREFIX}plasma_glucose"

_CITATION = (
    "Dalla Man, Rizza & Cobelli (2007), IEEE Trans. Biomed. Eng. "
    "54(10):1740-1749, as encoded in BioModels BIOMD0000000379 "
    "(SHA-256 pinned in models/published/manifest.json)"
)

PANCREAS_PARAMETERS = ParameterSet(
    values={
        "gamma": 0.5,
        "alpha": 0.05,
        "beta": 0.11,
        "K": 2.3,
        "G_b": 95.0,
        "S_b": 1.8,
        "V_G": 1.88,
    },
    units={
        "gamma": "1/min",
        "alpha": "1/min",
        "beta": "pmol/kg/min per mg/dL",
        "K": "pmol/kg per mg/dL",
        "G_b": "mg/dL",
        "S_b": "pmol/kg/min",
        "V_G": "dL/kg",
    },
    citation=_CITATION,
)


class Pancreas(OrganSimulator):
    """Beta-cell secretion, static and dynamic."""

    name = "pancreas"

    def evidence(self) -> EvidenceTier:
        """Reproduced: these equations are the reference model's, partitioned.

        The claim is narrow and exact. The partitioned system reproduces the
        monolithic BIOMD0000000379 implementation to 1.7e-09 on plasma
        glucose; it has not been checked against the published paper, which
        was not obtainable. See research/literature/dalla_man_2007_review.md.
        """
        return EvidenceTier.REPRODUCED

    def __init__(self) -> None:
        self._outputs: dict[str, float] = {
            "secretion": 0.0,
            "secretion_into_portal": 0.0,
            "provision_target": 0.0,
        }

    # -- interface ---------------------------------------------------------

    def required_pools(self) -> frozenset[str]:
        return frozenset({"portal_insulin"})

    def contributed_pools(self) -> frozenset[str]:
        return frozenset({"portal_insulin", "liver_insulin"})

    def required_signals(self) -> frozenset[str]:
        return frozenset({PLASMA_GLUCOSE_CONCENTRATION, GLUCOSE_RATE_SIGNAL})

    def provided_signals(self) -> frozenset[str]:
        """The liver's insulin extraction depends on how hard this secretes."""
        return frozenset({PANCREATIC_SECRETION})

    def signal_units(self) -> dict[str, str]:
        return {PANCREATIC_SECRETION: "pmol/kg/min"}

    def required_signal_units(self) -> dict[str, str]:
        """Glucose as a concentration, and its pool's rate as a mass rate.

        The two are deliberately different: the beta cell's static term reads
        the concentration in mg/dL, and its dynamic term reads the derivative
        of the plasma glucose *mass* in mg/kg/min. Mixing them up is a bug
        the engine can now catch rather than one a reader has to spot.
        """
        return {
            PLASMA_GLUCOSE_CONCENTRATION: "mg/dL",
            GLUCOSE_RATE_SIGNAL: "mg/kg/min",
        }

    def initial_state(self) -> OrganState:
        """Provision starts at zero, as the published initial condition has it.

        Note this is not its basal target: at basal glucose the target is
        -0.035, so the reference model starts fractionally off its own
        quasi-steady state. That is the published condition and is transcribed
        rather than corrected.
        """
        return OrganState(variables={"Y": 0.0}, units={"Y": "pmol/kg/min"})

    # -- equations ---------------------------------------------------------

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        parameters = self.parameters
        gamma = parameters.require("gamma")
        alpha = parameters.require("alpha")
        beta = parameters.require("beta")
        gain = parameters.require("K")
        basal_glucose = parameters.require("G_b")
        basal_secretion = parameters.require("S_b")
        glucose_volume = parameters.require("V_G")

        portal_insulin = inputs["portal_insulin"]
        glucose = signals[PLASMA_GLUCOSE_CONCENTRATION]
        glucose_rate = signals[GLUCOSE_RATE_SIGNAL]
        provision = state.variables["Y"]

        # The provision target cannot fall below -S_b: at that floor the
        # static and basal terms cancel and secretion rests at zero, which is
        # what a beta cell does when glucose is low. Unbounded, it would drive
        # secretion negative.
        target = max(beta * (glucose - basal_glucose), -basal_secretion)

        secretion_into_portal = (
            provision + gain * glucose_rate / glucose_volume + basal_secretion
        )
        secretion = gamma * portal_insulin

        self._outputs = {
            "secretion": secretion,
            "secretion_into_portal": secretion_into_portal,
            "provision_target": target,
        }

        return OrganDerivatives(
            derivatives={"Y": -alpha * (provision - target)},
            fluxes={
                "portal_insulin": -gamma * portal_insulin + secretion_into_portal,
                "liver_insulin": secretion,
            },
            signals={PANCREATIC_SECRETION: secretion},
        )

    # -- reporting ---------------------------------------------------------

    def get_outputs(self) -> Mapping[str, float]:
        """Secretion reaching the liver, secretion into the portal vein, and
        the provision target. Values from the most recent `step`."""
        return dict(self._outputs)

    def validate(self) -> None:
        if self.parameters.require("gamma") <= 0.0:
            raise ValueError(
                "the portal transfer rate gamma must be positive; at zero no "
                "secreted insulin ever reaches the liver"
            )
