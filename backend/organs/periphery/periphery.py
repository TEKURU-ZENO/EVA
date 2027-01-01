"""Peripheral glucose utilization and insulin degradation.

Muscle and adipose tissue take glucose out of the tissue compartment at a rate
that saturates with glucose and rises with insulin -- but with insulin acting
from a *remote* compartment that fills slowly, which is why glucose keeps
falling after plasma insulin has already peaked. A separate insulin-independent
draw, the brain's, is constant.

**Provenance.** Transcribed from the committed
`models/published/BIOMD0000000379.xml`, by rule name:

    rate rule  X                     ->  _compute, dX
    assignment V_mmax                ->  _compute, maximum_rate
    assignment U_idm                 ->  _compute, insulin_dependent
    assignment U_id                  ->  _compute (U_id = U_idm in the file)
    parameter  U_ii                  ->  _compute, insulin_independent
    rate rule  I_p (m_4 term)        ->  _compute, fluxes["plasma_insulin"]

`U_id = U_idm` is the curated file's own assignment: the `part` parameter it
declares is used only to scale the maximum rate, not to blend two branches.
That is transcribed as the file has it.

One departure: the maximum rate is clamped at zero. Remote insulin below
-V_m0/V_mX would otherwise make it negative and turn this sink into a source.
The published remote compartment cannot reach that (it tracks plasma insulin
minus basal, so it floors near -25 against a clamp point of -53.2), so the
baseline is unaffected. Ledger Ruling 39.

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

__all__ = ["PERIPHERY_PARAMETERS", "Periphery"]

_CITATION = (
    "Dalla Man, Rizza & Cobelli (2007), IEEE Trans. Biomed. Eng. "
    "54(10):1740-1749, as encoded in BioModels BIOMD0000000379 "
    "(SHA-256 pinned in models/published/manifest.json)"
)

PERIPHERY_PARAMETERS = ParameterSet(
    values={
        "U_ii": 1.0,
        "V_m0": 2.5,
        "V_mX": 0.047,
        "K_m0": 225.59,
        "p_2U": 0.0331,
        "part": 0.2,
        "I_b": 25.0,
        "m_4": 0.194,
    },
    units={
        "U_ii": "mg/kg/min",
        "V_m0": "mg/kg/min",
        "V_mX": "mg/kg/min per pmol/L",
        "K_m0": "mg/kg",
        "p_2U": "1/min",
        "part": "dimensionless",
        "I_b": "pmol/L",
        "m_4": "1/min",
    },
    citation=_CITATION,
)


class Periphery(OrganSimulator):
    """Insulin-dependent and insulin-independent glucose utilization."""

    name = "periphery"

    def capabilities(self) -> frozenset[Capability]:
        return frozenset({Capability.CONSERVATION})

    def conserved_quantities(self) -> tuple[ConservedQuantity, ...]:
        """Glucose consumed by tissue, both insulin-dependent and not."""
        return (
            ConservedQuantity(
                name="glucose",
                pools=frozenset(()),
                produces=frozenset(()),
                disposes=frozenset(
                    {"insulin_dependent_utilization", "insulin_independent_utilization"}
                ),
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
        self, nefa_signal: str | None = None, nefa_coefficient: float = 0.0
    ) -> None:
        """`nefa_signal`, if given, names the delayed fatty-acid signal.

        Sips 2015 writes the maximal insulin-dependent uptake rate as
        `(1 - part) * (V_m0 + parameter_4 * X / species_5)`: the remote
        insulin term is *divided* by the fatty-acid signal, so a fatty-acid
        load lowers the ceiling on glucose uptake. This is the
        adipose-to-muscle arm WP-09 asks for, and it is optional so that
        with it left out this organ is the published Dalla Man periphery.
        """
        self._nefa_signal = nefa_signal
        self._nefa_coefficient = float(nefa_coefficient)
        self.__post_init_baseline()

    def __post_init_baseline(self) -> None:
        self._outputs: dict[str, float] = {
            "insulin_dependent_utilization": 0.0,
            "insulin_independent_utilization": 0.0,
            "maximum_rate": 0.0,
        }

    # -- interface ---------------------------------------------------------

    def required_pools(self) -> frozenset[str]:
        return frozenset({"tissue_glucose", "plasma_insulin"})

    def contributed_pools(self) -> frozenset[str]:
        return frozenset({"plasma_glucose", "tissue_glucose", "plasma_insulin"})

    def required_signals(self) -> frozenset[str]:
        signals = {PLASMA_INSULIN_CONCENTRATION}
        if self._nefa_signal is not None:
            signals.add(self._nefa_signal)
        return frozenset(signals)

    def required_signal_units(self) -> dict[str, str]:
        units = {PLASMA_INSULIN_CONCENTRATION: "pmol/L"}
        if self._nefa_signal is not None:
            # Dimensionless because the deposit declares no unit for it and
            # adipose tissue publishes it that way.
            units[self._nefa_signal] = "dimensionless"
        return units

    def initial_state(self) -> OrganState:
        """The remote insulin compartment starts empty, as published."""
        return OrganState(variables={"X": 0.0}, units={"X": "pmol/L"})

    # -- equations ---------------------------------------------------------

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        parameters = self.parameters
        insulin_independent = parameters.require("U_ii")
        v_m0 = parameters.require("V_m0")
        v_mx = parameters.require("V_mX")
        k_m0 = parameters.require("K_m0")
        p_2u = parameters.require("p_2U")
        part = parameters.require("part")
        basal_insulin = parameters.require("I_b")
        m_4 = parameters.require("m_4")

        tissue_glucose = inputs["tissue_glucose"]
        plasma_insulin = inputs["plasma_insulin"]
        insulin = signals[PLASMA_INSULIN_CONCENTRATION]
        remote_insulin = state.variables["X"]

        if self._nefa_signal is not None:
            # Sips 2015 divides the remote-insulin term by the delayed
            # fatty-acid signal, so a fatty-acid load lowers the ceiling on
            # insulin-dependent uptake. A zero signal would make that term
            # infinite, which is a state the reference never reaches and
            # this organ refuses rather than returns.
            fatty_acid_signal = signals[self._nefa_signal]
            if fatty_acid_signal <= 0.0:
                raise ValueError(
                    f"{self.name}: the delayed fatty-acid signal is "
                    f"{fatty_acid_signal}, and the published uptake ceiling "
                    f"divides by it. Sips 2015 holds it strictly positive, "
                    f"so this is refused rather than returned as infinite."
                )
            insulin_term = self._nefa_coefficient * remote_insulin / fatty_acid_signal
        else:
            insulin_term = v_mx * remote_insulin
        maximum_rate = max(0.0, (1 - part) * (v_m0 + insulin_term))
        insulin_dependent = maximum_rate * tissue_glucose / (k_m0 + tissue_glucose)

        self._outputs = {
            "insulin_dependent_utilization": insulin_dependent,
            "insulin_independent_utilization": insulin_independent,
            "maximum_rate": maximum_rate,
        }

        return OrganDerivatives(
            derivatives={
                "X": -p_2u * remote_insulin + p_2u * (insulin - basal_insulin)
            },
            fluxes={
                "plasma_glucose": -insulin_independent,
                "tissue_glucose": -insulin_dependent,
                "plasma_insulin": -m_4 * plasma_insulin,
            },
        )

    # -- reporting ---------------------------------------------------------

    def get_outputs(self) -> Mapping[str, float]:
        """Both utilization rates and the saturating maximum, from the most
        recent `step`."""
        return dict(self._outputs)

    def validate(self) -> None:
        if self.parameters.require("K_m0") <= 0.0:
            raise ValueError(
                "the half-saturation constant K_m0 must be positive; at zero "
                "utilization no longer saturates with tissue glucose"
            )
