"""Circulatory distribution: transport between pools, and the observables.

Neither of these is an organ. They own the two things the organ decomposition
leaves homeless:

* **Linear transport.** Glucose moves between the plasma and tissue
  compartments at `k_1` and `k_2`; insulin moves between the liver and plasma
  compartments at `m_1` and `m_2`. These are properties of the circulation, not
  of any organ, and putting them in the coupling engine would place cited model
  equations inside infrastructure.
* **The clinical observables.** `G = G_p / V_G` in mg/dL and `I = I_p / V_I` in
  pmol/L are what a laboratory reports. Three modules each need them, so they
  are published once, as signals, by whoever owns the distribution volume.

**Provenance.** Transcribed from the committed
`models/published/BIOMD0000000379.xml`, by rule name:

    rate rule  G_p (k_1, k_2 terms)  ->  GlucoseDistribution._compute
    rate rule  G_t (k_1, k_2 terms)  ->  GlucoseDistribution._compute
    assignment G                     ->  GlucoseDistribution._compute
    rate rule  I_l (m_1, m_2 terms)  ->  InsulinDistribution._compute
    rate rule  I_p (m_1, m_2 terms)  ->  InsulinDistribution._compute
    assignment I                     ->  InsulinDistribution._compute

The remaining terms of those rate rules belong to organs: `-m_3 * I_l` to the
liver, `-m_4 * I_p` to the periphery, `+S` to the pancreas. Paper equation
numbers are deliberately absent; see `gut.py` and ledger Ruling 26.

Model: Dalla Man, Rizza & Cobelli (2007), IEEE Trans. Biomed. Eng.
54(10):1740-1749, as encoded in BioModels BIOMD0000000379.
"""

from __future__ import annotations

from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator

__all__ = [
    "GLUCOSE_DISTRIBUTION_PARAMETERS",
    "INSULIN_DISTRIBUTION_PARAMETERS",
    "GlucoseDistribution",
    "InsulinDistribution",
]

#: Signal names other modules consume. Defined here because this module
#: produces them; importers depend on distribution, never the reverse.
PLASMA_GLUCOSE_CONCENTRATION = "plasma_glucose_concentration"
PLASMA_INSULIN_CONCENTRATION = "plasma_insulin_concentration"

_CITATION = (
    "Dalla Man, Rizza & Cobelli (2007), IEEE Trans. Biomed. Eng. "
    "54(10):1740-1749, as encoded in BioModels BIOMD0000000379 "
    "(SHA-256 pinned in models/published/manifest.json)"
)

GLUCOSE_DISTRIBUTION_PARAMETERS = ParameterSet(
    values={"k_1": 0.065, "k_2": 0.079, "V_G": 1.88},
    units={"k_1": "1/min", "k_2": "1/min", "V_G": "dL/kg"},
    citation=_CITATION,
)

INSULIN_DISTRIBUTION_PARAMETERS = ParameterSet(
    values={"m_1": 0.19, "m_2": 0.484, "V_I": 0.05},
    units={"m_1": "1/min", "m_2": "1/min", "V_I": "L/kg"},
    citation=_CITATION,
)


class _Distribution(OrganSimulator):
    """Shared shape: a stateless exchange between two pools, plus a signal."""

    _from_pool: str
    _to_pool: str
    _forward_rate: str
    _reverse_rate: str
    _volume: str
    _signal: str

    def required_pools(self) -> frozenset[str]:
        return frozenset({self._from_pool, self._to_pool})

    def contributed_pools(self) -> frozenset[str]:
        return frozenset({self._from_pool, self._to_pool})

    def provided_signals(self) -> frozenset[str]:
        return frozenset({self._signal})

    def initial_state(self) -> OrganState:
        """Transport is a law, not a compartment: no state of its own."""
        return OrganState(variables={}, units={})

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        parameters = self.parameters
        forward = parameters.require(self._forward_rate)
        reverse = parameters.require(self._reverse_rate)
        volume = parameters.require(self._volume)

        source = inputs[self._from_pool]
        sink = inputs[self._to_pool]

        # One number, applied with opposite signs, so the exchange cannot
        # leak: whatever leaves the source arrives at the sink.
        exchange = forward * source - reverse * sink

        return OrganDerivatives(
            derivatives={},
            fluxes={self._from_pool: -exchange, self._to_pool: exchange},
            signals={self._signal: source / volume},
        )

    def get_outputs(self) -> Mapping[str, float]:
        return {}

    def validate(self) -> None:
        if self.parameters.require(self._volume) <= 0.0:
            raise ValueError(
                f"{self.name}: distribution volume {self._volume} must be "
                f"positive; a zero volume makes the concentration infinite"
            )


class GlucoseDistribution(_Distribution):
    """Plasma/tissue glucose exchange, and plasma glucose in mg/dL."""

    name = "glucose_distribution"

    _from_pool = "plasma_glucose"
    _to_pool = "tissue_glucose"
    _forward_rate = "k_1"
    _reverse_rate = "k_2"
    _volume = "V_G"
    _signal = PLASMA_GLUCOSE_CONCENTRATION


class InsulinDistribution(_Distribution):
    """Liver/plasma insulin exchange, and plasma insulin in pmol/L.

    The source pool is the liver, but the published concentration is plasma
    insulin, so the signal divides the *plasma* pool by V_I.
    """

    name = "insulin_distribution"

    _from_pool = "liver_insulin"
    _to_pool = "plasma_insulin"
    _forward_rate = "m_1"
    _reverse_rate = "m_2"
    _volume = "V_I"
    _signal = PLASMA_INSULIN_CONCENTRATION

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        result = super()._compute(t, inputs, state, signals)
        return OrganDerivatives(
            derivatives=result.derivatives,
            fluxes=result.fluxes,
            signals={
                self._signal: inputs[self._to_pool]
                / self.parameters.require(self._volume)
            },
        )
