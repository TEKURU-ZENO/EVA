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
from backend.simulation.core.capability import Capability
from backend.simulation.core.conservation import ConservedQuantity
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.core.evidence import EvidenceTier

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
    _signal_unit: str

    def evidence(self) -> EvidenceTier:
        """Reproduced: these equations are the reference model's, partitioned.

        The claim is narrow and exact. The partitioned system reproduces the
        monolithic BIOMD0000000379 implementation to 1.7e-09 on plasma
        glucose; it has not been checked against the published paper, which
        was not obtainable. See research/literature/dalla_man_2007_review.md.
        """
        return EvidenceTier.REPRODUCED

    def capabilities(self) -> frozenset[Capability]:
        return frozenset({Capability.TRANSPORT})

    def transported_pairs(self) -> frozenset[tuple[str, str]]:
        """The exchange this module is: source to sink, in that direction.

        Declared rather than written as two fluxes. The reverse term is part
        of the same net rate, which may be negative; a negative transfer runs
        the other way and still cancels exactly.
        """
        return frozenset({(self._from_pool, self._to_pool)})

    def required_pools(self) -> frozenset[str]:
        return frozenset({self._from_pool, self._to_pool})

    def contributed_pools(self) -> frozenset[str]:
        """None: everything this module does to a pool is the transfer.

        A flux to either pool would now be refused, which is the point --
        the exchange can only be expressed as the one number.
        """
        return frozenset()

    def provided_signals(self) -> frozenset[str]:
        return frozenset({self._signal})

    def signal_units(self) -> dict[str, str]:
        """The concentration's unit, which until now lived only in a name.

        `plasma_glucose_concentration` is mg/dL and `plasma_insulin_concentration`
        is pmol/L. Both are divisions of a pool in mass units by a volume, and
        a consumer that assumed the pool's own unit would be wrong by the
        volume. Nothing said so before contract V2.
        """
        return {self._signal: self._signal_unit}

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

        # One number, which the engine applies with opposite signs, so the
        # exchange cannot leak: whatever leaves the source arrives at the
        # sink. Until contract V2 this module applied the signs itself and
        # the guarantee rested on this comment.
        exchange = forward * source - reverse * sink

        return OrganDerivatives(
            derivatives={},
            transport={(self._from_pool, self._to_pool): exchange},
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
    _signal_unit = "mg/dL"

    def capabilities(self) -> frozenset[Capability]:
        # Union with the base class's, which declares TRANSPORT: this module
        # adds conservation, it does not replace what it inherits.
        return super().capabilities() | {Capability.CONSERVATION}

    def conserved_quantities(self) -> tuple[ConservedQuantity, ...]:
        """The two pools glucose is stored in.

        This module owns the exchange between them, so it is the one that
        knows both. The exchange itself is internal and appears as neither
        production nor disposal: it cancels in the sum over the pools."""
        return (
            ConservedQuantity(
                name="glucose",
                pools=frozenset({"plasma_glucose", "tissue_glucose"}),
                produces=frozenset(()),
                disposes=frozenset(()),
            ),
        )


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
    _signal_unit = "pmol/L"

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
            transport=result.transport,
            signals={
                self._signal: inputs[self._to_pool]
                / self.parameters.require(self._volume)
            },
        )
