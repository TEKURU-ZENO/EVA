"""The whole EVA respiratory system, assembled.

Six modules, mirroring the pinned reference's own composition:

    RespiratoryDrive    -- arterial CO2 and carotid firing into two drives
    RespiratoryEffector -- the four-limb efferent response
    LungMechanics       -- the bond-graph airway and the muscle waveform
    AlveolarGas         -- dead space and alveolar compartments
    PulmonaryGasExchange-- the alveolar-capillary unit
    ArterialGasTransport-- the systemic arterial compartment

**Every module here consents to implicit signals, and most of them do not
need to.** EVA's engine builds its dependency graph from what modules
*declare*, so the whole set comes out as one strongly connected component:
the arterial compartment declares that it reads the lung's output and the
drive declares that it reads the arterial compartment's, which closes the
ring. In fact only the alveolar/gas-exchange pair is a genuine algebraic
cycle; the other four publish signals computed from their own states alone,
so a sweep settles them immediately. Declaring the capability on all six is
the honest way to say that under EVA's current contract -- the alternative
would be a way to declare that a provided signal depends only on state, and
inventing one to make this assembly look tidier would be a change to the
contract made to flatter one work package.

**Three boundary conditions.** The system is not closed, and the three
signals it does not compute say exactly where it stops:

    pulmonary_blood_flow            -- from the cardiovascular system
    mixed_venous_*_content          -- from tissue extraction
    peripheral_chemoreceptor_firing -- from the carotid body

The first is supplied by `coupling.PulmonaryFlowBridge` in a coupled run.
The other two have no EVA module at all, which is why the registry still
declares the venous side and the carotid body absent.
"""

from __future__ import annotations

from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.organs.respiratory.alveolar import ALVEOLAR_GAS_PARAMETERS, AlveolarGas
from backend.organs.respiratory.drive import (
    RESPIRATORY_DRIVE_PARAMETERS,
    RESPIRATORY_EFFECTOR_PARAMETERS,
    RespiratoryDrive,
    RespiratoryEffector,
)
from backend.organs.respiratory.gas_exchange import (
    PULMONARY_GAS_EXCHANGE_PARAMETERS,
    PulmonaryGasExchange,
)
from backend.organs.respiratory.mechanics import (
    LUNG_MECHANICS_PARAMETERS,
    LungMechanics,
)
from backend.organs.respiratory.signals import (
    MIXED_VENOUS_CARBON_DIOXIDE_CONTENT,
    MIXED_VENOUS_OXYGEN_CONTENT,
    PERIPHERAL_CHEMORECEPTOR_FIRING,
    PULMONARY_BLOOD_FLOW,
)
from backend.organs.respiratory.transport import (
    ARTERIAL_TRANSPORT_PARAMETERS,
    ArterialGasTransport,
)
from backend.simulation.core.contracts import (
    OrganDerivatives,
    OrganSimulator,
)
from backend.simulation.core.evidence import EvidenceTier

__all__ = [
    "RESPIRATORY_BOUNDARY",
    "RespiratoryBoundary",
    "build_respiratory_system",
]

#: What the system does not compute, with the reference's own resting values
#: and where each one comes from. 5 L/min of pulmonary flow and a 15/53 mL/dL
#: mixed venous point are the rig's boundary, sourced to Albanese thesis
#: Table 2-12; 3.7 spikes per second is the carotid body's nominal rate, at
#: which the peripheral drive is exactly zero.
RESPIRATORY_BOUNDARY: Mapping[str, float] = {
    PULMONARY_BLOOD_FLOW: 8.3333333333333e-05,
    MIXED_VENOUS_OXYGEN_CONTENT: 0.15,
    MIXED_VENOUS_CARBON_DIOXIDE_CONTENT: 0.53,
    PERIPHERAL_CHEMORECEPTOR_FIRING: 3.7,
}


class RespiratoryBoundary(OrganSimulator):
    """Holds the three things the respiratory system does not compute.

    A module rather than a dict passed into the engine, because EVA's
    contract makes a signal's provider and its units explicit, and a
    boundary condition that arrives from nowhere is exactly the thing the
    contract exists to prevent. It declares `UNVALIDATED`: these are held
    values, not a model of anything, and a run that includes this module
    should say so in its own evidence listing.
    """

    name = "respiratory_boundary"

    def evidence(self) -> EvidenceTier:
        """Unvalidated: a held value is not a model."""
        return EvidenceTier.UNVALIDATED

    def initial_state(self) -> OrganState:
        return OrganState(variables={}, units={})

    def get_outputs(self) -> Mapping[str, float]:
        return {}

    def validate(self) -> None:
        return None

    def required_pools(self) -> frozenset[str]:
        return frozenset()

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def required_signals(self) -> frozenset[str]:
        return frozenset()

    def provided_signals(self) -> frozenset[str]:
        return frozenset(RESPIRATORY_BOUNDARY)

    def signal_units(self) -> Mapping[str, str]:
        return {
            PULMONARY_BLOOD_FLOW: "m3/s",
            MIXED_VENOUS_OXYGEN_CONTENT: "dimensionless",
            MIXED_VENOUS_CARBON_DIOXIDE_CONTENT: "dimensionless",
            PERIPHERAL_CHEMORECEPTOR_FIRING: "1/s",
        }

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        return OrganDerivatives(derivatives={}, signals=dict(RESPIRATORY_BOUNDARY))


def build_respiratory_system() -> dict[str, OrganSimulator]:
    """Every respiratory module, initialised and validated."""
    built: list[tuple[OrganSimulator, object]] = [
        # -- control -------------------------------------------------------
        (RespiratoryDrive(), RESPIRATORY_DRIVE_PARAMETERS),
        (RespiratoryEffector(), RESPIRATORY_EFFECTOR_PARAMETERS),
        # -- ventilation ---------------------------------------------------
        (LungMechanics(), LUNG_MECHANICS_PARAMETERS),
        (AlveolarGas(), ALVEOLAR_GAS_PARAMETERS),
        # -- exchange and carriage -------------------------------------------
        (PulmonaryGasExchange(), PULMONARY_GAS_EXCHANGE_PARAMETERS),
        (ArterialGasTransport(), ARTERIAL_TRANSPORT_PARAMETERS),
        # -- boundary --------------------------------------------------------
        (RespiratoryBoundary(), ParameterSet(values={}, units={}, unsourced=[])),
    ]

    modules: dict[str, OrganSimulator] = {}
    for module, parameters in built:
        module.initialize(parameters, module.initial_state())  # type: ignore[arg-type]
        module.validate()
        modules[module.name] = module
    return modules
