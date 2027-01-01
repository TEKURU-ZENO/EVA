"""The Guyton 1972 control layer, partitioned into EVA organs.

Nine organs, one per strongly-connected component of the reference's own
cross-link graph. A component is the smallest group that cannot be split
without cutting a loop, so this partition is forced rather than chosen:
eight of the seventeen submodels stand alone, and nine of them -- aldosterone,
the antidiuretic hormone, the autonomic drive, capillary dynamics,
electrolytes, pulmonary fluid, pulmonary oxygen, red cells, and thirst and
salt appetite -- mutually determine one another. Body-fluid control cannot be
cut into independent pieces, and that is the finding, not a limitation of
this code.

**Inside a component the loops are closed; between components they are
signals.** Condensing a graph by its strongly-connected components always
yields an acyclic graph, which is what lets these assemble at all: EVA's
engine refuses a cycle in the signal graph, and by construction there is none
between components. Of the reference's twenty-one cross-links, seventeen
stay inside one organ and are resolved within it; only four cross a
boundary, carrying three distinct signals -- angiotensin's `ANM` into
body-fluid control, and the autonomic `AUR` and the hypertrophy multiplier
`HMD` into heart rate and stroke volume. That ratio is the measurement
behind the claim above: body-fluid control is where nearly all of this
reference's coupling lives.

**The states are module states, not pools.** A pool is a mass in a shared
compartment that several organs draw on. These are the reference's own
internal variables -- adaptation levels, frozen-at-an-operating-point
volumes, dimensionless multipliers -- and no two components share one. Making
them pools would claim a shared compartment that does not exist.

**Units: almost none, and the clock is unsettled.** Four of the seventeen
files declare every quantity dimensionless, fifteen never define the `time`
unit they name, and `tu`, which looks like a clock knob, reaches only
seventeen of the thirty-three rate rules. So every signal here is declared
dimensionless, which is what the files say, and the organs run on the
reference's own time axis. See
`backend.simulation.standards.control_network.clock_knob_reach`.

**What these organs do not do.** They do not close the loop on a
circulation. Every pressure the control layer acts on -- systemic arterial,
right atrial, left atrial, pulmonary arterial -- is a constant in these
files, because Guyton's circulatory core was never deposited as a submodel
alongside his control layer. The loops regulate constants. EVA has that
plant in its cardiovascular partition, and joining the two is WP-08's
boundary, recorded in the registry rather than guessed at here.
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import cast

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.simulation.core.contracts import (
    Capability,
    OrganDerivatives,
    OrganSimulator,
)
from backend.simulation.core.evidence import EvidenceTier
from backend.simulation.coupling.engine import CouplingEngine
from backend.simulation.standards import control_network as network

__all__ = [
    "CITATION",
    "DIMENSIONLESS",
    "ControlComponent",
    "component_name",
    "control_modules",
    "control_system",
    "organ_type",
]

DIMENSIONLESS = "dimensionless"

CITATION = (
    "Guyton AC, Coleman TG, Granger HJ. Circulation: overall regulation. "
    "Annu Rev Physiol 1972;34:13-46. BioModels MODEL0909931851 and sixteen "
    "companions (all NON_CURATED), PMID 4334846."
)

#: The name EVA gives each component. The nine-member one is named for what
#: it is rather than listed, because listing it would be a module name no
#: reader could hold.
_NAMES: dict[str, str] = {
    "Aldosterone": "body_fluid_control",
    "Angiotensin": "angiotensin_control",
    "AtrialNatriureticPeptide": "atrial_natriuretic_peptide_control",
    "HeartHypertrophy": "cardiac_adaptation",
    "HeartRateStrokeVolume": "heart_rate_and_stroke_volume",
    "MuscleBloodFlowControl": "muscle_flow_autoregulation",
    "NonMuscleBloodFlowControl": "non_muscle_flow_autoregulation",
    "StressRelaxation": "vascular_stress_relaxation",
    "volumeReceptors": "atrial_volume_receptors",
}


def component_name(component: tuple[str, ...]) -> str:
    """The EVA organ name for a component, keyed on its first member."""
    try:
        return _NAMES[component[0]]
    except KeyError:
        raise KeyError(
            f"no EVA name for the component beginning {component[0]!r}; "
            f"known are {sorted(_NAMES)}"
        ) from None


class ControlComponent(OrganSimulator):
    """One strongly-connected component of the control layer, as an organ.

    Evaluates its members' assignment rules in the union's dependency order
    and then their rate rules, reading what it needs from its own states,
    from the merged constants, and from the signals the components upstream
    of it publish.
    """

    def __init__(self, component: tuple[str, ...]) -> None:
        self.component = tuple(component)
        self._states = tuple(
            sorted(
                state
                for state, holder in network._network().submodel_of.items()
                if holder in self.component
            )
        )
        self._owned = frozenset(
            name
            for name, holder in network._network().owner.items()
            if holder in self.component
        )
        links = network.cross_links()
        self._incoming = frozenset(
            quantity
            for consumer, quantity, producer in links
            if consumer in self.component and producer not in self.component
        )
        self._outgoing = frozenset(
            quantity
            for consumer, quantity, producer in links
            if producer in self.component and consumer not in self.component
        )

    # -- what this organ is ---------------------------------------------

    def evidence(self) -> EvidenceTier:
        """Reproduced, and bounded by a reference nobody has certified.

        Every submodel in this component reproduces its pinned file's
        derivatives to 1e-12, checked against roadrunner in
        `tests/standards/test_control_network.py`. That is reproduction of
        the deposit. The deposit itself is NON_CURATED -- BioModels has not
        certified it against Guyton 1972 -- and declares almost no units, so
        what is reproduced is the file, not a measured physiology.
        """
        return EvidenceTier.REPRODUCED

    def capabilities(self) -> frozenset[Capability]:
        return frozenset()

    # -- interface -------------------------------------------------------

    def initial_state(self) -> OrganState:
        start = network.initial_state()
        return OrganState(
            variables={name: start[name] for name in self._states},
            units=dict.fromkeys(self._states, DIMENSIONLESS),
        )

    def required_pools(self) -> frozenset[str]:
        return frozenset()

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def required_signals(self) -> frozenset[str]:
        return self._incoming

    def required_signal_units(self) -> Mapping[str, str]:
        return dict.fromkeys(self._incoming, DIMENSIONLESS)

    def provided_signals(self) -> frozenset[str]:
        return self._outgoing

    def signal_units(self) -> Mapping[str, str]:
        return dict.fromkeys(self._outgoing, DIMENSIONLESS)

    def get_outputs(self) -> Mapping[str, float]:
        return {}

    def validate(self) -> None:
        """Refuse a component whose states are not the reference's."""
        expected = {
            state
            for state, holder in network._network().submodel_of.items()
            if holder in self.component
        }
        if set(self._states) != expected:
            raise ValueError(
                f"{self.name}: states {sorted(self._states)} are not the "
                f"reference's {sorted(expected)}"
            )

    # -- the equations ---------------------------------------------------

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        net = network._network()
        scope: dict[str, float] = dict(net.constants)
        scope.update(network.SWITCH_REPAIR)
        scope.update(signals)
        scope.update(state.variables)
        scope["time"] = t

        for name in net.order:
            if name in self._owned:
                scope[name] = network._evaluate(net.assignments[name], scope)

        return OrganDerivatives(
            derivatives={
                name: network._evaluate(net.rates[name], scope) for name in self._states
            },
            fluxes={},
            signals={name: scope[name] for name in sorted(self._outgoing)},
        )


def organ_type(component: tuple[str, ...]) -> type[ControlComponent]:
    """A distinct class per component.

    The organ contract names a module on its class, not its instance, and
    these nine are genuinely nine kinds of organ -- they differ in which
    submodels they carry and which signals they exchange. Deriving the
    classes from the components keeps that true without writing nine
    near-identical bodies that could drift from the reference.
    """
    name = component_name(component)
    built = type(
        "".join(part.title() for part in name.split("_")),
        (ControlComponent,),
        {"name": name},
    )
    return cast("type[ControlComponent]", built)


def control_modules() -> dict[str, OrganSimulator]:
    """The nine control organs, initialised and validated."""
    parameters = ParameterSet(
        values={},
        units={},
        citation=CITATION,
        unsourced=[],
    )
    built: dict[str, OrganSimulator] = {}
    for component in network.components():
        organ = organ_type(component)(component)
        organ.initialize(parameters, organ.initial_state())
        organ.validate()
        built[organ.name] = organ
    return built


def control_system() -> CouplingEngine:
    """The control layer in one engine.

    These organs contribute to no pool: the reference's volumes are its own
    internal variables, frozen at its own operating point, and not EVA's
    blood. The engine still requires a blood compartment -- it refuses one
    with no pools, because a compartment that couples nothing is usually a
    mistake -- so it is given EVA's default pools and the control organs
    touch none of them. The compartment is the engine's requirement here,
    not the model's claim.
    """
    from backend.digital_human.state.schema import Pool
    from backend.simulation.coupling.blood import DEFAULT_POOL_UNITS, BloodCompartment

    return CouplingEngine(
        modules=control_modules(),
        blood=BloodCompartment(
            pools={
                name: Pool(name=name, value=0.0, unit=unit)
                for name, unit in DEFAULT_POOL_UNITS.items()
            }
        ),
    )


def reproduces_reference() -> dict[str, float]:
    """Each state's derivative at the reference's own start, as EVA runs it.

    The organs evaluate with the intra-component loops live and the switch
    repaired, so this is the restored control layer and not the frozen
    deposit. `control_network.frozen_derivatives` is the frozen one.
    """
    start = network.initial_state()
    found: dict[str, float] = {}
    for organ in control_modules().values():
        own = organ.initial_state()
        signals = {
            name: _signal_value(name, start) for name in organ.required_signals()
        }
        result = organ._compute(0.0, {}, own, signals)
        found.update(result.derivatives)
    return found


def _signal_value(name: str, start: dict[str, float]) -> float:
    """What an upstream component publishes for a signal at the start."""
    net = network._network()
    scope: dict[str, float] = dict(net.constants)
    scope.update(network.SWITCH_REPAIR)
    scope.update(start)
    scope["time"] = 0.0
    for candidate in net.order:
        scope[candidate] = network._evaluate(net.assignments[candidate], scope)
        if candidate == name:
            break
    return scope[name]
