"""Every partition in one engine.

WP-10 asks for the cardiovascular, respiratory, renal, endocrine,
gastrointestinal, hepatic, pancreatic, peripheral metabolic and adipose
components to "operate as one coupled physiological system and produce
reference-consistent whole-body trajectories", preserving mass balance,
unit consistency and reproducibility.

Most of that was already built, one package at a time, and this module does
not rebuild any of it. `integrated_system` already held the cardiovascular,
renal, endocrine and metabolic organs together with WP-06's nephron swaps
applied. What was missing was the last three partitions -- respiratory,
control and adipose -- and, more interestingly, the two places where
joining them makes one partition's held constant collide with another
partition's mechanism.

**Integration is where stand-ins stop being free.** Every partition that was
validated alone had to supply, from somewhere, the quantities its reference
does not compute. Alone, a held value is honest: it is declared, and its
module says `UNVALIDATED`. In the union it is a claim competing with a
mechanism, and the engine says so -- it refuses a signal with two
producers. There were exactly two such collisions across sixty-seven
modules, and both resolve the same way: the mechanism wins and the
stand-in, where it is still the reference's own variable, keeps its name
instead of the body's.

1. **Arterial oxygen content.** The cardiovascular reference computes it as
   `He * C_H * SpO_2 / 1000` with the saturation **pinned at 0.98**,
   because that model has no lungs. The respiratory partition computes it
   from alveolar gas and the Spencer curves. WP-07 had already built
   `OxygenCoupledTissueMetabolism`, which takes the measured saturation
   instead of assuming it -- but it still publishes the result under the
   body's name for the quantity, and so does pulmonary gas exchange. In the
   union the respiratory mechanism owns that name and the cardiovascular
   copy becomes `cardiovascular_arterial_oxygen_content`: still computed,
   still the reference's own `AO_2`, no longer claiming to be the body's.
2. **Pulmonary blood flow.** `RespiratoryBoundary` holds it when the lungs
   run alone. `PulmonaryFlowBridge` computes it from the cardiovascular
   pulmonary capillary flow, converting mL/s to m3/s. In the union the
   bridge owns it and the boundary stops supplying it.

**What the union still cannot compute.** Three held values survive, and
nothing in any partition can supply them: mixed venous oxygen content,
mixed venous carbon dioxide content, and the peripheral chemoreceptor
firing rate. The union closes the arterial half of the gas loop and not the
venous half, so `STILL_HELD` names all three and the boundary module keeps
declaring itself `UNVALIDATED`. A union that quietly dropped them would
read as a closed circulation and would not be one.

**Why subclasses and not edits.** Each partition's reproduction rests on the
module it was validated with. Editing `TissueMetabolism` or
`RespiratoryBoundary` in place would trade a verified reproduction for an
unverified coupling, and the standalone builders would silently change
under every earlier test. The swaps live here, at the integration site,
where the decision belongs and where a reader can see which stand-in
stopped being exercised.
"""

from __future__ import annotations

from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState, ParameterSet, Pool
from backend.organs.adipose.tissue import AdiposeTissue, adipose_parameters
from backend.organs.cardiovascular.metabolism import (
    ARTERIAL_OXYGEN_CONTENT,
    TISSUE_METABOLISM_PARAMETERS,
)
from backend.organs.cardiovascular.system import cardiovascular_compartment
from backend.organs.control.partition import control_modules
from backend.organs.endocrine.system import (
    _pools_of,
    endocrine_compartment,
    integrated_modules,
    metabolic_pools,
)
from backend.organs.respiratory.coupling import (
    OxygenCoupledTissueMetabolism,
    PulmonaryFlowBridge,
)
from backend.organs.respiratory.signals import (
    MIXED_VENOUS_CARBON_DIOXIDE_CONTENT,
    MIXED_VENOUS_OXYGEN_CONTENT,
    PERIPHERAL_CHEMORECEPTOR_FIRING,
    PULMONARY_BLOOD_FLOW,
)
from backend.organs.respiratory.system import (
    RESPIRATORY_BOUNDARY,
    RespiratoryBoundary,
    build_respiratory_system,
)
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.coupling.blood import BloodCompartment
from backend.simulation.coupling.engine import CouplingEngine

__all__ = [
    "CARDIOVASCULAR_ARTERIAL_OXYGEN_CONTENT",
    "STILL_HELD",
    "TRAJECTORY_EXCLUSIONS",
    "WHOLE_BODY_SWAPS",
    "trajectory_modules",
    "trajectory_system",
    "whole_body_modules",
    "whole_body_system",
]

#: The cardiovascular reference's own `AO_2`, under a name that does not
#: claim to be the body's arterial oxygen content.
CARDIOVASCULAR_ARTERIAL_OXYGEN_CONTENT = "cardiovascular_arterial_oxygen_content"

#: What joining the partitions replaces, and with what. Keyed by the signal
#: whose ownership changes.
WHOLE_BODY_SWAPS: Mapping[str, str] = {
    ARTERIAL_OXYGEN_CONTENT: (
        "the cardiovascular reference pins arterial saturation at 0.98 "
        "because it has no lungs; pulmonary gas exchange computes the "
        "content from alveolar gas, so it owns the signal and the "
        "cardiovascular copy becomes "
        f"{CARDIOVASCULAR_ARTERIAL_OXYGEN_CONTENT}"
    ),
    PULMONARY_BLOOD_FLOW: (
        "the respiratory boundary holds it when the lungs run alone; the "
        "pulmonary flow bridge computes it from the cardiovascular "
        "pulmonary capillary flow, so the bridge owns it and the boundary "
        "stops supplying it"
    ),
}

#: What no partition in the union can compute. The venous side of the gas
#: loop, and the peripheral chemoreceptor afferent.
STILL_HELD: tuple[str, ...] = (
    MIXED_VENOUS_OXYGEN_CONTENT,
    MIXED_VENOUS_CARBON_DIOXIDE_CONTENT,
    PERIPHERAL_CHEMORECEPTOR_FIRING,
)

#: The organs the structural union holds and a trajectory cannot. The nine
#: Guyton control organs: their interfaces agree with everything else in the
#: union, and the deposit they come from has no integrable trajectory. WP-08
#: measured its stiffness ratio at 9.8e10 and found its circulatory plant --
#: the arterial, atrial and pulmonary pressures its every loop closes
#: through -- never deposited, so the layer runs against frozen inputs.
#: Integrated alone, with no union around it, it fails at ten minutes with
#: the solver's own "Result too large". That is inherited, not caused here,
#: and it is the reason `trajectory_system` leaves these out instead of
#: publishing a whole-body run that diverges.
TRAJECTORY_EXCLUSIONS: tuple[str, ...] = tuple(sorted(control_modules()))

_EMPTY = ParameterSet(values={}, units={}, unsourced=[])


class _CardiovascularOxygenContent(OxygenCoupledTissueMetabolism):
    """Tissue metabolism, publishing its `AO_2` under the reference's claim.

    Identical arithmetic to the class WP-07 validated -- the content is
    still computed from the respiratory system's measured saturation. Only
    the published name changes, so that the body's arterial oxygen content
    has one producer and that producer is the one with lungs.
    """

    def provided_signals(self) -> frozenset[str]:
        return (super().provided_signals() - {ARTERIAL_OXYGEN_CONTENT}) | {
            CARDIOVASCULAR_ARTERIAL_OXYGEN_CONTENT
        }

    def signal_units(self) -> Mapping[str, str]:
        units = dict(super().signal_units())
        units[CARDIOVASCULAR_ARTERIAL_OXYGEN_CONTENT] = units.pop(
            ARTERIAL_OXYGEN_CONTENT, "dimensionless"
        )
        return units

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        computed = super()._compute(t, inputs, state, signals)
        published = dict(computed.signals)
        published[CARDIOVASCULAR_ARTERIAL_OXYGEN_CONTENT] = published.pop(
            ARTERIAL_OXYGEN_CONTENT
        )
        return OrganDerivatives(
            derivatives=computed.derivatives,
            fluxes=computed.fluxes,
            signals=published,
        )


class _CoupledBoundary(RespiratoryBoundary):
    """The boundary, holding only what the union cannot compute.

    Still `UNVALIDATED`, inherited: three held values are three held
    values, and a union is not more validated than its stand-ins.
    """

    def provided_signals(self) -> frozenset[str]:
        return frozenset(STILL_HELD)

    def signal_units(self) -> Mapping[str, str]:
        every = super().signal_units()
        return {name: every[name] for name in STILL_HELD}

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        return OrganDerivatives(
            derivatives={},
            signals={name: RESPIRATORY_BOUNDARY[name] for name in STILL_HELD},
        )


def whole_body_modules() -> dict[str, OrganSimulator]:
    """Every organ of every partition, with the two swaps applied."""
    modules: dict[str, OrganSimulator] = dict(integrated_modules())

    # -- the respiratory partition, and the two seams it closes ----------
    for name, module in build_respiratory_system().items():
        if name in modules:
            raise ValueError(f"the respiratory organ {name!r} collides with the union")
        modules[name] = module

    swapped: list[tuple[OrganSimulator, ParameterSet]] = [
        (_CardiovascularOxygenContent(), TISSUE_METABOLISM_PARAMETERS),
        (_CoupledBoundary(), _EMPTY),
        (PulmonaryFlowBridge(), _EMPTY),
    ]
    for module, parameters in swapped:
        module.initialize(parameters, module.initial_state())
        module.validate()
        modules[module.name] = module

    # -- the control layer, which contributes to no pool -----------------
    for name, module in control_modules().items():
        if name in modules:
            raise ValueError(f"the control organ {name!r} collides with the union")
        modules[name] = module

    # -- adipose, on its own reference's parameters ----------------------
    adipose = AdiposeTissue()
    adipose.initialize(adipose_parameters(), adipose.initial_state())
    adipose.validate()
    modules[adipose.name] = adipose

    return modules


def whole_body_system() -> CouplingEngine:
    """The union in one engine.

    That this builds is the structural claim. The engine refuses a signal
    with two producers, a signal with none, a unit mismatch across a
    boundary, a flux to a pool nobody declared, and a cycle in the signal
    graph. None of those is checked here, because all of them are checked
    there.
    """
    pools: dict[str, Pool] = {
        **_pools_of(cardiovascular_compartment()),
        **_pools_of(endocrine_compartment()),
        **metabolic_pools(),
    }
    return CouplingEngine(
        modules=whole_body_modules(), blood=BloodCompartment(pools=pools)
    )


def trajectory_modules() -> dict[str, OrganSimulator]:
    """The union minus the organs that cannot carry a trajectory.

    Everything in `whole_body_modules` except the control layer, for the
    reason `TRAJECTORY_EXCLUSIONS` states. This is the assembly WP-10's
    completion criterion is about: it integrates, and the partitions inside
    it keep producing the trajectories they were validated against.
    """
    modules = whole_body_modules()
    for name in TRAJECTORY_EXCLUSIONS:
        modules.pop(name, None)
    return modules


def trajectory_system() -> CouplingEngine:
    """The runnable whole-body system, in one engine."""
    pools: dict[str, Pool] = {
        **_pools_of(cardiovascular_compartment()),
        **_pools_of(endocrine_compartment()),
        **metabolic_pools(),
    }
    return CouplingEngine(
        modules=trajectory_modules(), blood=BloodCompartment(pools=pools)
    )
