"""The cardiovascular system with the regulated nephron swapped in.

Five modules replaced, nothing added and nothing removed. The pinned
assembly in `backend.organs.cardiovascular.system` is untouched and still
reproduces the deposited encoding; this one answers a different question,
namely what the model does once the equations the deposit omitted are put
back. Both are built from the same table, so a module added to the
partition appears in both without being named twice.

Assembling it is itself a check. The engine refuses a signal with two
producers or none, a unit mismatch across a boundary, a flux into an
undeclared pool and a cycle in the signal graph -- so the fact that this
builds is evidence that the restored loops close through the pools, which
carry state, rather than through the signal graph, which cannot be
circular.
"""

from __future__ import annotations

from backend.digital_human.state.schema import ParameterSet
from backend.organs.cardiovascular.system import (
    cardiovascular_compartment,
    cardiovascular_modules,
)
from backend.organs.renal.regulated import (
    REGULATED_ALDOSTERONE_PARAMETERS,
    REGULATED_DIURESIS_PARAMETERS,
    REGULATED_GLOMERULUS_PARAMETERS,
    REGULATED_HORMONAL_PARAMETERS,
    REGULATED_TUBULAR_PARAMETERS,
    RegulatedAldosterone,
    RegulatedDiuresis,
    RegulatedGlomerularFiltration,
    RegulatedHormonalSystem,
    RegulatedTubularSodium,
)
from backend.simulation.core.contracts import OrganSimulator
from backend.simulation.coupling.engine import CouplingEngine

__all__ = [
    "REPLACES",
    "regulated_renal_modules",
    "regulated_renal_system",
]

#: The pinned module each regulated one stands in for, keyed by the pinned
#: module's own `name`. Written this way round so that renaming a pinned
#: module breaks the swap loudly instead of quietly leaving both in.
REPLACES: dict[str, tuple[type[OrganSimulator], ParameterSet]] = {
    "glomerular_filtration": (
        RegulatedGlomerularFiltration,
        REGULATED_GLOMERULUS_PARAMETERS,
    ),
    "tubular_sodium": (RegulatedTubularSodium, REGULATED_TUBULAR_PARAMETERS),
    "diuresis": (RegulatedDiuresis, REGULATED_DIURESIS_PARAMETERS),
    "aldosterone": (RegulatedAldosterone, REGULATED_ALDOSTERONE_PARAMETERS),
    "hormonal_system": (RegulatedHormonalSystem, REGULATED_HORMONAL_PARAMETERS),
}


def regulated_renal_modules() -> dict[str, OrganSimulator]:
    """The partition with the five swaps, initialised and validated."""
    modules = cardiovascular_modules()
    for pinned_name, (factory, parameters) in REPLACES.items():
        if pinned_name not in modules:
            raise KeyError(
                f"{pinned_name}: the regulated nephron replaces a module the "
                "cardiovascular partition no longer has"
            )
        del modules[pinned_name]
        module = factory()
        module.initialize(parameters, module.initial_state())
        module.validate()
        modules[module.name] = module
    return modules


def regulated_renal_system(pools: dict[str, float] | None = None) -> CouplingEngine:
    """The assembled regulated system, at the reference's initial state."""
    return CouplingEngine(
        modules=regulated_renal_modules(),
        blood=cardiovascular_compartment(pools),
    )
