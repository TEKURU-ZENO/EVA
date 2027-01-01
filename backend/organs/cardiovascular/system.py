"""Assembles the whole cardiovascular-renal decomposition.

One function, so that every test, benchmark and experiment that wants this
system gets the same one. The wiring is not a parameter: a partition whose
module set varied per caller would make "the partitioned system reproduces the
reference" a claim about whichever assembly happened to run.

Twenty-three modules over twenty-four pools. The reference has twenty-one
submodels; the extra two are the atria, split out of the ventricles, and the
split of the reference's `Sodium` submodel into a distribution module and a
tubular module. `Systemic_arteries`'s capillary flow and `Pulmonary_arteries`'s
likewise moved into the two microvessel modules. Every move is recorded in
`docs/cardiovascular-partition.md` with the dependency it removes; nothing was
moved for tidiness.
"""

from __future__ import annotations

from backend.digital_human.state.schema import ParameterSet
from backend.organs.body.fluids import (
    BODY_FLUID_PARAMETERS,
    SODIUM_DISTRIBUTION_PARAMETERS,
    BodyFluids,
    SodiumDistribution,
)
from backend.organs.cardiovascular import CITATION
from backend.organs.cardiovascular.atria import LeftAtrium, RightAtrium
from backend.organs.cardiovascular.control import (
    NERVOUS_SYSTEM_PARAMETERS,
    NEUROHUMORAL_PARAMETERS,
    NervousSystem,
    NeurohumoralControl,
)
from backend.organs.cardiovascular.coordination import SystolicCoordination
from backend.organs.cardiovascular.metabolism import (
    TISSUE_METABOLISM_PARAMETERS,
    TissueMetabolism,
)
from backend.organs.cardiovascular.pulmonary import (
    PULMONARY_ARTERY_PARAMETERS,
    PULMONARY_MICROVESSEL_PARAMETERS,
    PULMONARY_VEIN_PARAMETERS,
    PulmonaryArteries,
    PulmonaryMicrovessels,
    PulmonaryVeins,
)
from backend.organs.cardiovascular.systemic import (
    SYSTEMIC_ARTERY_PARAMETERS,
    SYSTEMIC_MICROVESSEL_PARAMETERS,
    SYSTEMIC_VEIN_PARAMETERS,
    SystemicArteries,
    SystemicMicrovessels,
    SystemicVeins,
)
from backend.organs.cardiovascular.ventricles import (
    LEFT_VENTRICLE_PARAMETERS,
    RIGHT_VENTRICLE_PARAMETERS,
    LeftVentricle,
    RightVentricle,
)
from backend.organs.endocrine.hormonal import (
    HORMONAL_SYSTEM_PARAMETERS,
    HormonalSystem,
)
from backend.organs.endocrine.raas import (
    ALDOSTERONE_PARAMETERS,
    ANGIOTENSIN_PARAMETERS,
    RENIN_PARAMETERS,
    Aldosterone,
    Angiotensin,
    Renin,
)
from backend.organs.renal.glomerulus import GLOMERULUS_PARAMETERS, GlomerularFiltration
from backend.organs.renal.tubules import (
    DIURESIS_PARAMETERS,
    TUBULAR_SODIUM_PARAMETERS,
    Diuresis,
    TubularSodium,
)
from backend.simulation.core.contracts import OrganSimulator
from backend.simulation.coupling.circulation import cardiovascular_compartment
from backend.simulation.coupling.engine import CouplingEngine

__all__ = ["cardiovascular_modules", "cardiovascular_system"]

#: The atria carry no parameters of their own: `atrium_pulse` takes the cycle
#: timing and the arterial pressure and has no constants beside the two the
#: function itself fixes. An empty set rather than `None` so that every module
#: in the system is initialised the same way.
_NO_PARAMETERS = ParameterSet(values={}, units={}, citation=CITATION)


def cardiovascular_modules() -> dict[str, OrganSimulator]:
    """Every module of the decomposition, initialised and validated.

    Keyed by `module.name`, so a key cannot drift from the name a failure
    message prints.
    """
    built: list[tuple[OrganSimulator, ParameterSet]] = [
        # -- systemic ------------------------------------------------------
        (SystemicArteries(), SYSTEMIC_ARTERY_PARAMETERS),
        (SystemicMicrovessels(), SYSTEMIC_MICROVESSEL_PARAMETERS),
        (SystemicVeins(), SYSTEMIC_VEIN_PARAMETERS),
        # -- pulmonary -----------------------------------------------------
        (PulmonaryArteries(), PULMONARY_ARTERY_PARAMETERS),
        (PulmonaryMicrovessels(), PULMONARY_MICROVESSEL_PARAMETERS),
        (PulmonaryVeins(), PULMONARY_VEIN_PARAMETERS),
        # -- heart ---------------------------------------------------------
        (LeftVentricle(), LEFT_VENTRICLE_PARAMETERS),
        (RightVentricle(), RIGHT_VENTRICLE_PARAMETERS),
        (LeftAtrium(), _NO_PARAMETERS),
        (RightAtrium(), _NO_PARAMETERS),
        (SystolicCoordination(), _NO_PARAMETERS),
        # -- control -------------------------------------------------------
        (NeurohumoralControl(), NEUROHUMORAL_PARAMETERS),
        (NervousSystem(), NERVOUS_SYSTEM_PARAMETERS),
        (TissueMetabolism(), TISSUE_METABOLISM_PARAMETERS),
        # -- body fluid and solute ------------------------------------------
        (BodyFluids(), BODY_FLUID_PARAMETERS),
        (SodiumDistribution(), SODIUM_DISTRIBUTION_PARAMETERS),
        # -- kidney ----------------------------------------------------------
        (GlomerularFiltration(), GLOMERULUS_PARAMETERS),
        (TubularSodium(), TUBULAR_SODIUM_PARAMETERS),
        (Diuresis(), DIURESIS_PARAMETERS),
        # -- endocrine -------------------------------------------------------
        (Renin(), RENIN_PARAMETERS),
        (Angiotensin(), ANGIOTENSIN_PARAMETERS),
        (Aldosterone(), ALDOSTERONE_PARAMETERS),
        (HormonalSystem(), HORMONAL_SYSTEM_PARAMETERS),
    ]

    modules: dict[str, OrganSimulator] = {}
    for module, parameters in built:
        module.initialize(parameters, module.initial_state())
        module.validate()
        modules[module.name] = module
    return modules


def cardiovascular_system(pools: dict[str, float] | None = None) -> CouplingEngine:
    """The assembled system, at the reference's initial state unless overridden.

    Building it is itself a check: the engine refuses a capability claim that
    disagrees with a module's declarations, a flux to an undeclared pool, a
    signal with no producer, a unit mismatch across a signal boundary, and a
    cycle in the signal graph. A system this size assembling at all is the
    first evidence that the partition is the one the model has.
    """
    return CouplingEngine(
        modules=cardiovascular_modules(),
        blood=cardiovascular_compartment(pools),
    )
