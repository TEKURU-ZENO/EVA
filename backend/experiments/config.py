"""Scenario configuration and baseline assembly.

A scenario names a subject, a meal and the numerics; `build_baseline` turns one
into a coupled engine. Every module is initialized with the scenario's own
parameter set, so an override reaches every module that reads the parameter.
"""

from __future__ import annotations

from pydantic import BaseModel, ConfigDict, Field

from backend.digital_human.state.schema import ParameterSet, Pool
from backend.organs.circulatory.distribution import (
    GlucoseDistribution,
    InsulinDistribution,
)
from backend.organs.endocrine.pancreas import Pancreas
from backend.organs.gastrointestinal.gut import Gut, Meal
from backend.organs.hepatic.liver import Liver
from backend.organs.periphery.periphery import Periphery
from backend.organs.renal.kidney import Kidney
from backend.pharmacology.intervention import METFORMIN_PD_COMPONENT
from backend.pharmacology.pk.one_compartment import (
    ILLUSTRATIVE_PK_PARAMETERS,
    Dose,
    OneCompartmentPK,
)
from backend.simulation.coupling.blood import DEFAULT_POOL_UNITS, BloodCompartment
from backend.simulation.coupling.engine import CouplingEngine
from backend.simulation.parameters.sets import NORMAL_SUBJECT, merge_parameter_sets

__all__ = ["BASELINE_CONFIG", "BASAL_POOLS", "ScenarioConfig", "build_baseline"]

#: Width of the infusion window given to each scheduled dose. A dose has to
#: enter over a finite window rather than instantaneously, both because an
#: integrator cannot represent a Dirac and because the module declares this
#: width as its maximum solver step -- see ledger Ruling 50.
DOSE_INFUSION_MINUTES = 1.0

#: Initial pool values, transcribed from the reference model's initial species
#: concentrations. These are masses, not concentrations: G_p = 178.0 mg/kg is
#: the basal 94.68 mg/dL times V_G.
BASAL_POOLS: dict[str, float] = {
    "plasma_glucose": 178.0,
    "tissue_glucose": 135.0,
    "liver_insulin": 4.5,
    "plasma_insulin": 1.25,
    "portal_insulin": 3.6,
}


class ScenarioConfig(BaseModel):
    """One simulated experiment."""

    model_config = ConfigDict(extra="forbid", arbitrary_types_allowed=True)

    name: str
    parameters: ParameterSet
    meal: Meal
    t_end_min: float = Field(gt=0.0)
    rtol: float = Field(default=1e-9, gt=0.0)
    atol: float = Field(default=1e-11, gt=0.0)
    interventions: list = Field(default_factory=list)
    initial_pools: dict[str, float] = Field(default_factory=lambda: dict(BASAL_POOLS))


#: The reference experiment: a normal subject, the paper's mixed meal of 78 g
#: of glucose swallowed at once, followed for seven hours.
BASELINE_CONFIG = ScenarioConfig(
    name="baseline-normal-subject",
    parameters=NORMAL_SUBJECT,
    meal=Meal(dose_mg=78_000.0, start_min=0.0, duration_min=0.0),
    t_end_min=420.0,
)


def _metformin_doses(config: ScenarioConfig) -> list[Dose]:
    """Dose schedule for any intervention acting on hepatic production."""
    doses: list[Dose] = []
    for intervention in config.interventions:
        if intervention.target != "egp":
            continue
        doses.extend(
            Dose(
                time_min=time,
                dose_mg=intervention.dose_mg,
                infusion_min=DOSE_INFUSION_MINUTES,
            )
            for time in intervention.times_min
        )
    return doses


def effective_parameters(config: ScenarioConfig) -> ParameterSet:
    """The parameter set the modules actually receive.

    A treated scenario's modules get the drug's illustrative parameters merged
    in. The scenario's own set does not contain them, so anything reading
    `config.parameters` to report what was in force -- the run record's
    unsourced list, for one -- understates it. Both the assembly and the
    record go through here. See ledger Ruling 60.
    """
    if not _metformin_doses(config):
        return config.parameters
    return merge_parameter_sets(config.parameters, ILLUSTRATIVE_PK_PARAMETERS)


def build_baseline(config: ScenarioConfig) -> CouplingEngine:
    """Assemble the five organ modules and two distribution modules.

    A scenario carrying an intervention also gets the pharmacokinetic module
    and a liver that consumes its effect signal. Without this, a configuration
    naming a drug would be labelled as drug-affected while simulating a subject
    who received nothing -- the label would be true and the simulation would
    not. See ledger Ruling 54.

    Evaluation order is left to the engine, which derives it from the modules'
    declared signals; nothing here depends on the order they are listed.
    """
    doses = _metformin_doses(config)
    treated = bool(doses)

    modules = {
        "gut": Gut(meal=config.meal),
        "glucose_distribution": GlucoseDistribution(),
        "insulin_distribution": InsulinDistribution(),
        "liver": Liver(
            suppression_signal=METFORMIN_PD_COMPONENT if treated else None
        ),
        "kidney": Kidney(),
        "periphery": Periphery(),
        "pancreas": Pancreas(),
    }
    if treated:
        modules["pharmacokinetics"] = OneCompartmentPK(doses=doses)

    parameters = effective_parameters(config)
    for module in modules.values():
        module.initialize(parameters, module.initial_state())

    unknown = sorted(set(config.initial_pools) - set(DEFAULT_POOL_UNITS))
    if unknown:
        raise KeyError(f"scenario sets unknown pool(s): {unknown}")

    blood = BloodCompartment(
        pools={
            name: Pool(
                name=name, value=config.initial_pools.get(name, 0.0), unit=unit
            )
            for name, unit in DEFAULT_POOL_UNITS.items()
        }
    )
    return CouplingEngine(modules=modules, blood=blood)
