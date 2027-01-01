"""Adipose tissue wired to the hepatic and muscular organs EVA already has.

WP-09: "The next important expansion is connecting adipose tissue to hepatic
and muscular metabolism." Sips 2015 contains exactly those two connections,
and this module makes them, using the organs that already reproduce Dalla
Man 2007 rather than standing up a second glucose model beside them:

* the **liver** takes the delayed fatty-acid signal into endogenous glucose
  production, where Sips adds it with gain `parameter_3`, so a fatty-acid
  load raises hepatic glucose output;
* the **periphery** divides its remote-insulin term by the same signal,
  scaled by `parameter_4`, so a fatty-acid load lowers the ceiling on
  insulin-dependent glucose uptake.

Both gains are read from the pinned deposit at assembly time and are not
retyped here.

**This assembly reproduces neither paper end to end, and says so.** Sips
2015 shares ten of Dalla Man's twelve glucose rate rules byte for byte and
clamps the other two, but it refit at least twenty-two shared parameters,
some by orders of magnitude: `k_abs` from 0.057 to 16.75, `k_p3` from 0.009
to 1.6e-11, `part` from 0.2 to 0. The organs assembled here carry Dalla
Man's values, because that is what Reference Experiment 001 pins them to,
while adipose tissue carries Sips's. So what this builds is a structurally
faithful coupling at a mixed parameterisation -- the mechanism of Sips on
the numbers of Dalla Man. It is useful for asking what the coupling does,
and it is not a quantitative reproduction of Sips. The registry records
that as an absence rather than letting the mixture pass for a result, and
`build_baseline` is untouched, so the experiment that does reproduce Dalla
Man still sees the published model.
"""

from __future__ import annotations

from backend.digital_human.state.schema import Pool
from backend.experiments.config import ScenarioConfig, effective_parameters
from backend.organs.adipose.tissue import (
    NEFA_DELAYED_SIGNAL,
    AdiposeTissue,
    adipose_parameters,
)
from backend.organs.circulatory.distribution import (
    GlucoseDistribution,
    InsulinDistribution,
)
from backend.organs.endocrine.pancreas import Pancreas
from backend.organs.gastrointestinal.gut import Gut
from backend.organs.hepatic.liver import Liver
from backend.organs.periphery.periphery import Periphery
from backend.organs.renal.kidney import Kidney
from backend.simulation.core.contracts import OrganSimulator
from backend.simulation.coupling.blood import DEFAULT_POOL_UNITS, BloodCompartment
from backend.simulation.coupling.engine import CouplingEngine
from backend.simulation.standards import lipid_network

__all__ = [
    "HEPATIC_GAIN",
    "PERIPHERAL_GAIN",
    "lipid_coupled_modules",
    "lipid_coupled_system",
]

#: Sips's name for the gain the fatty-acid signal enters production with.
HEPATIC_GAIN = "parameter_3"

#: Sips's name for the gain on the remote-insulin term it divides.
PERIPHERAL_GAIN = "parameter_4"


def lipid_coupled_modules(config: ScenarioConfig) -> dict[str, OrganSimulator]:
    """The seven glucose organs, coupled, plus adipose tissue.

    Adipose is initialised from the deposit's own parameters and the rest
    from the scenario's, because the two references do not share a
    parameterisation and averaging them would produce a third model nobody
    published.
    """
    gains = lipid_network.constants()
    modules: dict[str, OrganSimulator] = {
        "gut": Gut(meal=config.meal),
        "glucose_distribution": GlucoseDistribution(),
        "insulin_distribution": InsulinDistribution(),
        "liver": Liver(
            nefa_signal=NEFA_DELAYED_SIGNAL,
            nefa_coefficient=gains[HEPATIC_GAIN],
        ),
        "kidney": Kidney(),
        "periphery": Periphery(
            nefa_signal=NEFA_DELAYED_SIGNAL,
            nefa_coefficient=gains[PERIPHERAL_GAIN],
        ),
        "pancreas": Pancreas(),
        "adipose_tissue": AdiposeTissue(),
    }

    scenario = effective_parameters(config)
    own = adipose_parameters()
    for name, module in modules.items():
        module.initialize(
            own if name == "adipose_tissue" else scenario, module.initial_state()
        )
    return modules


def lipid_coupled_system(config: ScenarioConfig) -> CouplingEngine:
    """The coupled system in one engine.

    That this assembles at all is the structural claim: the engine refuses a
    cycle in the signal graph, and adipose reads plasma insulin as a pool
    while publishing the fatty-acid signal the liver and periphery consume,
    so the loop closes through the blood rather than through the graph.
    """
    modules = lipid_coupled_modules(config)

    unknown = sorted(set(config.initial_pools) - set(DEFAULT_POOL_UNITS))
    if unknown:
        raise KeyError(f"scenario sets unknown pool(s): {unknown}")

    blood = BloodCompartment(
        pools={
            name: Pool(name=name, value=config.initial_pools.get(name, 0.0), unit=unit)
            for name, unit in DEFAULT_POOL_UNITS.items()
        }
    )
    return CouplingEngine(modules=modules, blood=blood)
