"""The growth-hormone axis, as five organs and a secretagogue dose.

Farhy and Veldhuis in five states. Growth hormone comes from the pituitary
somatotrophs. Somatostatin comes from two hypothalamic nuclei that do
different jobs and are therefore two modules: the periventricular nucleus
answers to growth hormone and restrains the pituitary, while the arcuate
somatostatin neurons answer to releasing hormone and restrain the neurons
that make it. The arcuate releasing-hormone neurons are gated by the sum of
the two. The fifth state is the compartment the deposit's injected bolus
arrives in, which reaches the releasing-hormone pool directly.

Every coupling is a Hill function, which is what `_hill` is for. Two of
them are not: the secretagogue raises a gain that appears in both the
numerator and the denominator of a disinhibition term, in the somatotrophs
and in the releasing neurons, and those are written out where they are
used.

**The secretagogue is a signal, not a parameter.** The deposit fixes it at
20, but it is the experiment's knob -- the dose whose response this model
exists to predict -- so it is published by a module of its own and can be
turned without touching five parameter sets.

**What this reproduces.** One secretagogue experiment: a bolus of
10000 pg/(mL*h) from the second hour for 0.2 h. The deposit does *not*
reproduce the paper's spontaneous pulsatility -- it carries no delay and
settles to a fixed point -- and `endocrine_reference`'s caveats for this
axis record the measurements behind that statement. Nothing here claims
pulsatility.

**Units.** This deposit declares them: growth hormone in ng/mL, the
neuropeptides in pg/mL, rate constants per hour. Time is in hours, so every
rate is divided by `TIME_SCALE`.

**Provenance.** Transcribed from the committed
`models/published/endocrine/growth_hormone/MODEL0912096133.xml`:

    rate rule  GH        -> Somatotrophs
    rate rule  SRIF_PeV  -> PeriventricularNucleus
    rate rule  SRIF_ArC  -> ArcuateSomatostatinNeurons
    rate rule  GHRH      -> ArcuateGhrhNeurons
    rate rule  ghr_GHRH  -> GhrhBolus
    assignment inject    -> GhrhBolus
    assignment F1_GHS    -> Somatotrophs
    assignment F2_GHS    -> ArcuateGhrhNeurons
    (GHS, a fixed 20)    -> SecretagogueExposure
"""

from __future__ import annotations

from collections.abc import Mapping

import numpy as np

from backend.digital_human.state.schema import OrganState, ParameterSet, Pool
from backend.organs.endocrine.partition import (
    DIMENSIONLESS,
    TIME_SCALE,
    EndocrinePartition,
    hourly_parameters,
)
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.coupling.blood import BloodCompartment
from backend.simulation.coupling.engine import CouplingEngine
from backend.simulation.standards import endocrine_reference

__all__ = [
    "ARCUATE_GHRH_PARAMETERS",
    "ARCUATE_SOMATOSTATIN_PARAMETERS",
    "BOLUS_PARAMETERS",
    "INITIAL_POOLS",
    "PERIVENTRICULAR_PARAMETERS",
    "POOL_UNITS",
    "REFERENCE_NAMES",
    "SECRETAGOGUE_EXPOSURE",
    "SECRETAGOGUE_PARAMETERS",
    "SOMATOTROPH_PARAMETERS",
    "ArcuateGhrhNeurons",
    "ArcuateSomatostatinNeurons",
    "GhrhBolus",
    "PeriventricularNucleus",
    "SecretagogueExposure",
    "Somatotrophs",
    "growth_hormone_compartment",
    "growth_hormone_modules",
    "growth_hormone_system",
    "initial_derivatives",
    "run_growth_hormone_axis",
]

AXIS = "growth_hormone"
CITATION = endocrine_reference.axis(AXIS).citation

#: The secretagogue dose the axis is exposed to -- ghrelin or a synthetic
#: agonist. Dimensionless in the deposit, which gives it no unit.
SECRETAGOGUE_EXPOSURE = "secretagogue_exposure"

#: The reference's own initial values: everything starts at zero, and the
#: bolus experiment runs up from there.
INITIAL_POOLS: dict[str, float] = {
    "plasma_growth_hormone": 0.0,
    "periventricular_somatostatin": 0.0,
    "arcuate_somatostatin": 0.0,
    "hypophyseal_portal_ghrh": 0.0,
    "injected_ghrh": 0.0,
}

#: As the deposit's own unit definitions declare them.
POOL_UNITS: dict[str, str] = {
    "plasma_growth_hormone": "ng/mL",
    "periventricular_somatostatin": "pg/mL",
    "arcuate_somatostatin": "pg/mL",
    "hypophyseal_portal_ghrh": "pg/mL",
    "injected_ghrh": "pg/mL",
}

_PER_HOUR = "1/h"
_NG_ML = "ng/mL"
_PG_ML = "pg/mL"

SECRETAGOGUE_PARAMETERS = hourly_parameters(AXIS, {"GHS": 20.0})

SOMATOTROPH_PARAMETERS = hourly_parameters(
    AXIS,
    {
        "kr1": 600.0,
        "t1": 357.0,
        "n1": 5.0,
        "g0": 2.0,
        "tg0": 200.0,
        "ng0": 2.9,
        "t2": 10.0,
        "n2": 2.0,
        "g1": 90000.0,
        "tg1": 390.0,
        "ng1": 3.0,
        "k1": 3.0,
    },
    units={"kr1": "ng/(mL*h)", "t1": _PG_ML, "t2": _PG_ML, "k1": _PER_HOUR},
)

PERIVENTRICULAR_PARAMETERS = hourly_parameters(
    AXIS,
    {"k4": 25.0, "kr4": 20400.0, "t5": 10.0, "n5": 2.0, "S_basal": 900.0},
    units={
        "k4": _PER_HOUR,
        "kr4": "pg/(mL*h)",
        "t5": _NG_ML,
        "S_basal": "pg/(mL*h)",
    },
)

ARCUATE_SOMATOSTATIN_PARAMETERS = hourly_parameters(
    AXIS,
    {"kr2": 2200.0, "t3": 400.0, "n3": 2.0, "k2": 25.0},
    units={"kr2": "pg/(mL*h)", "t3": _PG_ML, "k2": _PER_HOUR},
)

ARCUATE_GHRH_PARAMETERS = hourly_parameters(
    AXIS,
    {
        "kr3": 63000.0,
        "t4": 28.0,
        "n4": 5.0,
        "g2": 100.0,
        "tg2": 10000.0,
        "ng2": 2.0,
        "k3": 40.0,
    },
    units={"kr3": "pg/(mL*h)", "t4": _PG_ML, "k3": _PER_HOUR},
)

BOLUS_PARAMETERS = hourly_parameters(
    AXIS,
    {"C": 10000.0, "onset": 2.0, "duration": 0.2, "kghr": 15.0},
    units={"C": "pg/(mL*h)", "onset": "h", "duration": "h", "kghr": _PER_HOUR},
)


def _hill(value: float, threshold: float, exponent: float) -> float:
    """`(x/t)^n / (1 + (x/t)^n)`, the saturating coupling this axis is built of.

    Written once. The deposit spells it out at every use and one of those
    uses inverts the fraction, so only the plain form lives here.
    """
    scaled = (value / threshold) ** exponent
    return float(scaled / (1.0 + scaled))


class _GrowthHormone(EndocrinePartition):
    """Shared standing for the five organs and the dose of this axis."""

    axis = AXIS


class SecretagogueExposure(_GrowthHormone):
    """The ghrelin or agonist dose, published so a scenario can turn it."""

    name = "secretagogue_exposure"

    def provided_signals(self) -> frozenset[str]:
        return frozenset({SECRETAGOGUE_EXPOSURE})

    def signal_units(self) -> Mapping[str, str]:
        return {SECRETAGOGUE_EXPOSURE: DIMENSIONLESS}

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        return OrganDerivatives(
            derivatives={},
            signals={SECRETAGOGUE_EXPOSURE: self.parameters.require("GHS")},
        )


class Somatotrophs(_GrowthHormone):
    """Pituitary growth-hormone cells: driven, dosed, and disinhibited.

    Three secretory terms and a clearance. The releasing hormone drives
    secretion through a steep Hill (n1 = 5) on the endogenous and injected
    pools together; the secretagogue adds a term of its own; and the third
    term is disinhibition, where periventricular somatostatin divides the
    drive and the secretagogue raises a gain that appears above and below
    the line. That third term is why the secretagogue both stimulates
    directly and blunts somatostatin's restraint.
    """

    name = "somatotrophs"

    def required_pools(self) -> frozenset[str]:
        return frozenset(
            {
                "plasma_growth_hormone",
                "periventricular_somatostatin",
                "hypophyseal_portal_ghrh",
                "injected_ghrh",
            }
        )

    def contributed_pools(self) -> frozenset[str]:
        return frozenset({"plasma_growth_hormone"})

    def required_signals(self) -> frozenset[str]:
        return frozenset({SECRETAGOGUE_EXPOSURE})

    def required_signal_units(self) -> Mapping[str, str]:
        return {SECRETAGOGUE_EXPOSURE: DIMENSIONLESS}

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        dose = signals[SECRETAGOGUE_EXPOSURE]
        releasing = inputs["hypophyseal_portal_ghrh"] + inputs["injected_ghrh"]
        restraint = (
            inputs["periventricular_somatostatin"] / p.require("t2")
        ) ** p.require("n2")
        gain = p.require("g1") * _hill(dose, p.require("tg1"), p.require("ng1"))

        secretion = p.require("kr1") * (
            _hill(releasing, p.require("t1"), p.require("n1"))
            + p.require("g0") * _hill(dose, p.require("tg0"), p.require("ng0"))
            + (1.0 + gain) / (1.0 + restraint + gain)
        )
        return OrganDerivatives(
            derivatives={},
            fluxes={
                "plasma_growth_hormone": (
                    secretion - p.require("k1") * inputs["plasma_growth_hormone"]
                )
                / p.require("time_scale")
            },
        )


class PeriventricularNucleus(_GrowthHormone):
    """Periventricular somatostatin: the arm that answers to growth hormone.

    A basal secretion plus a Hill term in growth hormone, against a
    first-order loss. This is the axis's long negative feedback, and
    separating it from the arcuate nucleus is the partition's main claim:
    the two somatostatin pools have different inputs and different targets.
    """

    name = "periventricular_nucleus"

    def required_pools(self) -> frozenset[str]:
        return frozenset({"plasma_growth_hormone", "periventricular_somatostatin"})

    def contributed_pools(self) -> frozenset[str]:
        return frozenset({"periventricular_somatostatin"})

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        driven = p.require("kr4") * _hill(
            inputs["plasma_growth_hormone"], p.require("t5"), p.require("n5")
        )
        return OrganDerivatives(
            derivatives={},
            fluxes={
                "periventricular_somatostatin": (
                    driven
                    + p.require("S_basal")
                    - p.require("k4") * inputs["periventricular_somatostatin"]
                )
                / p.require("time_scale")
            },
        )


class ArcuateSomatostatinNeurons(_GrowthHormone):
    """Arcuate somatostatin: the arm that answers to releasing hormone.

    No basal term and no growth-hormone input: this pool is driven only by
    the releasing hormone whose neurons it then restrains, which is the
    short loop inside the hypothalamus.
    """

    name = "arcuate_somatostatin_neurons"

    def required_pools(self) -> frozenset[str]:
        return frozenset(
            {"hypophyseal_portal_ghrh", "injected_ghrh", "arcuate_somatostatin"}
        )

    def contributed_pools(self) -> frozenset[str]:
        return frozenset({"arcuate_somatostatin"})

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        releasing = inputs["hypophyseal_portal_ghrh"] + inputs["injected_ghrh"]
        driven = p.require("kr2") * _hill(releasing, p.require("t3"), p.require("n3"))
        return OrganDerivatives(
            derivatives={},
            fluxes={
                "arcuate_somatostatin": (
                    driven - p.require("k2") * inputs["arcuate_somatostatin"]
                )
                / p.require("time_scale")
            },
        )


class ArcuateGhrhNeurons(_GrowthHormone):
    """Releasing-hormone neurons, gated by both somatostatin pools at once.

    The encoding sums the two pools before the Hill: the neurons cannot tell
    which nucleus a molecule came from. The secretagogue raises a gain here
    too, by the same above-and-below-the-line form as in the somatotrophs.
    The injected bolus enters this pool directly, which is how an
    intravenous dose reaches the pituitary in this model.
    """

    name = "arcuate_ghrh_neurons"

    def required_pools(self) -> frozenset[str]:
        return frozenset(
            {
                "periventricular_somatostatin",
                "arcuate_somatostatin",
                "hypophyseal_portal_ghrh",
                "injected_ghrh",
            }
        )

    def contributed_pools(self) -> frozenset[str]:
        return frozenset({"hypophyseal_portal_ghrh"})

    def required_signals(self) -> frozenset[str]:
        return frozenset({SECRETAGOGUE_EXPOSURE})

    def required_signal_units(self) -> Mapping[str, str]:
        return {SECRETAGOGUE_EXPOSURE: DIMENSIONLESS}

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        dose = signals[SECRETAGOGUE_EXPOSURE]
        somatostatin = (
            inputs["periventricular_somatostatin"] + inputs["arcuate_somatostatin"]
        )
        restraint = (somatostatin / p.require("t4")) ** p.require("n4")
        gain = p.require("g2") * _hill(dose, p.require("tg2"), p.require("ng2"))

        secretion = p.require("kr3") * (1.0 + gain) / (1.0 + restraint + gain)
        return OrganDerivatives(
            derivatives={},
            fluxes={
                "hypophyseal_portal_ghrh": (
                    secretion
                    + inputs["injected_ghrh"]
                    - p.require("k3") * inputs["hypophyseal_portal_ghrh"]
                )
                / p.require("time_scale")
            },
        )


class GhrhBolus(_GrowthHormone):
    """The injected releasing-hormone dose: a timed infusion and a clearance.

    The deposit's experiment. `inject` is a rectangular window, so both its
    edges are declared as breakpoints: a 0.2 h infusion inside a 12 h run is
    exactly the narrow feature an adaptive solver steps over, and the
    reference's own grid test shows what the missed spike looks like.
    """

    name = "ghrh_bolus"

    def required_pools(self) -> frozenset[str]:
        return frozenset({"injected_ghrh"})

    def contributed_pools(self) -> frozenset[str]:
        return frozenset({"injected_ghrh"})

    def breakpoints(self) -> tuple[float, ...]:
        onset = self.parameters.require("onset")
        return (
            onset * TIME_SCALE,
            (onset + self.parameters.require("duration")) * TIME_SCALE,
        )

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        onset = p.require("onset")
        hours = t / TIME_SCALE
        # Closed on both sides, as the encoding's piecewise is.
        infusing = onset <= hours <= onset + p.require("duration")
        return OrganDerivatives(
            derivatives={},
            fluxes={
                "injected_ghrh": (
                    (p.require("C") if infusing else 0.0)
                    - p.require("kghr") * inputs["injected_ghrh"]
                )
                / p.require("time_scale")
            },
        )


def growth_hormone_modules() -> dict[str, OrganSimulator]:
    """The six modules, initialised and validated, keyed by name."""
    built: list[tuple[OrganSimulator, ParameterSet]] = [
        (SecretagogueExposure(), SECRETAGOGUE_PARAMETERS),
        (Somatotrophs(), SOMATOTROPH_PARAMETERS),
        (PeriventricularNucleus(), PERIVENTRICULAR_PARAMETERS),
        (ArcuateSomatostatinNeurons(), ARCUATE_SOMATOSTATIN_PARAMETERS),
        (ArcuateGhrhNeurons(), ARCUATE_GHRH_PARAMETERS),
        (GhrhBolus(), BOLUS_PARAMETERS),
    ]
    modules: dict[str, OrganSimulator] = {}
    for module, parameters in built:
        module.initialize(parameters, module.initial_state())
        module.validate()
        modules[module.name] = module
    return modules


def growth_hormone_compartment(
    values: dict[str, float] | None = None,
) -> BloodCompartment:
    """The five pools, at the reference's initial state."""
    values = values or {}
    unknown = sorted(set(values) - set(INITIAL_POOLS))
    if unknown:
        raise KeyError(
            f"not pools of the growth-hormone axis: {unknown}. "
            f"Available: {sorted(INITIAL_POOLS)}"
        )
    return BloodCompartment(
        pools={
            name: Pool(
                name=name, value=values.get(name, INITIAL_POOLS[name]), unit=unit
            )
            for name, unit in POOL_UNITS.items()
        }
    )


def growth_hormone_system(pools: dict[str, float] | None = None) -> CouplingEngine:
    """The assembled axis, at the reference's initial state unless overridden."""
    return CouplingEngine(
        modules=growth_hormone_modules(), blood=growth_hormone_compartment(pools)
    )


#: EVA's pool names against the reference's own symbols.
REFERENCE_NAMES: dict[str, str] = {
    "plasma_growth_hormone": "GH",
    "periventricular_somatostatin": "SRIF_PeV",
    "arcuate_somatostatin": "SRIF_ArC",
    "hypophyseal_portal_ghrh": "GHRH",
    "injected_ghrh": "ghr_GHRH",
}


def initial_derivatives() -> dict[str, float]:
    """The partition's derivatives at the reference's initial state, per hour."""
    engine = growth_hormone_system()
    rates = engine.assemble_rhs()(0.0, engine.initial_vector())
    per_hour = {
        name: float(value) * TIME_SCALE
        for name, value in zip(engine.variable_names(), rates, strict=True)
    }
    return {symbol: per_hour[eva] for eva, symbol in REFERENCE_NAMES.items()}


def run_growth_hormone_axis(*, t_end: float, samples: int) -> dict[str, np.ndarray]:
    """Integrate the assembled axis and report it under the reference's names."""
    engine = growth_hormone_system()
    trajectory = engine.run((0.0, t_end), np.linspace(0.0, t_end, samples))
    rows = {name: trajectory.y[index] for index, name in enumerate(trajectory.names)}
    trace: dict[str, np.ndarray] = {"time": trajectory.time / TIME_SCALE}
    trace.update({symbol: rows[eva] for eva, symbol in REFERENCE_NAMES.items()})
    return trace
