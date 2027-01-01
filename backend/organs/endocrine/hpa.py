"""The hypothalamic-pituitary-adrenal axis, as four organs and a stressor.

Gupta 2007 in four states: corticotropin-releasing hormone from the
hypothalamus, corticotropin from the anterior pituitary, cortisol from the
adrenal cortex, and the glucocorticoid receptor whose bound complex -- not
cortisol itself -- closes the pituitary's feedback. That last state is why
this model was pinned rather than a simpler one: WP-07 asks for receptor
mechanisms where evidence supports them, and here the receptor is the
mechanism the paper exists to add.

**The hormones are pools, not signals.** A hormone in blood is a mass in a
shared compartment that several organs draw on, which is what EVA's pools
are for; and the axis is a loop, which the signal graph may not contain.
Making cortisol a signal would put adrenal-to-hypothalamus-to-pituitary-to-
adrenal into a graph that must be acyclic, and the engine would refuse the
system. The receptor stays a module state, because a receptor is
intracellular and nothing else reads it but the pituitary, which reads it as
a signal.

**Units: there are none.** The deposit declares no unit for any of the four
states, and the paper normalises. Everything here is dimensionless, and a
module that claimed pg/mL would be inventing a scale. Only shapes and ratios
from this axis may be compared with data.

**Time is hours in the reference and seconds here.** Every rate is divided by
`time_scale`, 3600 s/h, exactly as the cardiovascular modules divide by 60.

**Provenance.** Transcribed from the committed
`models/published/endocrine/hpa/MODEL1006230036.xml`:

    rate rule  c  -> Hypothalamus
    rate rule  a  -> AnteriorPituitary
    rate rule  o  -> AdrenalCortex
    rate rule  r  -> GlucocorticoidReceptor
    assignment f  -> CircadianStressor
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
    "GLUCOCORTICOID_RECEPTOR_OCCUPANCY",
    "HYPOTHALAMUS_PARAMETERS",
    "INITIAL_POOLS",
    "PITUITARY_PARAMETERS",
    "PSYCHOSOCIAL_STRESS",
    "RECEPTOR_PARAMETERS",
    "RECEPTOR_STATE",
    "REFERENCE_NAMES",
    "STRESSOR_PARAMETERS",
    "AdrenalCortex",
    "AnteriorPituitary",
    "CircadianStressor",
    "GlucocorticoidReceptor",
    "Hypothalamus",
    "hpa_compartment",
    "hpa_modules",
    "hpa_system",
    "initial_derivatives",
    "run_hpa_axis",
]

#: The axis key in `endocrine_reference`, and the citation that travels with
#: every parameter set below.
AXIS = "hpa"
CITATION = endocrine_reference.axis(AXIS).citation

#: The stress forcing's signal. Named for what it is in the paper, a
#: psychosocial stressor, rather than `f`.
PSYCHOSOCIAL_STRESS = "psychosocial_stress_input"

#: Free glucocorticoid receptor, read by the pituitary as the other half of
#: its bound complex.
GLUCOCORTICOID_RECEPTOR_OCCUPANCY = "glucocorticoid_receptor_occupancy"

#: The hours at which the encoding's stress windows open and close. Five
#: one-hour pulses, then nothing: the piecewise has no period, so the axis is
#: unstressed from hour 17 onward and on every later day.
STRESS_WINDOWS: tuple[tuple[float, float], ...] = (
    (0.0, 1.0),
    (4.0, 5.0),
    (8.0, 9.0),
    (12.0, 13.0),
    (16.0, 17.0),
)

#: The reference's own initial values for the three hormone pools.
INITIAL_POOLS: dict[str, float] = {
    "hypophyseal_portal_crh": 0.6,
    "plasma_corticotropin": 0.055,
    "plasma_cortisol": 0.055,
}

#: Dimensionless, every one. See the module docstring.
POOL_UNITS: dict[str, str] = dict.fromkeys(INITIAL_POOLS, DIMENSIONLESS)


def _parameters(values: dict[str, float]) -> ParameterSet:
    return hourly_parameters(AXIS, values)


STRESSOR_PARAMETERS = _parameters({})
HYPOTHALAMUS_PARAMETERS = _parameters({"ki1": 0.1, "kcd": 1.0})
PITUITARY_PARAMETERS = _parameters({"ki2": 0.1, "kad": 10.0})
RECEPTOR_PARAMETERS = _parameters({"k": 0.001, "kcr": 0.05, "krd": 0.9})
#: The adrenal cortex has no parameter of its own: `do/dt = a - o` is a unit
#: gain against a unit clearance, in the reference's normalised variables.
ADRENAL_PARAMETERS = _parameters({})


class _Hpa(EndocrinePartition):
    """Shared standing for the four organs and the stressor of this axis."""

    axis = AXIS


class CircadianStressor(_Hpa):
    """The encoding's stress schedule: five one-hour pulses in a day.

    A module of its own so that the schedule is visible and replaceable
    rather than buried in the hypothalamus, and so that the discontinuities
    are declared where the solver can see them.
    """

    name = "circadian_stressor"

    def provided_signals(self) -> frozenset[str]:
        return frozenset({PSYCHOSOCIAL_STRESS})

    def signal_units(self) -> Mapping[str, str]:
        return {PSYCHOSOCIAL_STRESS: DIMENSIONLESS}

    def breakpoints(self) -> tuple[float, ...]:
        """Both edges of every window, in seconds.

        Without these an adaptive solver steps across a one-hour pulse in a
        24-hour run and reports success, which is the failure `breakpoints`
        exists for.
        """
        edges: list[float] = []
        for opens, closes in STRESS_WINDOWS:
            edges.extend((opens * TIME_SCALE, closes * TIME_SCALE))
        return tuple(edges)

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        hours = t / TIME_SCALE
        # Strict on both sides, as the encoding's piecewise is: at exactly
        # hour 0 the stressor is off.
        stressed = any(opens < hours < closes for opens, closes in STRESS_WINDOWS)
        return OrganDerivatives(
            derivatives={},
            signals={PSYCHOSOCIAL_STRESS: 1.0 if stressed else 0.0},
        )


class Hypothalamus(_Hpa):
    """Corticotropin-releasing hormone, driven by stress and braked by cortisol.

    `dc/dt = (1 + f)/(1 + o/ki1) - kcd*c`. The stressor adds to a unit basal
    drive; cortisol divides it. This is the axis's long feedback, and it acts
    on free cortisol rather than on the bound complex -- the pituitary's does
    the opposite, which is the asymmetry the paper builds on.
    """

    name = "hypothalamus"

    def required_pools(self) -> frozenset[str]:
        return frozenset({"hypophyseal_portal_crh", "plasma_cortisol"})

    def contributed_pools(self) -> frozenset[str]:
        return frozenset({"hypophyseal_portal_crh"})

    def required_signals(self) -> frozenset[str]:
        return frozenset({PSYCHOSOCIAL_STRESS})

    def required_signal_units(self) -> Mapping[str, str]:
        return {PSYCHOSOCIAL_STRESS: DIMENSIONLESS}

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        releasing_hormone = inputs["hypophyseal_portal_crh"]
        cortisol = inputs["plasma_cortisol"]
        secretion = (1.0 + signals[PSYCHOSOCIAL_STRESS]) / (
            1.0 + cortisol / p.require("ki1")
        )
        return OrganDerivatives(
            derivatives={},
            fluxes={
                "hypophyseal_portal_crh": (
                    secretion - p.require("kcd") * releasing_hormone
                )
                / p.require("time_scale")
            },
        )


class AnteriorPituitary(_Hpa):
    """Corticotropin, driven by the releasing hormone and braked by the complex.

    `da/dt = c/(1 + o*r/ki2) - kad*a`. What inhibits it is the product of
    cortisol and free receptor, not cortisol: with no receptor there is no
    inhibition however much cortisol is present.
    """

    name = "anterior_pituitary"

    def required_pools(self) -> frozenset[str]:
        return frozenset(
            {"hypophyseal_portal_crh", "plasma_corticotropin", "plasma_cortisol"}
        )

    def contributed_pools(self) -> frozenset[str]:
        return frozenset({"plasma_corticotropin"})

    def required_signals(self) -> frozenset[str]:
        return frozenset({GLUCOCORTICOID_RECEPTOR_OCCUPANCY})

    def required_signal_units(self) -> Mapping[str, str]:
        return {GLUCOCORTICOID_RECEPTOR_OCCUPANCY: DIMENSIONLESS}

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        bound = inputs["plasma_cortisol"] * signals[GLUCOCORTICOID_RECEPTOR_OCCUPANCY]
        secretion = inputs["hypophyseal_portal_crh"] / (1.0 + bound / p.require("ki2"))
        return OrganDerivatives(
            derivatives={},
            fluxes={
                "plasma_corticotropin": (
                    secretion - p.require("kad") * inputs["plasma_corticotropin"]
                )
                / p.require("time_scale")
            },
        )


class AdrenalCortex(_Hpa):
    """Cortisol, secreted under corticotropin and cleared first order.

    `do/dt = a - o`. A unit gain against a unit clearance: in the reference's
    normalised variables the cortex has no parameter of its own, which is
    worth saying out loud rather than leaving as an empty parameter set.
    """

    name = "adrenal_cortex"

    def required_pools(self) -> frozenset[str]:
        return frozenset({"plasma_corticotropin", "plasma_cortisol"})

    def contributed_pools(self) -> frozenset[str]:
        return frozenset({"plasma_cortisol"})

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        return OrganDerivatives(
            derivatives={},
            fluxes={
                "plasma_cortisol": (
                    inputs["plasma_corticotropin"] - inputs["plasma_cortisol"]
                )
                / self.parameters.require("time_scale")
            },
        )


class GlucocorticoidReceptor(_Hpa):
    """Free receptor, upregulated by its own bound complex.

    `dr/dt = (o*r)^2/(k + (o*r)^2) + kcr - krd*r`. A Hill term of order two in
    the bound complex, a basal synthesis, and a first-order loss. The
    positive feedback in that first term is what makes the axis bistable in
    the paper; reproducing one trajectory does not demonstrate the
    bistability, and nothing here claims it.
    """

    name = "glucocorticoid_receptor"

    def required_pools(self) -> frozenset[str]:
        return frozenset({"plasma_cortisol"})

    def provided_signals(self) -> frozenset[str]:
        return frozenset({GLUCOCORTICOID_RECEPTOR_OCCUPANCY})

    def signal_units(self) -> Mapping[str, str]:
        return {GLUCOCORTICOID_RECEPTOR_OCCUPANCY: DIMENSIONLESS}

    def non_negative_state(self) -> frozenset[str]:
        """A negative receptor density would make the Hill term meaningless."""
        return frozenset({"glucocorticoid_receptor"})

    def initial_state(self) -> OrganState:
        return OrganState(
            variables={"glucocorticoid_receptor": 0.01},
            units={"glucocorticoid_receptor": DIMENSIONLESS},
        )

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        p = self.parameters
        receptor = state.variables["glucocorticoid_receptor"]
        bound = inputs["plasma_cortisol"] * receptor
        squared = bound * bound
        synthesis = squared / (p.require("k") + squared)
        return OrganDerivatives(
            derivatives={
                "glucocorticoid_receptor": (
                    synthesis + p.require("kcr") - p.require("krd") * receptor
                )
                / p.require("time_scale")
            },
            signals={GLUCOCORTICOID_RECEPTOR_OCCUPANCY: receptor},
        )


def hpa_modules() -> dict[str, OrganSimulator]:
    """The five modules, initialised and validated, keyed by name."""
    built: list[tuple[OrganSimulator, ParameterSet]] = [
        (CircadianStressor(), STRESSOR_PARAMETERS),
        (Hypothalamus(), HYPOTHALAMUS_PARAMETERS),
        (AnteriorPituitary(), PITUITARY_PARAMETERS),
        (AdrenalCortex(), ADRENAL_PARAMETERS),
        (GlucocorticoidReceptor(), RECEPTOR_PARAMETERS),
    ]
    modules: dict[str, OrganSimulator] = {}
    for module, parameters in built:
        module.initialize(parameters, module.initial_state())
        module.validate()
        modules[module.name] = module
    return modules


def hpa_compartment(values: dict[str, float] | None = None) -> BloodCompartment:
    """The three hormone pools, at the reference's initial state."""
    values = values or {}
    unknown = sorted(set(values) - set(INITIAL_POOLS))
    if unknown:
        raise KeyError(
            f"not pools of the HPA axis: {unknown}. Available: {sorted(INITIAL_POOLS)}"
        )
    return BloodCompartment(
        pools={
            name: Pool(
                name=name, value=values.get(name, INITIAL_POOLS[name]), unit=unit
            )
            for name, unit in POOL_UNITS.items()
        }
    )


def hpa_system(pools: dict[str, float] | None = None) -> CouplingEngine:
    """The assembled axis, at the reference's initial state unless overridden."""
    return CouplingEngine(modules=hpa_modules(), blood=hpa_compartment(pools))


#: How EVA's pool and state names map onto the reference's own symbols.
#: Written out because the reference calls them `c`, `a`, `o` and `r`, and a
#: comparison has to say which is which somewhere.
#:
#: The receptor's key is dotted because it is a module's own state and the
#: engine qualifies those with the module name, while a pool stands alone.
#: Built from the class attribute rather than spelled out, so renaming the
#: module cannot leave a key here that silently matches nothing.
RECEPTOR_STATE = "glucocorticoid_receptor"

REFERENCE_NAMES: dict[str, str] = {
    "hypophyseal_portal_crh": "c",
    "plasma_corticotropin": "a",
    "plasma_cortisol": "o",
    f"{GlucocorticoidReceptor.name}.{RECEPTOR_STATE}": "r",
}


def initial_derivatives() -> dict[str, float]:
    """The partition's derivatives at the reference's initial state, per hour.

    Converted back to the reference's unit so that the comparison in
    `tests/organs/test_hpa_axis.py` is against the reference's own numbers
    rather than a rescaling of them.
    """
    engine = hpa_system()
    rhs = engine.assemble_rhs()
    rates = rhs(0.0, engine.initial_vector())
    per_hour = {
        name: float(value) * TIME_SCALE
        for name, value in zip(engine.variable_names(), rates, strict=True)
    }
    return {symbol: per_hour[eva_name] for eva_name, symbol in REFERENCE_NAMES.items()}


def run_hpa_axis(*, t_end: float, samples: int) -> dict[str, np.ndarray]:
    """Integrate the assembled axis and report it under the reference's names."""
    engine = hpa_system()
    times = np.linspace(0.0, t_end, samples)
    trajectory = engine.run((0.0, t_end), times)
    rows = {name: trajectory.y[index] for index, name in enumerate(trajectory.names)}
    trace: dict[str, np.ndarray] = {"time": trajectory.time / TIME_SCALE}
    trace.update(
        {symbol: rows[eva_name] for eva_name, symbol in REFERENCE_NAMES.items()}
    )
    return trace
