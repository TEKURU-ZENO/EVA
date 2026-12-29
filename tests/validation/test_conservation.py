"""Conservation a module declares, checked by a validator that knows no organs.

`backend/validation/balance.py` closes the glucose book, and it does so by
knowing glucose: which pools store it, and which `get_outputs` keys of which
organs mean production and disposal. That knowledge is correct and it is in
the wrong place. A second quantity -- insulin, a drug, sodium -- needs a
second hand-written validator, and the first validator silently stops
covering a module that renames an output.

Contract V2 moves the knowledge into the module. A module declares the
quantities it stores and the rates by which it adds to or removes from the
system, and one validator closes any declared book.
"""

import numpy as np
import pytest

from backend.digital_human.state.schema import OrganState, ParameterSet, Pool
from backend.simulation.core.capability import Capability, UndeclaredCapability
from backend.simulation.core.conservation import ConservedQuantity
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.coupling.blood import BloodCompartment
from backend.simulation.coupling.engine import CouplingEngine
from backend.validation.conservation import quantity_balance_residual

K_SINK = 0.1
SOURCE_RATE = 2.0


class Source(OrganSimulator):
    """Adds sugar to the pool at a constant rate, and says so."""

    name = "source"

    def capabilities(self) -> frozenset[Capability]:
        return frozenset({Capability.CONSERVATION})

    def conserved_quantities(self) -> tuple[ConservedQuantity, ...]:
        return (
            ConservedQuantity(
                name="sugar",
                pools=frozenset({"plasma_glucose"}),
                produces=frozenset({"inflow"}),
                disposes=frozenset(),
            ),
        )

    def required_pools(self) -> frozenset[str]:
        return frozenset()

    def contributed_pools(self) -> frozenset[str]:
        return frozenset({"plasma_glucose"})

    def initial_state(self) -> OrganState:
        return OrganState(variables={}, units={})

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        return OrganDerivatives(derivatives={}, fluxes={"plasma_glucose": SOURCE_RATE})

    def get_outputs(self):
        return {"inflow": SOURCE_RATE}

    def validate(self) -> None:
        return None


class Sink(OrganSimulator):
    """Removes a first-order fraction, and reports what it removed."""

    name = "sink"

    def __init__(self) -> None:
        self._outflow = 0.0

    def capabilities(self) -> frozenset[Capability]:
        return frozenset({Capability.CONSERVATION})

    def conserved_quantities(self) -> tuple[ConservedQuantity, ...]:
        return (
            ConservedQuantity(
                name="sugar",
                pools=frozenset({"tissue_glucose"}),
                produces=frozenset(),
                disposes=frozenset({"outflow"}),
            ),
        )

    def required_pools(self) -> frozenset[str]:
        return frozenset({"plasma_glucose"})

    def contributed_pools(self) -> frozenset[str]:
        return frozenset({"plasma_glucose"})

    def initial_state(self) -> OrganState:
        return OrganState(variables={}, units={})

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        self._outflow = K_SINK * inputs["plasma_glucose"]
        return OrganDerivatives(
            derivatives={}, fluxes={"plasma_glucose": -self._outflow}
        )

    def get_outputs(self):
        return {"outflow": self._outflow}

    def validate(self) -> None:
        return None


class OverReportingSink(Sink):
    """Removes the same amount and claims twice as much."""

    name = "liar"

    def get_outputs(self):
        return {"outflow": 2.0 * self._outflow}


class UndeclaredOutput(Source):
    """Declares a rate its `get_outputs` never reports."""

    name = "absent_output"

    def conserved_quantities(self) -> tuple[ConservedQuantity, ...]:
        return (
            ConservedQuantity(
                name="sugar",
                pools=frozenset({"plasma_glucose"}),
                produces=frozenset({"not_a_real_key"}),
                disposes=frozenset(),
            ),
        )


class SilentAboutConservation(Source):
    """Declares a quantity and no capability for it."""

    name = "silent"

    def capabilities(self) -> frozenset[Capability]:
        return frozenset()


def _engine(modules: dict[str, OrganSimulator], glucose: float = 0.0) -> CouplingEngine:
    blood = BloodCompartment(
        pools={
            "plasma_glucose": Pool(name="plasma_glucose", value=glucose, unit="mg/kg"),
            "tissue_glucose": Pool(name="tissue_glucose", value=0.0, unit="mg/kg"),
        }
    )
    params = ParameterSet(values={}, units={}, unsourced=[])
    for module in modules.values():
        module.initialize(params, module.initial_state())
    return CouplingEngine(modules=modules, blood=blood)


def _run(engine: CouplingEngine):
    t_eval = np.linspace(0.0, 200.0, 401)
    return engine.run(t_span=(0.0, 200.0), t_eval=t_eval, rtol=1e-11, atol=1e-13)


# -- aggregation ---------------------------------------------------------


def test_the_engine_unions_a_quantity_declared_by_two_modules():
    """One book, two keepers: the pools and rates merge by quantity name."""
    engine = _engine({"source": Source(), "sink": Sink()})

    quantities = engine.conserved_quantities()

    assert set(quantities) == {"sugar"}
    sugar = quantities["sugar"]
    assert sugar.pools == frozenset({"plasma_glucose", "tissue_glucose"})
    assert sugar.produces == (("source", "inflow"),)
    assert sugar.disposes == (("sink", "outflow"),)


def test_a_declared_rate_the_module_never_reports_is_refused():
    """The declaration must name a key `get_outputs` actually has."""
    with pytest.raises(KeyError) as excinfo:
        _engine({"absent_output": UndeclaredOutput()})

    assert "not_a_real_key" in str(excinfo.value)


def test_declaring_a_quantity_without_the_capability_is_refused():
    with pytest.raises(UndeclaredCapability) as excinfo:
        _engine({"silent": SilentAboutConservation()})

    assert "conservation" in str(excinfo.value)


# -- the balance itself ---------------------------------------------------


def test_an_honest_system_closes_its_book():
    """Stored change equals reported production minus reported disposal.

    The criterion is 1e-4 of throughput and not something near machine
    precision, because the residual integrates the reported rates with the
    trapezoid rule over the sampled times. At this sampling that quadrature
    contributes about 4e-6 of throughput on its own -- see the refinement
    test below, which is what establishes that the floor really is quadrature
    and not a leak. The liar test moves the residual to above 0.1, four
    orders further up, so the gate has plenty of room.
    """
    engine = _engine({"source": Source(), "sink": Sink()}, glucose=5.0)
    trajectory = _run(engine)

    residual, throughput = quantity_balance_residual(trajectory, engine, "sugar")

    assert throughput > 0.0
    assert np.max(np.abs(residual)) / throughput < 1e-4


def test_the_residual_of_an_honest_system_is_quadrature_error():
    """Refine the sampling and the residual falls like dt squared.

    Without this, the previous test's 1e-4 is a number chosen to pass. A
    residual that shrinks by about 16 when dt is quartered is the trapezoid
    rule's own error; a leak would not move at all.
    """
    engine = _engine({"source": Source(), "sink": Sink()}, glucose=5.0)

    def residual_at(samples: int) -> float:
        t_eval = np.linspace(0.0, 200.0, samples)
        trajectory = engine.run(
            t_span=(0.0, 200.0), t_eval=t_eval, rtol=1e-11, atol=1e-13
        )
        residual, _ = quantity_balance_residual(trajectory, engine, "sugar")
        return float(np.max(np.abs(residual)))

    coarse = residual_at(401)
    fine = residual_at(1601)

    assert coarse / fine == pytest.approx(16.0, rel=0.1)


def test_a_module_that_over_reports_shows_up():
    """The residual is only worth running if a false report moves it.

    The liar removes exactly what the honest sink removes, so the trajectory
    is identical; only the self-report differs. A residual computed from the
    engine's summed fluxes would stay at zero and prove nothing.
    """
    engine = _engine({"source": Source(), "liar": OverReportingSink()}, glucose=5.0)
    trajectory = _run(engine)

    residual, throughput = quantity_balance_residual(trajectory, engine, "sugar")

    assert np.max(np.abs(residual)) / throughput > 0.1


def test_asking_for_a_quantity_nobody_declared_says_so():
    engine = _engine({"source": Source(), "sink": Sink()})
    trajectory = _run(engine)

    with pytest.raises(KeyError) as excinfo:
        quantity_balance_residual(trajectory, engine, "insulin")

    assert "sugar" in str(excinfo.value)
