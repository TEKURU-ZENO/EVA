"""The coupling engine: the only path between organ modules.

These tests use toy modules with analytic answers rather than the real organs.
If the engine cannot route a constant source and a first-order sink to their
known steady state, nothing it does with Dalla Man's equations can be trusted.
"""

from typing import ClassVar

import numpy as np
import pytest

from backend.digital_human.state.schema import OrganState, ParameterSet, Pool
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.coupling.blood import BloodCompartment
from backend.simulation.coupling.engine import CouplingEngine
from backend.simulation.solvers.integrator import NonPhysicalState

K_SINK = 0.1
SOURCE_RATE = 1.0


def _params() -> ParameterSet:
    return ParameterSet(values={"k": K_SINK}, units={"k": "1/min"}, unsourced=["k"])


class Source(OrganSimulator):
    """Adds a constant rate to the glucose pool. No state of its own."""

    name = "source"

    def required_pools(self):
        return frozenset()

    def contributed_pools(self):
        return frozenset({"plasma_glucose"})

    def initial_state(self):
        return OrganState(variables={}, units={})

    def _compute(self, t, inputs, state, signals):
        return OrganDerivatives(derivatives={}, fluxes={"plasma_glucose": SOURCE_RATE})

    def get_outputs(self):
        return {"rate": SOURCE_RATE}

    def validate(self):
        return None


class Sink(OrganSimulator):
    """Removes a first-order fraction, and counts what it has removed."""

    name = "sink"

    def required_pools(self):
        return frozenset({"plasma_glucose"})

    def contributed_pools(self):
        return frozenset({"plasma_glucose"})

    def initial_state(self):
        return OrganState(variables={"removed": 0.0}, units={"removed": "mg/dL"})

    def _compute(self, t, inputs, state, signals):
        outflow = K_SINK * inputs["plasma_glucose"]
        return OrganDerivatives(
            derivatives={"removed": outflow},
            fluxes={"plasma_glucose": -outflow},
        )

    def get_outputs(self):
        return {}

    def validate(self):
        return None


class PoolSpy(Sink):
    """Records exactly which pool keys it was handed."""

    name = "spy"
    seen: ClassVar[set[str]] = set()

    def _compute(self, t, inputs, state, signals):
        type(self).seen = set(inputs.keys())
        return super()._compute(t, inputs, state, signals)


class UndeclaredFlux(Source):
    name = "undeclared"

    def _compute(self, t, inputs, state, signals):
        return OrganDerivatives(derivatives={}, fluxes={"portal_insulin": 1.0})


def _engine(modules: dict[str, OrganSimulator], glucose: float = 0.0):
    blood = BloodCompartment(
        pools={
            "plasma_glucose": Pool(name="plasma_glucose", value=glucose, unit="mg/dL"),
            "portal_insulin": Pool(name="portal_insulin", value=0.0, unit="pmol/L"),
        }
    )
    for module in modules.values():
        module.initialize(_params(), module.initial_state())
    return CouplingEngine(modules=modules, blood=blood)


def test_two_modules_exchange_through_pool():
    """Constant source plus first-order sink: steady state is rate/k."""
    engine = _engine({"source": Source(), "sink": Sink()}, glucose=0.0)
    t_eval = np.linspace(0.0, 400.0, 401)

    traj = engine.run(t_span=(0.0, 400.0), t_eval=t_eval, rtol=1e-12, atol=1e-14)

    expected_steady_state = SOURCE_RATE / K_SINK
    assert traj["plasma_glucose"][-1] == pytest.approx(expected_steady_state, rel=1e-8)

    # The analytic transient, not just the endpoint.
    analytic = expected_steady_state * (1.0 - np.exp(-K_SINK * t_eval))
    np.testing.assert_allclose(traj["plasma_glucose"], analytic, rtol=1e-8, atol=1e-8)


def test_modules_receive_only_declared_pools():
    engine = _engine({"spy": PoolSpy()}, glucose=94.0)
    engine.run(t_span=(0.0, 1.0), t_eval=np.linspace(0.0, 1.0, 3))

    assert PoolSpy.seen == {"plasma_glucose"}


def test_flux_to_undeclared_pool_raises():
    engine = _engine({"bad": UndeclaredFlux()})

    with pytest.raises(KeyError) as excinfo:
        engine.assemble_rhs()(0.0, engine.initial_vector())

    assert "portal_insulin" in str(excinfo.value)


def test_state_vector_round_trips():
    modules = {"source": Source(), "sink": Sink()}
    engine = _engine(modules, glucose=94.6809)

    vector = engine.initial_vector()
    unpacked = engine.unpack(vector)

    assert unpacked.pools["plasma_glucose"] == pytest.approx(94.6809)
    assert unpacked.organs["sink"].variables == {"removed": 0.0}
    assert unpacked.organs["source"].variables == {}
    assert engine.variable_names() == [
        "plasma_glucose",
        "portal_insulin",
        "sink.removed",
    ]


def test_unknown_pool_in_blood_is_rejected():
    """A module requiring a pool the blood does not have must fail at wiring."""

    class NeedsMissingPool(Sink):
        name = "needs_missing"

        def required_pools(self):
            return frozenset({"cerebrospinal_glucose"})

    with pytest.raises(KeyError) as excinfo:
        _engine({"m": NeedsMissingPool()})

    assert "cerebrospinal_glucose" in str(excinfo.value)


class Drain(OrganSimulator):
    """Removes glucose at a constant rate, past zero if left alone."""

    name = "drain"

    def required_pools(self):
        return frozenset()

    def contributed_pools(self):
        return frozenset({"plasma_glucose"})

    def initial_state(self):
        return OrganState(variables={}, units={})

    def _compute(self, t, inputs, state, signals):
        return OrganDerivatives(derivatives={}, fluxes={"plasma_glucose": -1.0})

    def get_outputs(self):
        return {"rate": -1.0}

    def validate(self):
        return None


def test_a_pool_driven_negative_is_detected():
    """A mass pool going negative must stop the run, in every real run.

    `integrate` has had a non-negativity guard since Task 4 and a test that
    proves it works. Nothing passed it: neither the engine nor the experiment
    runner supplied the indices, so the guard was never engaged by any code
    path that produces a result. The mechanism was tested and inert.
    """
    drain = Drain()
    drain.initialize(_params(), drain.initial_state())
    engine = CouplingEngine(
        modules={"drain": drain},
        blood=BloodCompartment(
            pools={
                "plasma_glucose": Pool(name="plasma_glucose", value=5.0, unit="mg/kg")
            }
        ),
    )

    with pytest.raises(NonPhysicalState, match="plasma_glucose"):
        engine.run(
            t_span=(0.0, 20.0),
            t_eval=np.linspace(0.0, 20.0, 21),
            rtol=1e-9,
            atol=1e-11,
        )


def test_a_module_declares_which_of_its_own_state_cannot_go_negative():
    """Not every state variable is a mass.

    Remote insulin action and the beta-cell's dynamic signal are deviations
    from basal and legitimately go negative, so the engine cannot assume the
    whole vector is non-negative. Each module says which of its variables are
    masses; the pools always are.
    """
    from backend.organs.gastrointestinal.gut import Gut, Meal
    from backend.organs.periphery.periphery import Periphery

    assert Gut(meal=Meal(dose_mg=1.0)).non_negative_state() == frozenset(
        {"Q_sto1", "Q_sto2", "Q_gut"}
    )
    assert Periphery().non_negative_state() == frozenset()


def test_engine_hands_back_a_module_by_key():
    """Provenance tooling needs the assembled modules without reaching inside.

    Without this, anything reporting on a built system reads `_modules`, and a
    private attribute with outside callers is no longer private.
    """
    sink = Sink()
    engine = _engine({"sink": sink})

    assert engine.module("sink") is sink
    with pytest.raises(KeyError, match="no module"):
        engine.module("absent")
