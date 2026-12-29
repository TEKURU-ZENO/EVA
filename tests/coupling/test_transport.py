"""Transport as one declared transfer, not two fluxes that happen to cancel.

`_Distribution` already did this by hand, with a comment explaining why: "One
number, applied with opposite signs, so the exchange cannot leak." The comment
is the specification. Every module that moves mass between two pools has to
re-derive it, and nothing catches the one that writes `+exchange` twice.

Contract V2 makes it structural. A module declares the ordered pool pairs it
transfers between and returns a single rate per pair; the engine subtracts it
from the source and adds it to the target. A sign error is no longer
expressible.
"""

from typing import ClassVar

import numpy as np
import pytest

from backend.digital_human.state.schema import OrganState, ParameterSet, Pool
from backend.simulation.core.capability import Capability
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.coupling.blood import BloodCompartment
from backend.simulation.coupling.engine import CouplingEngine

K_TRANSFER = 0.05
START = 100.0


class Pump(OrganSimulator):
    """Moves a first-order fraction of pool A into pool B."""

    name = "pump"

    def capabilities(self) -> frozenset[Capability]:
        return frozenset({Capability.TRANSPORT})

    def transported_pairs(self) -> frozenset[tuple[str, str]]:
        return frozenset({("plasma_glucose", "tissue_glucose")})

    def required_pools(self) -> frozenset[str]:
        return frozenset({"plasma_glucose"})

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def initial_state(self) -> OrganState:
        return OrganState(variables={}, units={})

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        rate = K_TRANSFER * inputs["plasma_glucose"]
        return OrganDerivatives(
            derivatives={},
            transport={("plasma_glucose", "tissue_glucose"): rate},
        )

    def get_outputs(self):
        return {}

    def validate(self) -> None:
        return None


class UndeclaredPump(Pump):
    """Returns a transfer between a pair it never declared."""

    name = "undeclared_pump"

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        return OrganDerivatives(
            derivatives={},
            transport={("tissue_glucose", "plasma_glucose"): 1.0},
        )


class RateReader(OrganSimulator):
    """Needs the summed derivative of a pool only a transport changes."""

    name = "reader"
    seen: ClassVar[list[float]] = []

    def required_pools(self) -> frozenset[str]:
        return frozenset()

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def required_signals(self) -> frozenset[str]:
        return frozenset({"rate:tissue_glucose"})

    def initial_state(self) -> OrganState:
        return OrganState(variables={}, units={})

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        type(self).seen = [signals["rate:tissue_glucose"]]
        return OrganDerivatives(derivatives={})

    def get_outputs(self):
        return {}

    def validate(self) -> None:
        return None


def _engine(modules: dict[str, OrganSimulator]) -> CouplingEngine:
    blood = BloodCompartment(
        pools={
            "plasma_glucose": Pool(name="plasma_glucose", value=START, unit="mg/kg"),
            "tissue_glucose": Pool(name="tissue_glucose", value=0.0, unit="mg/kg"),
        }
    )
    params = ParameterSet(values={}, units={}, unsourced=[])
    for module in modules.values():
        module.initialize(params, module.initial_state())
    return CouplingEngine(modules=modules, blood=blood)


def test_a_transfer_sums_to_exactly_zero_in_the_right_hand_side():
    """The structural claim, tested where it is structural.

    Not "the trajectory roughly conserves mass" -- that only says the solver
    worked. The two sides come from one number, so the derivatives must
    cancel bit-exactly, at any state, before any integration happens.
    """
    engine = _engine({"pump": Pump()})
    rhs = engine.assemble_rhs()

    for glucose in (START, 3.7, 0.0, 1e-12):
        state = engine.initial_vector()
        state[0] = glucose
        derivative = rhs(0.0, state)

        assert derivative.sum() == 0.0, f"at plasma_glucose={glucose}"


def test_the_transfer_moves_mass_the_way_it_was_declared():
    """Source falls, target rises: the pair is ordered, not symmetric."""
    engine = _engine({"pump": Pump()})
    t_eval = np.linspace(0.0, 60.0, 61)

    traj = engine.run(t_span=(0.0, 60.0), t_eval=t_eval, rtol=1e-12, atol=1e-14)

    np.testing.assert_allclose(
        traj["plasma_glucose"], START * np.exp(-K_TRANSFER * t_eval), rtol=1e-9
    )
    np.testing.assert_allclose(
        traj["tissue_glucose"],
        START * (1.0 - np.exp(-K_TRANSFER * t_eval)),
        rtol=1e-9,
        atol=1e-9,
    )


def test_a_transfer_between_an_undeclared_pair_is_refused():
    engine = _engine({"undeclared_pump": UndeclaredPump()})

    with pytest.raises(KeyError) as excinfo:
        engine.assemble_rhs()(0.0, engine.initial_vector())

    message = str(excinfo.value)
    assert "tissue_glucose" in message
    assert "transported_pairs" in message


def test_a_transport_counts_as_changing_the_pool_for_rate_signals():
    """`rate:<pool>` must see transport, or it reports a rate of zero.

    The engine finds a pool's contributors in order to run them before
    anyone who asks for its rate. A transport changes a pool without that
    pool appearing in `contributed_pools`, so a transporter the ordering
    missed would leave the consumer reading zero and never say so.
    """
    engine = _engine({"reader": RateReader(), "pump": Pump()})

    assert engine.evaluation_order() == ["pump", "reader"]

    engine.assemble_rhs()(0.0, engine.initial_vector())

    assert RateReader.seen == [pytest.approx(K_TRANSFER * START)]
