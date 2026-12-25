"""The organ contract, and the isolation it is there to enforce.

The design's section 4 anti-goal is that modules must not reach into each
other: if they can, the equivalence test in Task 10 passes while proving
nothing about the coupling engine. These tests make that structural.
"""

import pytest

from backend.digital_human.state.schema import OrganState, ParameterSet
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator


class FakeOrgan(OrganSimulator):
    """Two state variables, one declared input pool, one declared output."""

    name = "fake"

    def required_pools(self) -> frozenset[str]:
        return frozenset({"plasma_glucose"})

    def contributed_pools(self) -> frozenset[str]:
        return frozenset({"plasma_glucose"})

    def initial_state(self) -> OrganState:
        return OrganState(
            variables={"a": 1.0, "b": 2.0},
            units={"a": "mg/kg", "b": "mg/kg"},
        )

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        glucose = inputs["plasma_glucose"]
        return OrganDerivatives(
            derivatives={"a": -0.1 * state.variables["a"], "b": 0.0},
            fluxes={"plasma_glucose": -0.01 * glucose},
        )

    def get_outputs(self):
        return {"a_decay": -0.1}

    def validate(self) -> None:
        return None


class MutatingOrgan(FakeOrgan):
    name = "mutating"

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        inputs["plasma_glucose"] = 0.0  # must not be possible
        return super()._compute(t, inputs, state, signals)


class UndeclaredFluxOrgan(FakeOrgan):
    name = "undeclared"

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        return OrganDerivatives(
            derivatives={"a": 0.0, "b": 0.0},
            fluxes={"plasma_insulin": 1.0},  # never declared
        )


@pytest.fixture
def fake_organ():
    organ = FakeOrgan()
    organ.initialize(
        ParameterSet(values={"k": 0.1}, units={"k": "1/min"}, unsourced=["k"]),
        FakeOrgan().initial_state(),
    )
    return organ


def test_contract_conformance(fake_organ, assert_conforms_to_contract):
    assert_conforms_to_contract(fake_organ)


def test_organ_cannot_mutate_inputs(fake_organ):
    """Enforced by the type the base class hands down, not by convention."""
    organ = MutatingOrgan()
    organ.initialize(
        ParameterSet(values={"k": 0.1}, units={"k": "1/min"}, unsourced=["k"]),
        organ.initial_state(),
    )

    with pytest.raises(TypeError):
        organ.step(0.0, {"plasma_glucose": 94.0}, organ.initial_state())


def test_flux_to_undeclared_pool_raises(fake_organ):
    organ = UndeclaredFluxOrgan()
    organ.initialize(
        ParameterSet(values={"k": 0.1}, units={"k": "1/min"}, unsourced=["k"]),
        organ.initial_state(),
    )

    with pytest.raises(KeyError) as excinfo:
        organ.step(0.0, {"plasma_glucose": 94.0}, organ.initial_state())

    assert "plasma_insulin" in str(excinfo.value)


def test_missing_required_pool_raises(fake_organ):
    with pytest.raises(KeyError) as excinfo:
        fake_organ.step(0.0, {}, fake_organ.initial_state())

    assert "plasma_glucose" in str(excinfo.value)
