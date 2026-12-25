"""The peripheral module: glucose utilization by muscle and adipose tissue."""

import numpy as np
import pytest

from backend.digital_human.state.schema import OrganState, Pool
from backend.organs.circulatory.distribution import PLASMA_INSULIN_CONCENTRATION
from backend.organs.periphery.periphery import PERIPHERY_PARAMETERS, Periphery
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.coupling.blood import BloodCompartment
from backend.simulation.coupling.engine import CouplingEngine

#: Basal values read from BIOMD0000000379.
BASAL_TISSUE_GLUCOSE_MG_KG = 135.0
BASAL_PLASMA_INSULIN_PMOL_KG = 1.25
BASAL_INSULIN_PMOL_L = 25.0

#: Values the reference model computes at basal.
BASAL_INSULIN_INDEPENDENT_UTILIZATION = 1.0
BASAL_INSULIN_DEPENDENT_UTILIZATION = 0.748772844504839


def _periphery(remote: float = 0.0) -> Periphery:
    periphery = Periphery()
    periphery.initialize(
        PERIPHERY_PARAMETERS,
        OrganState(variables={"X": remote}, units={"X": "pmol/L"}),
    )
    return periphery


def _step(
    periphery: Periphery,
    *,
    tissue_glucose: float = BASAL_TISSUE_GLUCOSE_MG_KG,
    plasma_insulin: float = BASAL_PLASMA_INSULIN_PMOL_KG,
    insulin: float = BASAL_INSULIN_PMOL_L,
    remote: float = 0.0,
):
    return periphery.step(
        0.0,
        {"tissue_glucose": tissue_glucose, "plasma_insulin": plasma_insulin},
        OrganState(variables={"X": remote}, units={"X": "pmol/L"}),
        {PLASMA_INSULIN_CONCENTRATION: insulin},
    )


def test_insulin_independent_utilization_at_basal():
    """The brain's draw on plasma glucose is the published constant."""
    periphery = _periphery()
    result = _step(periphery)

    assert periphery.get_outputs()["insulin_independent_utilization"] == (
        BASAL_INSULIN_INDEPENDENT_UTILIZATION
    )
    assert result.fluxes["plasma_glucose"] == pytest.approx(
        -BASAL_INSULIN_INDEPENDENT_UTILIZATION, rel=1e-12
    )


def test_insulin_dependent_utilization_at_basal():
    """At basal tissue glucose and no remote insulin, the published value."""
    periphery = _periphery()
    _step(periphery)

    assert periphery.get_outputs()["insulin_dependent_utilization"] == (
        pytest.approx(BASAL_INSULIN_DEPENDENT_UTILIZATION, rel=1e-9)
    )


def test_insulin_dependent_utilization_rises_with_remote_insulin():
    """More insulin in the remote compartment, more glucose taken up."""
    periphery = _periphery()

    uptakes = []
    for remote in (0.0, 50.0, 200.0):
        _step(periphery, remote=remote)
        uptakes.append(periphery.get_outputs()["insulin_dependent_utilization"])

    assert uptakes == sorted(uptakes)
    assert uptakes[-1] > uptakes[0]


def test_remote_insulin_lags_plasma_insulin():
    """The remote compartment fills slowly: insulin acts with a delay."""
    stepped = 2 * BASAL_INSULIN_PMOL_L
    periphery = _periphery()
    blood = BloodCompartment(
        pools={
            "plasma_glucose": Pool(
                name="plasma_glucose", value=178.0, unit="mg/kg"
            ),
            "tissue_glucose": Pool(
                name="tissue_glucose",
                value=BASAL_TISSUE_GLUCOSE_MG_KG,
                unit="mg/kg",
            ),
            "plasma_insulin": Pool(
                name="plasma_insulin",
                value=BASAL_PLASMA_INSULIN_PMOL_KG,
                unit="pmol/kg",
            ),
        }
    )
    engine = CouplingEngine(
        modules={"periphery": periphery, "stub": _ConstantInsulin(stepped)},
        blood=blood,
    )
    trajectory = engine.run(
        t_span=(0.0, 400.0),
        t_eval=np.linspace(0.0, 400.0, 4001),
        rtol=1e-10,
        atol=1e-12,
        # This rig isolates one module: the periphery drains glucose and
        # nothing replaces it, so the pool goes deeply negative. That is a
        # property of the rig, not of the model, and the quantity under test
        # is the remote insulin compartment. The opt-out is explicit here
        # rather than silent everywhere; a real run engages the guard, which
        # tests/coupling/test_engine.py pins. See ledger Ruling 59.
        non_negative=[],
    )

    remote = trajectory["periphery.X"]
    assert remote[0] == 0.0, "the remote compartment starts empty"
    assert np.all(np.diff(remote) > 0), "it must fill, not jump"

    target = stepped - PERIPHERY_PARAMETERS.require("I_b")
    assert remote[-1] == pytest.approx(target, rel=1e-4)
    assert remote[1] < 0.5 * target, "it must not arrive at once"


def test_utilization_non_negative():
    """Utilization is a sink. It must never become a source.

    A sufficiently negative remote insulin would make the published maximum
    rate negative, which would have the periphery *produce* glucose. See
    ledger Ruling 39.
    """
    periphery = _periphery()
    result = _step(periphery, remote=-10_000.0)

    assert periphery.get_outputs()["insulin_dependent_utilization"] == 0.0
    assert result.fluxes["tissue_glucose"] == 0.0


def test_peripheral_insulin_degradation_draws_on_plasma():
    periphery = _periphery()
    result = _step(periphery)

    m_4 = PERIPHERY_PARAMETERS.require("m_4")
    assert result.fluxes["plasma_insulin"] == pytest.approx(
        -m_4 * BASAL_PLASMA_INSULIN_PMOL_KG, rel=1e-12
    )


def test_conforms_to_contract(assert_conforms_to_contract):
    assert_conforms_to_contract(_periphery())


class _ConstantInsulin(OrganSimulator):
    """Test stub publishing a fixed plasma insulin concentration."""

    name = "insulin_stub"

    def __init__(self, insulin: float):
        self._insulin = insulin

    def required_pools(self):
        return frozenset()

    def contributed_pools(self):
        return frozenset()

    def required_signals(self):
        return frozenset()

    def provided_signals(self):
        return frozenset({PLASMA_INSULIN_CONCENTRATION})

    def initial_state(self):
        return OrganState(variables={}, units={})

    def _compute(self, t, inputs, state, signals):
        return OrganDerivatives(
            derivatives={}, signals={PLASMA_INSULIN_CONCENTRATION: self._insulin}
        )

    def get_outputs(self):
        return {}

    def validate(self):
        return None
