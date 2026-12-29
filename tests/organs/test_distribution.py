"""Circulatory distribution: transport between pools, and the observables.

These are not organs. They own the reference model's linear transport terms
(k_1/k_2 between the glucose compartments, m_1/m_2 between the insulin ones)
and publish the two quantities a clinic actually measures -- plasma glucose in
mg/dL and plasma insulin in pmol/L -- which three modules each need and none
should own. See ledger Ruling 33.
"""

import numpy as np
import pytest

from backend.digital_human.state.schema import Pool
from backend.organs.circulatory.distribution import (
    GLUCOSE_DISTRIBUTION_PARAMETERS,
    INSULIN_DISTRIBUTION_PARAMETERS,
    GlucoseDistribution,
    InsulinDistribution,
)
from backend.simulation.coupling.blood import BloodCompartment
from backend.simulation.coupling.engine import CouplingEngine

#: Basal values of the reference model, read from BIOMD0000000379.
BASAL_PLASMA_GLUCOSE_MG_KG = 178.0
BASAL_PLASMA_GLUCOSE_MG_DL = 94.680851063829785
BASAL_PLASMA_INSULIN_PMOL_KG = 1.25
BASAL_PLASMA_INSULIN_PMOL_L = 25.0


def _ready(module, parameters):
    module.initialize(parameters, module.initial_state())
    return module


def test_glucose_transport_conserves_mass():
    """Glucose moved out of plasma arrives in tissue, exactly.

    Under contract V2 the module returns one transfer rather than two
    fluxes, so "exactly" is now structural: there is no second number that
    could disagree with the first. The test asserts the shape of the
    declaration, and `tests/coupling/test_transport.py` asserts that the
    engine's two sides cancel bit-exactly.
    """
    module = _ready(GlucoseDistribution(), GLUCOSE_DISTRIBUTION_PARAMETERS)
    result = module.step(
        0.0,
        {"plasma_glucose": BASAL_PLASMA_GLUCOSE_MG_KG, "tissue_glucose": 120.0},
        module.initial_state(),
        {},
    )

    assert result.fluxes == {}
    assert set(result.transport) == {("plasma_glucose", "tissue_glucose")}


def test_insulin_transport_conserves_mass():
    module = _ready(InsulinDistribution(), INSULIN_DISTRIBUTION_PARAMETERS)
    result = module.step(
        0.0,
        {"liver_insulin": 4.5, "plasma_insulin": BASAL_PLASMA_INSULIN_PMOL_KG},
        module.initial_state(),
        {},
    )

    assert result.fluxes == {}
    assert set(result.transport) == {("liver_insulin", "plasma_insulin")}


def test_glucose_concentration_signal_matches_the_published_basal():
    """G_p of 178.0 mg/kg is 94.68 mg/dL, the model's basal glucose."""
    module = _ready(GlucoseDistribution(), GLUCOSE_DISTRIBUTION_PARAMETERS)
    result = module.step(
        0.0,
        {"plasma_glucose": BASAL_PLASMA_GLUCOSE_MG_KG, "tissue_glucose": 120.0},
        module.initial_state(),
        {},
    )

    assert result.signals["plasma_glucose_concentration"] == pytest.approx(
        BASAL_PLASMA_GLUCOSE_MG_DL, rel=1e-12
    )


def test_insulin_concentration_signal_matches_the_published_basal():
    """I_p of 1.25 pmol/kg is 25 pmol/L, the model's basal insulin."""
    module = _ready(InsulinDistribution(), INSULIN_DISTRIBUTION_PARAMETERS)
    result = module.step(
        0.0,
        {"liver_insulin": 4.5, "plasma_insulin": BASAL_PLASMA_INSULIN_PMOL_KG},
        module.initial_state(),
        {},
    )

    assert result.signals["plasma_insulin_concentration"] == pytest.approx(
        BASAL_PLASMA_INSULIN_PMOL_L, rel=1e-12
    )


def test_glucose_equilibrates_to_the_published_rate_ratio():
    """Left alone, the two glucose pools settle where the fluxes balance."""
    module = _ready(GlucoseDistribution(), GLUCOSE_DISTRIBUTION_PARAMETERS)
    blood = BloodCompartment(
        pools={
            "plasma_glucose": Pool(
                name="plasma_glucose", value=BASAL_PLASMA_GLUCOSE_MG_KG, unit="mg/kg"
            ),
            "tissue_glucose": Pool(name="tissue_glucose", value=0.0, unit="mg/kg"),
        }
    )
    engine = CouplingEngine(modules={"glucose_distribution": module}, blood=blood)
    trajectory = engine.run(
        t_span=(0.0, 2000.0), t_eval=np.array([0.0, 2000.0]), rtol=1e-11, atol=1e-13
    )

    k_1 = GLUCOSE_DISTRIBUTION_PARAMETERS.require("k_1")
    k_2 = GLUCOSE_DISTRIBUTION_PARAMETERS.require("k_2")
    plasma = trajectory["plasma_glucose"][-1]
    tissue = trajectory["tissue_glucose"][-1]

    assert tissue / plasma == pytest.approx(k_1 / k_2, rel=1e-6)
    assert plasma + tissue == pytest.approx(BASAL_PLASMA_GLUCOSE_MG_KG, rel=1e-9)


def test_distribution_holds_no_state_of_its_own():
    """Transport is a law, not a compartment: it owns no state variables."""
    for module, parameters in (
        (GlucoseDistribution(), GLUCOSE_DISTRIBUTION_PARAMETERS),
        (InsulinDistribution(), INSULIN_DISTRIBUTION_PARAMETERS),
    ):
        assert _ready(module, parameters).initial_state().variables == {}


@pytest.mark.parametrize(
    "factory,parameters",
    [
        (GlucoseDistribution, GLUCOSE_DISTRIBUTION_PARAMETERS),
        (InsulinDistribution, INSULIN_DISTRIBUTION_PARAMETERS),
    ],
)
def test_conforms_to_contract(factory, parameters, assert_conforms_to_contract):
    assert_conforms_to_contract(_ready(factory(), parameters))
