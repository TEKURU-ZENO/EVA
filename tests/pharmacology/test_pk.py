"""One-compartment pharmacokinetics, checked against the closed form."""

import numpy as np
import pytest
from pydantic import ValidationError

from backend.digital_human.state.schema import Pool
from backend.pharmacology.intervention import METFORMIN_PD_COMPONENT, Intervention
from backend.pharmacology.pk.one_compartment import (
    ILLUSTRATIVE_PK_PARAMETERS,
    Dose,
    OneCompartmentPK,
)
from backend.simulation.coupling.blood import BloodCompartment
from backend.simulation.coupling.engine import CouplingEngine

DOSE_MG = 500.0


def _bateman(times: np.ndarray, dose_mg: float) -> np.ndarray:
    """Closed-form concentration after a single oral dose."""
    p = ILLUSTRATIVE_PK_PARAMETERS
    k_a = p.require("k_a")
    k_e = p.require("k_e")
    v_d = p.require("V_d")
    f = p.require("F")
    return (
        f
        * dose_mg
        * k_a
        / (v_d * (k_a - k_e))
        * (np.exp(-k_e * times) - np.exp(-k_a * times))
    )


def _run(pk: OneCompartmentPK, horizon: float, points: int):
    pk.initialize(ILLUSTRATIVE_PK_PARAMETERS, pk.initial_state())
    blood = BloodCompartment(
        pools={"plasma_glucose": Pool(name="plasma_glucose", value=0.0, unit="mg/kg")}
    )
    engine = CouplingEngine(modules={"pk": pk}, blood=blood)
    return engine.run(
        t_span=(0.0, horizon),
        t_eval=np.linspace(0.0, horizon, points),
        rtol=1e-11,
        atol=1e-13,
    )


def test_pk_matches_analytic_one_compartment():
    """A single oral dose must follow the Bateman function exactly."""
    pk = OneCompartmentPK(doses=[Dose(time_min=0.0, dose_mg=DOSE_MG)])
    trajectory = _run(pk, horizon=1440.0, points=1441)

    v_d = ILLUSTRATIVE_PK_PARAMETERS.require("V_d")
    simulated = trajectory["pk.central"] / v_d
    expected = _bateman(trajectory.time, DOSE_MG)

    np.testing.assert_allclose(simulated, expected, rtol=1e-8, atol=1e-12)


def test_repeated_dosing_accumulates_to_steady_state():
    """Troughs rise toward the analytic multiple-dose steady state."""
    interval = 480.0
    doses = 8
    pk = OneCompartmentPK(
        doses=[
            Dose(time_min=n * interval, dose_mg=DOSE_MG, infusion_min=1.0)
            for n in range(doses)
        ]
    )
    horizon = interval * doses
    trajectory = _run(pk, horizon=horizon, points=int(horizon) + 1)

    v_d = ILLUSTRATIVE_PK_PARAMETERS.require("V_d")
    concentration = trajectory["pk.central"] / v_d
    troughs = [float(concentration[int(n * interval)]) for n in range(1, doses + 1)]

    assert troughs == sorted(troughs), f"troughs not accumulating: {troughs}"

    p = ILLUSTRATIVE_PK_PARAMETERS
    k_a, k_e, f = p.require("k_a"), p.require("k_e"), p.require("F")
    steady = (
        f
        * DOSE_MG
        * k_a
        / (v_d * (k_a - k_e))
        * (
            np.exp(-k_e * interval) / (1 - np.exp(-k_e * interval))
            - np.exp(-k_a * interval) / (1 - np.exp(-k_a * interval))
        )
    )
    assert troughs[-1] == pytest.approx(steady, rel=0.02), (
        f"final trough {troughs[-1]:.6f} vs analytic steady state {steady:.6f}"
    )


def test_a_dose_after_time_zero_needs_an_infusion_window():
    """An instantaneous dose at t > 0 is a Dirac no integrator can represent."""
    with pytest.raises(ValidationError):
        Dose(time_min=120.0, dose_mg=DOSE_MG, infusion_min=0.0)


def test_concentration_is_published_as_a_signal():
    pk = OneCompartmentPK(doses=[Dose(time_min=0.0, dose_mg=DOSE_MG)])
    pk.initialize(ILLUSTRATIVE_PK_PARAMETERS, pk.initial_state())

    assert pk.provided_signals() == frozenset({METFORMIN_PD_COMPONENT})


def test_intervention_tier_cannot_be_overridden():
    """An unvalidated component must not be labellable as anything else."""
    with pytest.raises(ValidationError):
        Intervention(
            drug="metformin",
            dose_mg=DOSE_MG,
            times_min=[0.0],
            target="egp",
            evidence_tier="validated",
        )


def test_intervention_defaults_to_unvalidated():
    intervention = Intervention(
        drug="metformin", dose_mg=DOSE_MG, times_min=[0.0], target="egp"
    )

    assert intervention.evidence_tier == "unvalidated"
