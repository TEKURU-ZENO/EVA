"""The nine WP-09 metabolism deposits are pinned, loadable and reproduced."""

from __future__ import annotations

import numpy as np
import pytest

from backend.simulation.standards import metabolic_reference as reference
from backend.simulation.standards.sbml_reference import ReferenceDrift


def test_nine_deposits_are_pinned() -> None:
    assert len(reference.DEPOSITS) == 9
    assert "glucose_nefa" in reference.DEPOSITS


@pytest.mark.parametrize("key", reference.DEPOSITS)
def test_every_deposit_verifies_against_its_digest(key: str) -> None:
    reference.verify(key)


@pytest.mark.parametrize("key", reference.DEPOSITS)
def test_every_deposit_has_a_citation_and_a_reference(key: str) -> None:
    entry = reference.deposit(key)
    assert entry.citation.strip()
    assert entry.reference.startswith(("pubmed:", "doi:"))


def test_six_of_the_nine_are_curated() -> None:
    # Unlike the Guyton set, where BioModels had certified nothing. The
    # three that are not curated are the three WP-09 leans on hardest, so
    # the split is worth stating rather than averaging away.
    curated = {key for key in reference.DEPOSITS if reference.deposit(key).is_curated}
    assert len(curated) == 6
    assert curated == {
        "adipocyte_diabetic",
        "adipocyte_normal",
        "energy_pools",
        "fatty_acid_oxidation",
        "hepatic_glucose",
        "weight_dynamics",
    }


def test_the_deposits_come_in_two_shapes() -> None:
    shapes = {key: reference.deposit(key).shape for key in reference.DEPOSITS}
    rate_rules = {key for key, shape in shapes.items() if shape == "rate rules"}
    assert rate_rules == {"glucose_nefa", "meal_response", "weight_dynamics"}
    assert len(shapes) - len(rate_rules) == 6


@pytest.mark.parametrize("key", reference.DEPOSITS)
def test_every_state_has_a_derivative(key: str) -> None:
    # The manifest's states and what roadrunner will differentiate are the
    # same set. They were not, until boundary species were excluded: van
    # Eunen 2013 carries fifty-four species and forty-five derivatives.
    entry = reference.deposit(key)
    rates = reference.rates_of_change(key)
    assert sorted(rates) == sorted(entry.states)


@pytest.mark.parametrize("key", reference.DEPOSITS)
def test_every_derivative_is_finite(key: str) -> None:
    for name, value in reference.rates_of_change(key).items():
        assert np.isfinite(value), f"{key}.{name} is {value}"


def test_sips_extends_the_meal_model_eva_already_reproduces() -> None:
    # The reason this deposit is WP-09's spine: EVA's existing glucose
    # organs carry all twelve Dalla Man states under these exact symbols,
    # so the lipid half attaches to organs that already exist.
    how = reference.extends_dalla_man()
    assert len(how["shared"]) == 12
    assert len(how["added_by_sips"]) == 6
    assert how["lost_by_sips"] == ()
    assert "G_p" in how["shared"]
    assert "I_po" in how["shared"]


def test_the_six_added_states_are_the_lipid_half() -> None:
    # The deposit names them only in SBML `name` attributes, so a reader of
    # the ids alone would not know species_4 is the fatty-acid pool the
    # model exists to carry.
    named = reference.lipid_state_names()
    assert named["species_4"] == "NEFA"
    assert named["species_5"] == "N_d1"
    assert sorted(named.values()) == ["I_d4", "I_d5", "I_d6", "I_d7", "NEFA", "N_d1"]


def test_the_fatty_acid_pool_falls_after_a_meal() -> None:
    # Insulin suppresses lipolysis, so the postprandial NEFA pool empties.
    # The sign is the mechanism the deposit exists to carry.
    rates = reference.rates_of_change("glucose_nefa")
    assert rates["species_4"] < 0.0


def test_the_glucose_half_starts_at_rest_and_the_stomach_does_not() -> None:
    # Dalla Man's states begin at their fasting steady state; the meal is
    # in the stomach, emptying from the first compartment into the second.
    rates = reference.rates_of_change("glucose_nefa")
    assert rates["G_p"] == pytest.approx(0.0, abs=1e-9)
    assert rates["Q_sto1"] < 0.0
    assert rates["Q_sto2"] == pytest.approx(-rates["Q_sto1"])


def test_body_weight_loses_fat_and_lean_mass_together() -> None:
    # Chow and Hall's deposit is set up below maintenance, so both
    # compartments fall. That they fall together is the model's point: a
    # deficit is not paid out of fat alone.
    rates = reference.rates_of_change("weight_dynamics")
    assert set(rates) == {"Fat_Mass", "Lean_Mass"}
    assert rates["Fat_Mass"] < 0.0
    assert rates["Lean_Mass"] < 0.0


def test_a_simulation_starts_where_the_deposit_starts() -> None:
    start = reference.initial_values("weight_dynamics")
    trace = reference.simulate("weight_dynamics", t_end=10.0, samples=11)
    for name, value in start.items():
        assert trace[name][0] == pytest.approx(value)


def test_the_trajectory_slope_matches_the_reported_derivative() -> None:
    # The two readings of the same model agree, which is what makes
    # `rates_of_change` usable as the thing EVA's organs are checked
    # against rather than a second opinion.
    rates = reference.rates_of_change("weight_dynamics")
    trace = reference.simulate("weight_dynamics", t_end=0.5, samples=3)
    for name, rate in rates.items():
        slope = (trace[name][1] - trace[name][0]) / (
            trace["time"][1] - trace["time"][0]
        )
        assert slope == pytest.approx(rate, rel=2e-3)


def test_the_unpinnable_areas_name_their_searches() -> None:
    absent = reference.not_pinned()
    assert len(absent) == 4
    joined = " ".join(absent.values()).lower()
    for term in ("ketone", "glp-1", "leptin", "protein turnover"):
        assert term in joined, term


def test_the_rejected_deposit_records_why() -> None:
    # Koenig 2012 is the obvious source for glycogen and carries no
    # kinetics at all, which is a fact about the file and not a preference.
    rejected = reference.rejected_after_inspection()
    assert "MODEL1204270001" in rejected
    assert "0 kinetic laws" in rejected["MODEL1204270001"]


def test_an_unknown_deposit_is_refused_by_name() -> None:
    with pytest.raises(KeyError, match="no pinned metabolic deposit"):
        reference.deposit("pancreas_of_theseus")


def test_drift_is_refused(tmp_path) -> None:  # type: ignore[no-untyped-def]
    entry = reference.deposit("weight_dynamics")
    tampered = tmp_path / "tampered.xml"
    tampered.write_text(
        entry.path.read_text(encoding="utf-8").replace("Fat_Mass", "Fat_Mass_"),
        encoding="utf-8",
    )
    with pytest.raises(ReferenceDrift):
        reference.verify("weight_dynamics", path=tampered)
