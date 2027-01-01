"""The pinned Guyton 1972 control submodels are what the manifest says."""

from __future__ import annotations

from pathlib import Path

import libsbml
import pytest
import roadrunner

from backend.simulation.standards import control_reference as reference
from backend.simulation.standards.sbml_reference import ReferenceDrift


def test_all_seventeen_submodels_are_pinned() -> None:
    assert len(reference.SUBMODELS) == 17
    assert "electrolytes" in reference.SUBMODELS
    assert "autonomics" in reference.SUBMODELS


@pytest.mark.parametrize("key", reference.SUBMODELS)
def test_every_pinned_file_is_the_one_the_manifest_recorded(key: str) -> None:
    reference.verify(key)


@pytest.mark.parametrize("key", reference.SUBMODELS)
def test_every_submodel_says_it_is_not_curated(key: str) -> None:
    # BioModels has not certified any of these against the paper. Recorded
    # per submodel so a later curation shows up as a change here.
    assert reference.submodel(key).curation_status == "NON_CURATED"


@pytest.mark.parametrize("key", reference.SUBMODELS)
def test_the_manifest_states_are_the_files_own_rate_rules(key: str) -> None:
    # The manifest is a second copy of what the file says, so it can drift
    # from it. This is the test that says it has not.
    this = reference.submodel(key)
    model = libsbml.readSBML(str(this.path)).getModel()
    rate_rules = tuple(
        model.getRule(index).getVariable()
        for index in range(model.getNumRules())
        if model.getRule(index).isRate()
    )
    assert this.states == rate_rules


def test_the_seventeen_disagree_about_their_own_clock() -> None:
    # Not a tidy fact, and the reason no absolute rate from this set is
    # citable in physical units. Held as a test so that a file swapped for
    # one with a real clock is noticed rather than assumed.
    clocks = {key: reference.submodel(key).time_unit for key in reference.SUBMODELS}
    assert clocks["volume_receptors"] == "second"
    assert clocks["pulmonary_oxygen"] == "minute"
    undefined = [k for k, v in clocks.items() if v == "not defined in this file"]
    assert len(undefined) == 15
    assert "electrolytes" in undefined
    assert "seconds" in reference.clock_note()
    assert "minutes" in reference.clock_note()


def test_four_submodels_are_dimensionless_throughout() -> None:
    # Including the one that carries the sodium and potassium masses.
    dimensionless = {
        key
        for key in reference.SUBMODELS
        if reference.submodel(key).dimensionless_throughout
    }
    assert dimensionless == {
        "autonomics",
        "heart_rate_stroke_volume",
        "capillary_dynamics",
        "electrolytes",
    }


def test_eleven_submodels_name_a_time_unit_they_never_define() -> None:
    dangling = [
        key
        for key in reference.SUBMODELS
        if "time" in reference.submodel(key).units["dangling_unit_ids"]
    ]
    assert len(dangling) == 11


def test_the_derivative_column_parser_takes_both_forms() -> None:
    # This reference writes NAE'; the endocrine ones write dNAE/dt. A parser
    # that mangled one would compare against a name nothing has, and the
    # comparison would pass for the wrong reason.
    assert reference._state_name("NAE'") == "NAE"
    assert reference._state_name("[NAE']") == "NAE"
    assert reference._state_name("dNAE/dt") == "NAE"


def test_an_unrecognised_derivative_column_is_refused() -> None:
    with pytest.raises(ValueError, match="unrecognised derivative column"):
        reference._state_name("NAE")


@pytest.mark.parametrize(
    "key", [k for k in reference.SUBMODELS if reference.submodel(k).states]
)
def test_every_submodel_reports_a_derivative_for_every_state(key: str) -> None:
    rates = reference.rates_of_change(key)
    assert set(rates) == set(reference.submodel(key).states)


def test_the_electrolyte_submodel_carries_sodium_potassium_and_body_water() -> None:
    # The gap WP-06 recorded: plasma potassium was a constant in the renal
    # reference, and here it is a state with a balance behind it.
    this = reference.submodel("electrolytes")
    assert this.states == ("NAE", "KTOT", "VIC", "VTW")
    start = reference.initial_values("electrolytes")
    # A 70 kg adult: ~2110 mEq extracellular sodium, ~3620 mEq total body
    # potassium, ~25 L intracellular and ~40 L total body water.
    assert start["NAE"] == pytest.approx(2109.91)
    assert start["KTOT"] == pytest.approx(3622.54)
    assert start["VIC"] == pytest.approx(25.0404)
    assert start["VTW"] == pytest.approx(39.8952)


def test_the_algebraic_submodel_has_no_state_and_refuses_to_be_integrated() -> None:
    # Heart rate and stroke volume follow from autonomic drive and atrial
    # pressure with no dynamics of their own. Asking for a trajectory is a
    # mistake worth an error rather than an empty array.
    assert reference.submodel("heart_rate_stroke_volume").states == ()
    with pytest.raises(ValueError, match="algebraic throughout"):
        reference.simulate("heart_rate_stroke_volume", t_end=1.0, samples=2)


def test_stress_relaxation_is_two_rate_rules_and_nothing_else() -> None:
    this = reference.submodel("stress_relaxation")
    model = libsbml.readSBML(str(this.path)).getModel()
    assignments = sum(
        1 for index in range(model.getNumRules()) if model.getRule(index).isAssignment()
    )
    assert this.states == ("VV7", "VV6")
    assert assignments == 0


def test_a_simulation_moves_and_starts_where_the_file_starts() -> None:
    trace = reference.simulate("electrolytes", t_end=60.0, samples=5)
    start = reference.initial_values("electrolytes")
    assert trace["NAE"][0] == pytest.approx(start["NAE"])
    assert trace["NAE"][-1] != trace["NAE"][0]
    assert trace["time"][-1] == pytest.approx(60.0)


def test_the_simulation_agrees_with_the_reference_derivative_at_the_start() -> None:
    # Over a short enough span the trajectory's own slope is the derivative
    # the reference reports, which ties `simulate` and `rates_of_change`
    # together rather than trusting each alone.
    rates = reference.rates_of_change("electrolytes")
    trace = reference.simulate("electrolytes", t_end=0.5, samples=3)
    slope = (trace["NAE"][1] - trace["NAE"][0]) / (trace["time"][1] - trace["time"][0])
    assert slope == pytest.approx(rates["NAE"], rel=1e-6)


def test_every_submodel_loads_in_roadrunner() -> None:
    # The claim that made this set worth pinning whole.
    for key in reference.SUBMODELS:
        this = reference.submodel(key)
        roadrunner.RoadRunner(str(this.path))


def test_the_two_unpinnable_control_areas_say_why() -> None:
    absent = reference.not_pinned()
    assert set(absent) == {"thermoregulation", "acid_base"}
    assert "HumMod" in absent["thermoregulation"]
    assert "Modelica" in absent["thermoregulation"]
    assert "rat distal tubule" in absent["acid_base"]


def test_an_unknown_submodel_is_refused_by_name() -> None:
    with pytest.raises(KeyError, match="unknown control submodel"):
        reference.submodel("thermoregulation")


def test_drift_is_refused(tmp_path: Path) -> None:
    this = reference.submodel("electrolytes")
    original = this.path.read_text(encoding="utf-8")
    changed = original.replace("2109.91", "2109.92", 1)
    assert changed != original, "the edit must actually change the file"
    tampered = tmp_path / "tampered.xml"
    tampered.write_text(changed, encoding="utf-8")
    with pytest.raises(ReferenceDrift, match="not the pinned reference"):
        reference.verify("electrolytes", path=tampered)
