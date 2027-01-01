"""The pinned calcium network reads and evaluates as the deposit defines it.

The partition in `backend/organs/endocrine/calcium.py` is only as good as
this loader, so the loader is checked against roadrunner -- which evaluates
the same file independently -- rather than against arithmetic restated here.
"""

from __future__ import annotations

import libsbml
import numpy as np
import pytest

from backend.simulation.standards import calcium_network as network
from backend.simulation.standards import endocrine_reference as reference
from backend.simulation.standards.sbml_reference import ReferenceDrift


def _model() -> libsbml.Model:
    return libsbml.readSBML(str(reference.axis("calcium").path)).getModel()


def _roadrunner_rates() -> dict[str, float]:
    import roadrunner

    runtime = roadrunner.RoadRunner(str(reference.axis("calcium").path))
    named = runtime.getRatesOfChangeNamedArray()
    columns = [
        str(column).strip("[]'\" ").removeprefix("d").removesuffix("/dt")
        for column in named.colnames
    ]
    return dict(zip(columns, np.asarray(named).reshape(-1), strict=True))


# --- the four facts that make a plain stoichiometric sum correct ------------


def test_every_compartment_has_unit_size() -> None:
    # If a compartment had a size, a species' derivative would need dividing
    # by it and this loader would be wrong by that factor.
    model = _model()
    assert model.getNumCompartments() == len(network.COMPARTMENTS)
    for index in range(model.getNumCompartments()):
        compartment = model.getCompartment(index)
        assert compartment.getSize() == 1.0, compartment.getId()


def test_no_species_carries_substance_units() -> None:
    # A species with `hasOnlySubstanceUnits` is an amount, not a
    # concentration, and mixes units inside one sum.
    model = _model()
    for index in range(model.getNumSpecies()):
        species = model.getSpecies(index)
        assert not species.getHasOnlySubstanceUnits(), species.getId()


def test_there_are_no_algebraic_rules_and_no_local_parameters() -> None:
    # An algebraic rule would need solving, not evaluating; a local parameter
    # would shadow a global one inside a single law's scope.
    model = _model()
    for index in range(model.getNumRules()):
        assert not model.getRule(index).isAlgebraic()
    for index in range(model.getNumReactions()):
        law = model.getReaction(index).getKineticLaw()
        assert law is not None
        assert law.getNumLocalParameters() == 0, model.getReaction(index).getId()


# --- the network against roadrunner -----------------------------------------


def test_the_network_has_the_shape_the_deposit_declares() -> None:
    assert len(network.species_names()) == 31
    assert len(network.reactions()) == 58
    assert len(network.COMPARTMENTS) == 7


def test_initial_species_match_the_reference_exactly() -> None:
    # Twenty-five initial assignments, several reading each other.
    import roadrunner

    runtime = roadrunner.RoadRunner(str(reference.axis("calcium").path))
    ours = network.initial_species()
    for name, value in ours.items():
        assert value == pytest.approx(float(runtime[name]), rel=1e-12, abs=1e-15), name


def test_every_derivative_matches_the_reference_exactly() -> None:
    # The whole point of the loader. Measured: bit-identical, 0.0 relative
    # deviation across all 31 species.
    expected = _roadrunner_rates()
    measured = network.derivatives(0.0, network.initial_species())
    assert set(measured) == set(expected)
    for name, value in expected.items():
        assert measured[name] == pytest.approx(value, rel=1e-12, abs=1e-15), name


def test_a_changed_reference_is_refused_before_it_is_read(tmp_path) -> None:  # type: ignore[no-untyped-def]
    # The loader verifies the checksum first: a formula read out of a tampered
    # file would evaluate cleanly and be wrong. One changed digit is enough.
    original = reference.axis("calcium").path.read_text(encoding="utf-8")
    changed = original.replace("4117.8", "4117.9", 1)
    # The checksum is over bytes, so the test must actually change some: a
    # substitution that matched nothing would leave the file identical and
    # the assertion below would pass for the wrong reason.
    assert changed != original
    tampered = tmp_path / "tampered.xml"
    tampered.write_text(changed, encoding="utf-8")
    with pytest.raises(ReferenceDrift):
        reference.verify("calcium", path=tampered)


# --- the pieces the partition is built from ----------------------------------


def test_reactions_can_be_taken_one_compartment_at_a_time() -> None:
    counts = {
        compartment: len(network.reactions(compartment))
        for compartment in network.COMPARTMENTS
    }
    assert counts == {
        "Gut": 4,
        "Vasculature": 11,
        "Bone": 25,
        "PTH_Gland": 4,
        "Kidney": 2,
        "Intracellular": 0,
        "Osteoblast_Intracellular": 6,
    }
    # The six that are left over cross a boundary: that is transport, and the
    # partition assigns each to the organ that drives it.
    crossing = [r for r in network.reactions() if r.compartment is None]
    assert {r.identifier for r in crossing} == {
        "Ca_absorption",
        "Ca_flux_from_Bone",
        "Ca_flux_to_Bone",
        "PO4_absorption",
        "PO4_flux_from_intracellular",
        "PO4_flux_to_intracellular",
    }
    assert sum(counts.values()) + len(crossing) == 58


def test_a_formula_reports_the_species_it_reads_through_the_rules() -> None:
    # Parathyroid secretion is calcium-sensing: its law reaches plasma
    # calcium through assignment rules rather than naming it.
    secretion = next(
        r
        for r in network.reactions("PTH_Gland")
        if r.identifier == "PTH_gland_pool_production"
    )
    reads = network.species_read_by(secretion.law)
    # Plasma calcium and calcitriol, neither of them named in `(1 - S) * T76`.
    assert {"P", "B"} <= reads
    # And the renal hydroxylase reads parathyroid hormone and phosphate the
    # same way, through a rule rather than by name.
    hydroxylase = next(
        r
        for r in network.reactions("Kidney")
        if r.identifier == "alpha_hydroxylase_production"
    )
    assert {"PTH", "ECCPhos"} <= network.species_read_by(hydroxylase.law)


def test_an_unknown_species_or_compartment_is_refused_by_name() -> None:
    with pytest.raises(KeyError, match="not a species of the calcium network"):
        network.compartment_of("not_a_species")
    with pytest.raises(KeyError, match="not a compartment of this deposit"):
        network.reactions("Pancreas")


def test_the_dosing_schedule_is_read_from_the_deposit() -> None:
    schedule = network.doses()
    assert [dose.at_hours for dose in schedule] == [12.0, 36.0, 60.0]
    for dose in schedule:
        assert dose.micrograms == 20.0
        # 20 micrograms over PTH(1-34)'s 4117.8 g/mol, as the event converts it.
        assert dose.subcutaneous == pytest.approx(4856.9624556, rel=1e-9)


def test_piecewise_takes_its_value_before_its_condition() -> None:
    # The opposite order from the BioUML encoding the cardiovascular
    # reference uses, which is why this deposit gets its own implementation.
    assert network._piecewise(5.0, True, 9.0) == 5.0
    assert network._piecewise(5.0, False, 9.0) == 9.0
    assert network._piecewise(1.0, False, 2.0, True, 3.0) == 2.0


def test_assignment_rules_are_ordered_before_they_are_evaluated() -> None:
    # The invariant, not a particular pair: every rule that reads another
    # rule comes after it. This deposit's document order already satisfies
    # it, so what this guards is a revision that reorders the file -- which
    # would otherwise read a value no rule had produced yet and still run.
    ordered = [name for name, _ in network._network().assignment_rules]
    position = {name: index for index, name in enumerate(ordered)}
    ruled = set(position)
    for name, formula in network._network().assignment_rules:
        for dependency in network.free_names(formula) & ruled - {name}:
            assert position[dependency] < position[name], f"{name} reads {dependency}"


def test_a_cycle_among_assignment_rules_is_refused() -> None:
    with pytest.raises(ValueError, match="contain a cycle"):
        network._order_assignments([("a", "b + 1"), ("b", "a + 1")], set())
