"""The control network reads the pinned files and agrees with roadrunner."""

from __future__ import annotations

import pytest

from backend.simulation.standards import control_network as network
from backend.simulation.standards import control_reference as reference


def test_the_union_holds_every_rule_of_every_submodel() -> None:
    assert len(network.assignments()) == 176
    assert len(network.states()) == 33
    # Every state the manifest names, and no other.
    named = {
        state for key in reference.SUBMODELS for state in reference.submodel(key).states
    }
    assert set(network.states()) == named


def test_no_quantity_is_computed_by_two_submodels() -> None:
    # The reason this reference can be merged at all, and the same rule
    # EVA's engine enforces on signals: one owner per computed quantity,
    # across seventeen owners. `_network` refuses a second owner outright,
    # so reaching this assertion at all is most of the claim.
    owners = network.owners()
    assert len(owners) == 176 + 33
    assert set(owners) == {network._submodel_name(key) for key in reference.SUBMODELS}


def test_the_shared_constants_agree_across_files() -> None:
    # Eleven parameters appear in more than one file. A disagreement would
    # make the merged parameter set ambiguous, so it is refused rather than
    # resolved by picking one.
    shared = network.shared_constants()
    assert len(shared) == 11
    for name, values in shared.items():
        assert len(set(values.values())) == 1, (name, values)


def test_the_assignment_rules_sort_with_no_algebraic_cycle() -> None:
    # What makes the restored network well-posed: the loops in this
    # reference are state-to-state, which is ordinary ODE coupling, not
    # algebraic loops that would need a solver.
    order = network.evaluation_order()
    assert len(order) == 176
    position = {name: index for index, name in enumerate(order)}
    for name in order:
        for dependency in network.reads(name):
            if dependency in position:
                assert position[dependency] < position[name], (dependency, name)


@pytest.mark.parametrize(
    "key", [k for k in reference.SUBMODELS if reference.submodel(k).states]
)
def test_frozen_derivatives_reproduce_the_pinned_file(key: str) -> None:
    # The equivalence claim, submodel by submodel: with the cross-links left
    # frozen exactly as the file has them, this loader's derivatives are
    # roadrunner's.
    ours = network.frozen_derivatives(key)
    theirs = reference.rates_of_change(key)
    assert set(ours) == set(theirs)
    for name, value in theirs.items():
        assert ours[name] == pytest.approx(value, rel=1e-12, abs=1e-15), name


def test_the_cross_links_are_found_and_counted() -> None:
    # Twenty-one constants that are another submodel's output, over
    # seventeen distinct submodel-to-submodel edges.
    links = network.cross_links()
    assert len(links) == 21
    edges = {(consumer, producer) for consumer, _, producer in links}
    assert len(edges) == 17
    assert ("Aldosterone", "Electrolytes") in edges
    assert ("Electrolytes", "Aldosterone") in edges


def test_the_body_fluid_loop_is_irreducible() -> None:
    # Nine submodels that mutually determine one another. You cannot cut
    # body-fluid control into independent pieces, and this is where that is
    # recorded.
    components = network.components()
    assert len(components) == 9
    largest = max(components, key=len)
    assert set(largest) == {
        "Aldosterone",
        "AntidiureticHormone",
        "Autonomics",
        "CapillaryDynamics",
        "Electrolytes",
        "PulmonaryFluidDynamics",
        "PulmonaryOxygenIntake",
        "RedCells_Viscosity",
        "ThirstDrinking_SaltAppetite",
    }
    singletons = [c for c in components if len(c) == 1]
    assert len(singletons) == 8


def test_the_condensation_is_acyclic() -> None:
    # Which is what lets the components assemble as EVA organs: the engine
    # refuses a cycle in the signal graph, and by construction there is
    # none between components.
    assert network.component_order()


def test_an_unknown_name_is_refused() -> None:
    with pytest.raises(KeyError, match="unknown"):
        network.reads("not_a_quantity_in_this_reference")


def test_nine_of_the_twenty_one_cross_links_agree_exactly() -> None:
    # A submodel was frozen at its own operating point and the seventeen
    # were never equilibrated together, so a link can disagree with its
    # producer without either being wrong. The count is the measurement.
    links = network.consistency()
    assert len(links) == 21
    assert sum(1 for link in links if link["agrees"]) == 9


def test_the_deposited_autonomics_baroreflex_sees_no_pressure() -> None:
    # The one structural break. PA1 feeds ADHPA, AUB, AUC and AUN -- the
    # baroreceptor terms -- and the deposited CRRFLX switches it to zero.
    broken = {
        link["quantity"]: link
        for link in network.consistency()
        if link["quantity"] == "PA1"
    }["PA1"]
    assert broken["frozen"] == pytest.approx(103.525)
    assert broken["restored"] == pytest.approx(0.0)
    assert broken["agrees"] is False


def test_the_switch_repair_is_the_value_the_reference_itself_gives() -> None:
    # Not a guess: PA - EXE in the merged set is bit-identical to the PA1
    # the antidiuretic-hormone file froze, so the reference says which
    # branch was intended.
    merged = network.constants()
    assert merged["PA"] - merged["EXE"] == 103.525
    assert set(network.SWITCH_REPAIR) == {"CRRFLX"}


def test_the_repair_brings_the_hormone_back_to_its_frozen_neighbourhood() -> None:
    # As deposited the antidiuretic hormone's derivative is 144 against a
    # state near 1. Repaired, it is within two percent of what the pinned
    # file itself computes.
    start = network.initial_state()
    deposited = network.restored_derivatives(start, repair=False)
    repaired = network.restored_derivatives(start)
    frozen = network.frozen_derivatives("antidiuretic_hormone")["ADHC"]
    assert deposited["ADHC"] > 100.0
    assert repaired["ADHC"] == pytest.approx(frozen, rel=0.02)


def test_most_derivatives_are_untouched_by_restoring_the_links() -> None:
    # Nineteen of the thirty-three states have no cross-linked input, so
    # restoring changes nothing for them. That it is most of them is what
    # makes the twelve that do change worth looking at.
    start = network.initial_state()
    repaired = network.restored_derivatives(start)
    identical = 0
    for key in reference.SUBMODELS:
        if not reference.submodel(key).states:
            continue
        for state, value in network.frozen_derivatives(key).items():
            if repaired[state] == value:
                identical += 1
    assert identical == 19


def test_the_circulation_the_loops_control_was_never_deposited() -> None:
    # Why the restored loops cannot be closed on their own: every pressure
    # they act on is a constant, because the plant is not among the
    # seventeen files.
    plant = network.plant_variables()
    for pressure in ("PA", "PRA", "PLA", "PPA"):
        assert pressure in plant, pressure
        assert plant[pressure]["read_by_rules"] >= 2
    assert plant["PA"]["frozen_at"] == pytest.approx(103.525)


def test_tu_looks_like_a_clock_knob_and_is_not_one() -> None:
    # It divides a time constant in seventeen rate rules and never reaches
    # the other sixteen. Setting it would rescale half the system and
    # integrate without complaint.
    reach = network.clock_knob_reach()
    assert len(reach["scaled"]) == 17
    assert len(reach["unscaled"]) == 16
    assert "ADHC" in reach["scaled"]
    assert "NAE" in reach["unscaled"]
    assert not set(reach["scaled"]) & set(reach["unscaled"])
