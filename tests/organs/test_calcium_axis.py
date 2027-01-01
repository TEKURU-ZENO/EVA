"""Calcium and phosphate homeostasis, partitioned into eight organs.

The deposit's own compartments are the partition, so these tests check that
the partition is faithful rather than that it was a good idea: every
reaction owned exactly once, every derivative the deposit's, and a 96-hour
run through three dosing events that lands on the reference.
"""

from __future__ import annotations

import pytest

from backend.organs.endocrine import calcium
from backend.simulation.core.capability import Capability
from backend.simulation.standards import calcium_network as network
from backend.simulation.standards import endocrine_reference as reference
from backend.simulation.standards.sbml_reference import worst_deviation

HOUR = 3600.0


# --- the partition is a partition -------------------------------------------


def test_every_reaction_is_owned_exactly_once() -> None:
    # A reaction owned twice double-counts a flux; one owned by nobody
    # vanishes from the balance. Both integrate cleanly and are wrong.
    owned = [name for names in calcium.OWNED_REACTIONS.values() for name in names]
    assert len(owned) == len(set(owned))
    assert set(owned) == {reaction.identifier for reaction in network.reactions()}
    assert len(owned) == 58


def test_every_species_has_exactly_one_pool_name() -> None:
    assert set(calcium.POOL_NAMES) == set(network.species_names())
    assert len(set(calcium.POOL_NAMES.values())) == len(calcium.POOL_NAMES)
    # The readable names are the ones a reaction name settles; the rest keep
    # the deposit's symbol rather than a guess at its meaning.
    assert calcium.POOL_NAMES["P"] == "plasma_calcium"
    assert calcium.POOL_NAMES["A"] == "renal_alpha_hydroxylase"
    assert calcium.POOL_NAMES["ROB1"] == "calcium_ROB1"


def test_each_organ_declares_the_pools_its_own_reactions_reach() -> None:
    modules = calcium.calcium_modules()
    # The parathyroid gland's secretion names neither calcium nor calcitriol
    # and reaches both through assignment rules, so a hand-written interface
    # would have missed them.
    gland = modules["parathyroid_gland"]
    assert "plasma_calcium" in gland.required_pools()
    assert "plasma_calcitriol" in gland.required_pools()
    assert gland.contributed_pools() == {"calcium_S", "calcium_PTmax"}
    # And nothing declares a pool it cannot change as one it contributes.
    for module in modules.values():
        assert module.contributed_pools() <= module.required_pools(), module.name


def test_the_axis_assembles_as_eight_organs_over_thirty_one_pools() -> None:
    engine = calcium.calcium_system()
    engine.assemble_rhs()
    assert set(engine.evaluation_order()) == set(calcium.OWNED_REACTIONS)
    assert len(engine.pool_names()) == 31


# --- the partition against the deposit ---------------------------------------


def test_every_derivative_matches_the_deposit() -> None:
    expected = network.derivatives(0.0, network.initial_species())
    measured = calcium.initial_derivatives()
    assert set(measured) == set(expected)
    # Absolute, not relative. Several of these derivatives are exact
    # cancellations: bone's calcium exchange contributes +3.66667 and
    # -3.66667, so the result is zero or 4.4e-16 depending only on the order
    # the terms are added in, and the partition adds them per organ while
    # the network adds them all at once. Measured, the largest absolute
    # difference across all 31 is 3.0e-15, against a largest derivative of
    # 1.4e-03. A relative bound here would be measuring summation order.
    for name, value in expected.items():
        assert measured[name] == pytest.approx(value, abs=1e-12), name


def test_the_assembled_axis_reproduces_four_days_of_the_reference() -> None:
    # The acceptance check for this axis, dosing events included: the engine
    # has to find three roots and restart from each.
    trace = reference.simulate("calcium", t_end=96.0, samples=577)
    run = calcium.run_calcium_axis(t_end=96.0 * HOUR, samples=577)

    # Measured: 2.1e-08 (PTH), 2.3e-08 (calcium), 3.7e-09 (phosphate),
    # 0.0 (the inert osteoblast species), 1.1e-09 (osteoclasts), 1.7e-09
    # (calcitriol), 7.0e-10 (gut calcium).
    for name in ("PTH", "P", "ECCPhos", "OB", "OC", "B", "T"):
        worst = worst_deviation(run[name], trace[name])
        assert worst < 1e-7, f"{name}: worst deviation {worst:.3e}"

    # Bone mineral gets its own bound, and the reason is worth stating: HAp
    # runs from 1.000000 to 1.000091, so it moves 9.1e-05 across four days.
    # The measured 1.5e-07 is that fraction of its value, which is a sixth
    # of a percent of its movement -- two independent integrations of a
    # quantity whose derivative is a small difference of larger terms. It is
    # reported rather than folded into the bound above, because a reader
    # comparing bone mineral density wants the second number, not the first.
    assert worst_deviation(run["HAp"], trace["HAp"]) < 5e-7

    # And it is the drug experiment, not a flat line.
    assert run["PTH"].max() > 400.0


# --- the intervention --------------------------------------------------------


def test_the_dose_is_three_declared_events_not_a_hidden_counter() -> None:
    dose = calcium.TeriparatideDose()
    dose.initialize(calcium.DOSE_PARAMETERS, dose.initial_state())
    events = dose.events()
    assert len(events) == 3
    assert Capability.STATE_EVENTS in dose.capabilities()
    for event in events:
        assert event.terminal
        assert event.direction == 1.0
        # Declared as reproducing the deposit's own event, so a partition
        # that quietly dropped it would fail something that names it.
        assert event.reproduces == "Event"
        assert "micrograms subcutaneously" in event.note


def test_each_dose_trigger_rises_through_zero_at_its_hour() -> None:
    dose = calcium.TeriparatideDose()
    dose.initialize(calcium.DOSE_PARAMETERS, dose.initial_state())
    for event, hour in zip(dose.events(), (12.0, 36.0, 60.0), strict=True):
        state = dose.initial_state()
        assert event.trigger((hour - 1.0) * HOUR, {}, state, {}) < 0.0
        assert event.trigger(hour * HOUR, {}, state, {}) == 0.0
        assert event.trigger((hour + 1.0) * HOUR, {}, state, {}) > 0.0


def test_applying_a_dose_sets_the_depot_to_the_deposits_own_amount() -> None:
    dose = calcium.TeriparatideDose()
    dose.initialize(calcium.DOSE_PARAMETERS, dose.initial_state())
    effect = dose.apply_event(
        "teriparatide_dose_2", 36.0 * HOUR, {}, dose.initial_state(), {}
    )
    # 20 micrograms over PTH(1-34)'s 4117.8 g/mol, as the deposit converts it.
    assert effect.pools == {
        "subcutaneous_teriparatide": pytest.approx(4856.9624556, rel=1e-9)
    }
    # Absolute, not additive: the depot is set to the dose.
    assert dose.breakpoints() == (12.0 * HOUR, 36.0 * HOUR, 60.0 * HOUR)


def test_the_drug_is_separable_from_the_physiology() -> None:
    # The reason the dose is its own organ: a study can leave it out. What it
    # owns is the drug's arrival and absorption, and nothing else.
    assert calcium.OWNED_REACTIONS["teriparatide_dose"] == ("PTH_administration",)
    assert "PTH_administration" not in calcium.OWNED_REACTIONS["calcium_vasculature"]


# --- the mechanisms ----------------------------------------------------------


def test_the_gland_senses_calcium_and_the_kidney_senses_hormone() -> None:
    # Two couplings WP-07 asks for, read off the deposit rather than asserted
    # from the physiology: the gland's secretion depends on plasma calcium,
    # and the renal hydroxylase depends on parathyroid hormone.
    gland = calcium.ParathyroidGland
    assert {"P", "B"} <= gland._reads()
    kidney = calcium.RenalCalcitriol
    assert {"PTH", "ECCPhos"} <= kidney._reads()
    # And the gut's absorption answers to calcitriol, which the kidney makes.
    assert "B" in calcium.CalciumGut._reads()


def test_bone_is_the_largest_organ_and_exchanges_calcium_with_the_blood() -> None:
    assert len(calcium.OWNED_REACTIONS["bone_remodelling"]) == 27
    bone = calcium.BoneRemodelling()
    bone.initialize(calcium.DOSE_PARAMETERS, bone.initial_state())
    assert "plasma_calcium" in bone.contributed_pools()
    # The remodelling machinery: the active osteoblast populations, the
    # osteoclasts, and the mineral itself.
    assert {
        "osteoclasts",
        "bone_hydroxyapatite",
        "calcium_OBfast",
        "calcium_OBslow",
        "calcium_ROB1",
    } <= bone.contributed_pools()


def test_the_osteoblast_species_is_inert_in_this_deposit() -> None:
    # A finding about the deposit, not about EVA: `OB` is declared, given an
    # initial value of 0.00501324, and then touched by no reaction and
    # assigned by no rule. It does not move across a 96-hour run in either
    # the reference or the partition. The osteoblast populations that do the
    # work are OBfast, OBslow and ROB1, so a reader taking `OB` for "the
    # osteoblasts" would be reading a constant.
    touched: set[str] = set()
    for reaction in network.reactions():
        touched |= reaction.touches
    assert "OB" not in touched
    assert "OB" not in {name for name, _ in network._network().assignment_rules}
    assert network.derivatives(0.0, network.initial_species())["OB"] == 0.0
    # And so no organ claims to change it.
    for module in calcium.calcium_modules().values():
        assert "osteoblasts" not in module.contributed_pools(), module.name


def test_intermittent_hormone_recruits_osteoclasts_over_three_days() -> None:
    run = calcium.run_calcium_axis(t_end=96.0 * HOUR, samples=289)
    assert run["OC"][-1] > run["OC"][0]


# --- the interface -----------------------------------------------------------


def test_a_pool_the_axis_does_not_have_is_refused_by_name() -> None:
    with pytest.raises(KeyError, match="not pools of the calcium axis"):
        calcium.calcium_compartment({"plasma_glucose": 5.0})


def test_the_compartment_starts_where_the_deposit_starts() -> None:
    compartment = calcium.calcium_compartment()
    initial = network.initial_species()
    values = dict(
        zip(compartment.pool_names(), compartment.initial_values(), strict=True)
    )
    for symbol, pool in calcium.POOL_NAMES.items():
        assert values[pool] == pytest.approx(initial[symbol], rel=1e-12), symbol
