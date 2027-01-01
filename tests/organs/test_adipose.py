"""Adipose tissue is an organ, and it reaches the liver and the periphery."""

from __future__ import annotations

import numpy as np
import pytest
import roadrunner

from backend.experiments.config import BASELINE_CONFIG, build_baseline
from backend.organs.adipose.coupling import (
    HEPATIC_GAIN,
    PERIPHERAL_GAIN,
    lipid_coupled_system,
)
from backend.organs.adipose.tissue import (
    NEFA_DELAYED_SIGNAL,
    AdiposeTissue,
    adipose_parameters,
)
from backend.organs.hepatic.liver import Liver
from backend.organs.periphery.periphery import Periphery
from backend.simulation.core.evidence import EvidenceTier
from backend.simulation.standards import lipid_network
from backend.simulation.standards import metabolic_reference as reference


def _organ() -> AdiposeTissue:
    organ = AdiposeTissue()
    organ.initialize(adipose_parameters(), organ.initial_state())
    return organ


def test_adipose_owns_the_six_states_sips_adds() -> None:
    organ = _organ()
    organ.validate()
    assert set(organ.initial_state().variables) == set(lipid_network.LIPID_STATES)


def test_adipose_reads_insulin_and_publishes_the_fatty_acid_signal() -> None:
    organ = _organ()
    assert organ.required_pools() == frozenset({"plasma_insulin"})
    assert organ.provided_signals() == frozenset({NEFA_DELAYED_SIGNAL})
    # The pool itself is not published: the liver and periphery read the
    # delayed signal, and nothing in the reference reads the pool but its
    # own clearance.
    assert "plasma_nefa" not in organ.provided_signals()


def test_adipose_reproduces_the_deposit_at_its_own_start() -> None:
    organ = _organ()
    insulin = reference.initial_values("glucose_nefa")["I_p"]
    result = organ._compute(0.0, {"plasma_insulin": insulin}, organ.initial_state(), {})
    deposited = reference.rates_of_change("glucose_nefa")
    for name in lipid_network.LIPID_STATES:
        assert result.derivatives[name] == deposited[name], name


def test_adipose_reproduces_the_deposit_across_a_postprandial_window() -> None:
    # Not just at the start, where most of the six sit at zero. Every point
    # of the deposit's own seven-hour trajectory, against roadrunner.
    entry = reference.deposit("glucose_nefa")
    runner = roadrunner.RoadRunner(str(entry.path))
    names = list(runner.model.getRateRuleSymbols())
    runner.integrator.relative_tolerance = 1e-12
    runner.integrator.absolute_tolerance = 1e-14
    runner.timeCourseSelections = ["time", *names]
    runner.reset()
    trace = np.asarray(runner.simulate(0.0, 420.0, 60))

    worst = 0.0
    for row in trace[1:]:
        moment = float(row[0])
        values = dict(zip(names, row[1:], strict=True))
        runner.reset()
        runner.model.setTime(moment)
        for name, value in values.items():
            runner.model[name] = float(value)
        deposited = dict(zip(names, runner.getRatesOfChange(), strict=True))
        ours = lipid_network.derivatives(
            {name: values[name] for name in lipid_network.LIPID_STATES},
            moment,
            values["I_p"],
        )
        for name in lipid_network.LIPID_STATES:
            gap = abs(ours[name] - deposited[name])
            worst = max(worst, gap / max(abs(deposited[name]), 1e-12))
    assert worst == 0.0, f"worst relative difference {worst:.3e}"


def test_adipose_claims_reproduction() -> None:
    assert _organ().evidence() is EvidenceTier.REPRODUCED


def test_the_fatty_acid_pool_starts_in_the_fasting_range() -> None:
    # Around 410 in the deposit's units, which is a fasting plasma NEFA in
    # micromoles per litre. The deposit declares no unit, so this pins the
    # number the file gives and not a physiological claim.
    start = _organ().initial_state().variables
    assert start["species_4"] == pytest.approx(410.0, abs=1.0)


# -- the two arms WP-09 asks for ---------------------------------------


def test_the_liver_is_unchanged_when_no_fatty_acid_signal_is_wired() -> None:
    # The reason the coupling is opt-in: Reference Experiment 001 has to go
    # on seeing the published Dalla Man liver.
    plain = Liver()
    assert NEFA_DELAYED_SIGNAL not in plain.required_signals()
    assert NEFA_DELAYED_SIGNAL not in plain.required_signal_units()


def test_the_periphery_is_unchanged_when_no_fatty_acid_signal_is_wired() -> None:
    plain = Periphery()
    assert NEFA_DELAYED_SIGNAL not in plain.required_signals()


def test_a_coupled_liver_declares_the_signal_it_reads() -> None:
    coupled = Liver(nefa_signal=NEFA_DELAYED_SIGNAL, nefa_coefficient=1.0)
    assert NEFA_DELAYED_SIGNAL in coupled.required_signals()
    assert coupled.required_signal_units()[NEFA_DELAYED_SIGNAL] == "dimensionless"


def test_a_coupled_periphery_refuses_a_non_positive_signal() -> None:
    # Sips divides the uptake ceiling by the signal. Zero would make that
    # term infinite, which the reference never reaches.
    coupled = Periphery(nefa_signal=NEFA_DELAYED_SIGNAL, nefa_coefficient=1.0)
    coupled.initialize(
        build_baseline(BASELINE_CONFIG).module("periphery").parameters,
        coupled.initial_state(),
    )
    with pytest.raises(ValueError, match="divides by it"):
        coupled._compute(
            0.0,
            {"tissue_glucose": 100.0, "plasma_insulin": 50.0},
            coupled.initial_state(),
            {"plasma_insulin_concentration": 25.0, NEFA_DELAYED_SIGNAL: 0.0},
        )


def test_the_gains_are_read_from_the_deposit_not_retyped() -> None:
    gains = lipid_network.constants()
    assert gains[HEPATIC_GAIN] == pytest.approx(0.000404481547888866)
    assert gains[PERIPHERAL_GAIN] == pytest.approx(20.7635459922246)


# -- the assembled system ----------------------------------------------


def test_the_coupled_system_assembles() -> None:
    # The structural claim: adipose reads plasma insulin as a pool and
    # publishes the fatty-acid signal the liver and periphery consume, so
    # the loop closes through the blood and not through the signal graph,
    # which the engine requires to be acyclic.
    engine = lipid_coupled_system(BASELINE_CONFIG)
    engine.assemble_rhs()
    assert len(engine.evaluation_order()) == 8
    assert "adipose_tissue" in engine.evaluation_order()


def test_adipose_is_evaluated_before_the_organs_that_read_it() -> None:
    engine = lipid_coupled_system(BASELINE_CONFIG)
    engine.assemble_rhs()
    order = engine.evaluation_order()
    assert order.index("adipose_tissue") < order.index("liver")
    assert order.index("adipose_tissue") < order.index("periphery")


def test_the_coupled_system_has_eighteen_states_like_the_deposit() -> None:
    # Twelve glucose states in the organs that already existed and six in
    # adipose -- the same eighteen Sips carries.
    engine = lipid_coupled_system(BASELINE_CONFIG)
    engine.assemble_rhs()
    assert len(engine.variable_names()) == 18


def test_the_fatty_acid_pool_is_suppressed_after_a_meal_then_rebounds() -> None:
    # The mechanism the deposit exists to carry: insulin suppresses
    # lipolysis, so the pool falls to a nadir and recovers as insulin does.
    engine = lipid_coupled_system(BASELINE_CONFIG)
    moments = np.linspace(0.0, 420.0, 15)
    result = engine.run((0.0, 420.0), moments)
    names = list(engine.variable_names())
    nefa = np.asarray(result.y)[names.index("adipose_tissue.species_4")]
    nadir = int(np.argmin(nefa))
    assert 0 < nadir < len(nefa) - 1, "the pool should fall and then recover"
    assert nefa[nadir] < nefa[0]
    assert nefa[-1] > nefa[nadir]


def test_the_coupling_changes_the_glucose_trajectory() -> None:
    # If wiring adipose in changed nothing, the two arms would be
    # decoration. Early, the suppressed pool raises the uptake ceiling and
    # glucose runs lower than the uncoupled model; once the pool rebounds
    # it runs higher.
    moments = np.linspace(0.0, 420.0, 15)
    plain = build_baseline(BASELINE_CONFIG)
    coupled = lipid_coupled_system(BASELINE_CONFIG)
    plain_run = plain.run((0.0, 420.0), moments)
    coupled_run = coupled.run((0.0, 420.0), moments)
    plain_glucose = np.asarray(plain_run.y)[
        list(plain.variable_names()).index("plasma_glucose")
    ]
    coupled_glucose = np.asarray(coupled_run.y)[
        list(coupled.variable_names()).index("plasma_glucose")
    ]
    assert plain_glucose[0] == pytest.approx(coupled_glucose[0])
    assert not np.allclose(plain_glucose, coupled_glucose)
    middle = len(moments) // 3
    assert coupled_glucose[middle] < plain_glucose[middle]
    assert coupled_glucose[-1] > plain_glucose[-1]


# -- the compiled evaluator's own guards -------------------------------


def test_reads_reports_what_a_rate_rule_mentions() -> None:
    # The fatty-acid balance is written as four flux terms and names no
    # state at all -- the pool enters through its own clearance
    # assignments, not through the rule. The delayed signal never enters
    # it, which is the check behind the claim that the pool is read only by
    # its own clearance.
    mentioned = lipid_network.reads("species_4")
    assert mentioned == frozenset(
        {"parameter_22", "parameter_23", "parameter_24", "parameter_25"}
    )
    assert "species_5" not in mentioned
    # And the pool does reach the rule, one assignment down.
    assert "species_4" in lipid_network.reads("parameter_22")


def test_reads_reports_what_an_assignment_mentions() -> None:
    # The insulin concentration the chain is driven by, as the deposit
    # divides it: I = I_p / V_I.
    assert lipid_network.reads("I") == frozenset({"I_p", "V_I"})


def test_reads_refuses_a_rule_the_deposit_does_not_have() -> None:
    with pytest.raises(KeyError, match="no rule for"):
        lipid_network.reads("not_a_rule")


def test_an_algebraic_cycle_in_the_assignments_is_refused() -> None:
    # Nothing in Sips cycles, and the order is derived rather than listed
    # precisely so that a deposit which grew one would stop here instead of
    # recursing until Python gave up.
    with pytest.raises(ValueError, match="algebraic cycle"):
        lipid_network._order({"a": "b + 1", "b": "a + 1"})


def test_the_piecewise_translation_is_value_first() -> None:
    # SBML writes piecewise(value, condition, ..., default), which is the
    # reverse of every ternary, and getting it backwards would silently
    # swap branches rather than fail.
    assert lipid_network._piecewise(7.0, True, 9.0) == 7.0
    assert lipid_network._piecewise(7.0, False, 9.0) == 9.0
    assert lipid_network._piecewise(1.0, False, 2.0, True, 3.0) == 2.0
    assert lipid_network._piecewise() == 0.0
