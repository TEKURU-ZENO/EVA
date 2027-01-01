"""The whole-body union: every partition in one engine.

WP-10's completion criterion is that "independently validated organ
simulators operate as one coupled physiological system and produce
reference-consistent whole-body trajectories". These tests are that claim,
split into the parts that can each fail on their own.
"""

from __future__ import annotations

import numpy as np
import pytest

from backend.experiments.config import BASELINE_CONFIG, build_baseline
from backend.organs.body.whole_body import (
    CARDIOVASCULAR_ARTERIAL_OXYGEN_CONTENT,
    STILL_HELD,
    TRAJECTORY_EXCLUSIONS,
    WHOLE_BODY_SWAPS,
    trajectory_modules,
    trajectory_system,
    whole_body_modules,
    whole_body_system,
)
from backend.organs.cardiovascular.signals import PULMONARY_CAPILLARY_FLOW
from backend.organs.respiratory.signals import (
    ARTERIAL_OXYGEN_SATURATION,
    PULMONARY_BLOOD_FLOW,
)
from backend.organs.respiratory.system import build_respiratory_system
from backend.simulation.core.evidence import EvidenceTier

# -- it assembles ------------------------------------------------------


def test_the_union_assembles() -> None:
    # The engine refuses a signal with two producers, a signal with none, a
    # unit mismatch across a boundary, a flux to an undeclared pool and a
    # cycle in the signal graph. A union that builds is a union whose
    # interfaces agree, which is most of what WP-10 asks for.
    engine = whole_body_system()
    engine.assemble_rhs()
    assert len(engine.evaluation_order()) == len(whole_body_modules())


def test_every_partition_is_represented() -> None:
    names = set(whole_body_modules())
    # One organ from each of the nine systems WP-10 names.
    for organ in (
        "tissue_metabolism",  # cardiovascular
        "pulmonary_gas_exchange",  # respiratory
        "regulated_glomerular_filtration",  # renal
        "pancreas",  # endocrine and pancreatic
        "gut",  # gastrointestinal
        "liver",  # hepatic
        "periphery",  # peripheral metabolic
        "adipose_tissue",  # adipose
    ):
        assert organ in names, organ


def test_the_control_layer_is_in_the_union() -> None:
    names = set(whole_body_modules())
    assert any(name.endswith("_control") or "control" in name for name in names)


# -- the two stand-ins that yield --------------------------------------


def test_both_swaps_are_declared() -> None:
    # Each swap is a stand-in meeting the mechanism that replaces it. They
    # are declared rather than applied silently, because a reader has to be
    # able to see which reproduction stopped being exercised.
    assert set(WHOLE_BODY_SWAPS) == {
        "arterial_oxygen_content",
        PULMONARY_BLOOD_FLOW,
    }


def test_the_respiratory_mechanism_owns_arterial_oxygen_content() -> None:
    # The cardiovascular reference computes it from a saturation pinned at
    # 0.98 because it has no lungs. In the union the lungs exist.
    modules = whole_body_modules()
    producers = [
        name
        for name, module in modules.items()
        if "arterial_oxygen_content" in module.provided_signals()
    ]
    assert producers == ["pulmonary_gas_exchange"]


def test_the_cardiovascular_copy_keeps_its_own_name() -> None:
    # It is not deleted: it is the reference's own AO_2, and the coupled
    # tissue metabolism still computes it from the measured saturation. It
    # simply stops claiming to be the body's arterial oxygen content.
    modules = whole_body_modules()
    assert (
        CARDIOVASCULAR_ARTERIAL_OXYGEN_CONTENT
        in modules["tissue_metabolism"].provided_signals()
    )


def test_the_bridge_owns_pulmonary_blood_flow() -> None:
    modules = whole_body_modules()
    producers = [
        name
        for name, module in modules.items()
        if PULMONARY_BLOOD_FLOW in module.provided_signals()
    ]
    assert producers == ["pulmonary_flow_bridge"]


def test_the_boundary_no_longer_holds_what_the_union_computes() -> None:
    alone = build_respiratory_system()["respiratory_boundary"]
    in_union = whole_body_modules()["respiratory_boundary"]
    assert PULMONARY_BLOOD_FLOW in alone.provided_signals()
    assert PULMONARY_BLOOD_FLOW not in in_union.provided_signals()


# -- what the union still cannot compute -------------------------------


def test_the_three_remaining_held_values_are_named() -> None:
    # Honesty about the venous side: the union closes the arterial half of
    # the gas loop and not the venous half. These are held, not modelled,
    # and naming them is what keeps the union from reading as complete.
    assert set(STILL_HELD) == {
        "mixed_venous_oxygen_content",
        "mixed_venous_carbon_dioxide_content",
        "peripheral_chemoreceptor_firing_rate",
    }


def test_the_boundary_still_declares_itself_unvalidated() -> None:
    # A held value is not a model, and a union containing one says so.
    assert (
        whole_body_modules()["respiratory_boundary"].evidence()
        is EvidenceTier.UNVALIDATED
    )


def test_nothing_else_is_held() -> None:
    modules = whole_body_modules()
    held = modules["respiratory_boundary"].provided_signals()
    assert held == frozenset(STILL_HELD)


# -- mass balance and unit consistency ---------------------------------


def test_every_pool_a_module_requires_exists_in_the_compartment() -> None:
    engine = whole_body_system()
    available = set(engine.pool_names())
    for name, module in whole_body_modules().items():
        missing = set(module.required_pools()) - available
        assert not missing, f"{name} requires absent pools {sorted(missing)}"


def test_every_contributed_pool_exists_in_the_compartment() -> None:
    # A flux to an undeclared pool is mass leaving the system unrecorded.
    engine = whole_body_system()
    available = set(engine.pool_names())
    for name, module in whole_body_modules().items():
        missing = set(module.contributed_pools()) - available
        assert not missing, f"{name} contributes to absent pools {sorted(missing)}"


def test_signal_units_agree_across_every_boundary() -> None:
    # The engine enforces this, but asserting it here names the property
    # WP-10 is required to preserve rather than leaving it implicit in the
    # fact that the engine did not raise.
    modules = whole_body_modules()
    published: dict[str, str] = {}
    for module in modules.values():
        for signal, unit in module.signal_units().items():
            published[signal] = unit
    for name, module in modules.items():
        for signal, unit in module.required_signal_units().items():
            if signal in published:
                assert published[signal] == unit, (
                    f"{name} requires {signal} in {unit}, "
                    f"published in {published[signal]}"
                )


# -- the partitions are not disturbed ----------------------------------


def test_the_standalone_respiratory_system_still_builds() -> None:
    # The union applies its swaps to its own copies. If building the union
    # changed the partitions, every earlier reproduction would be at risk.
    alone = build_respiratory_system()
    assert PULMONARY_BLOOD_FLOW in alone["respiratory_boundary"].provided_signals()


def test_the_baseline_glucose_system_is_unchanged() -> None:
    baseline = build_baseline(BASELINE_CONFIG)
    baseline.assemble_rhs()
    assert len(baseline.evaluation_order()) == 7


# -- it runs -----------------------------------------------------------


def test_the_trajectory_union_integrates() -> None:
    engine = trajectory_system()
    moments = np.linspace(0.0, 10.0, 5)
    result = engine.run((0.0, 10.0), moments)
    values = np.asarray(result.y)
    assert values.shape[0] == len(engine.variable_names())
    assert np.all(np.isfinite(values)), "the union produced a non-finite state"


def test_the_glucose_states_match_the_standalone_run() -> None:
    # Reference consistency, in the only form the union can honestly claim:
    # nothing in the cardiovascular, respiratory or control partitions
    # touches a glucose pool, so the glucose trajectory inside the union
    # must be the trajectory the validated partition produces alone. If it
    # drifts, something is coupling that should not be.
    # Twenty units rather than the full meal: the property is an identity,
    # so it holds at any horizon, and the union costs about nine seconds of
    # wall clock per unit of t.
    moments = np.linspace(0.0, 20.0, 5)
    alone = build_baseline(BASELINE_CONFIG)
    union = trajectory_system()
    alone_run = alone.run((0.0, 20.0), moments)
    union_run = union.run((0.0, 20.0), moments)
    alone_names = list(alone.variable_names())
    union_names = list(union.variable_names())
    for pool in ("plasma_glucose", "plasma_insulin"):
        a = np.asarray(alone_run.y)[alone_names.index(pool)]
        b = np.asarray(union_run.y)[union_names.index(pool)]
        assert a == pytest.approx(b, rel=1e-6), pool


# -- the one partition that cannot carry a trajectory ------------------


def test_the_structural_union_contains_the_control_layer() -> None:
    # Its interfaces agree with everything else: that is a real result and
    # it is what the structural union claims.
    assert any(name in whole_body_modules() for name in TRAJECTORY_EXCLUSIONS)


def test_the_trajectory_union_excludes_the_control_layer() -> None:
    # And it cannot carry a trajectory, which is why the runnable assembly
    # leaves it out rather than producing a whole-body run that diverges.
    excluded = set(TRAJECTORY_EXCLUSIONS)
    assert excluded <= set(whole_body_modules())
    assert not (excluded & set(trajectory_modules()))


def test_the_exclusion_is_the_whole_difference() -> None:
    assert set(whole_body_modules()) - set(trajectory_modules()) == set(
        TRAJECTORY_EXCLUSIONS
    )


def test_the_control_layer_diverges_on_its_own() -> None:
    # The evidence for the exclusion, and the reason it is not WP-10's
    # defect to fix: the deposit does this with no union around it. WP-08
    # found its stiffness ratio at 9.8e10 and its circulatory plant never
    # deposited, and this is the consequence.
    from backend.organs.control.partition import control_system
    from backend.simulation.solvers.integrator import IntegrationFailed

    engine = control_system()
    with pytest.raises(IntegrationFailed):
        engine.run((0.0, 10.0), np.linspace(0.0, 10.0, 4))


# -- what the union actually couples, and what it does not --------------


def test_the_cardiorespiratory_loop_is_closed_in_both_directions() -> None:
    # The achievement. Before this assembly the coupled classes existed and
    # nothing used them, so the cardiovascular system ran on a saturation
    # pinned at 0.98 and the lungs ran on a held blood flow.
    modules = trajectory_modules()
    # lungs -> circulation: the measured saturation replaces the constant
    assert ARTERIAL_OXYGEN_SATURATION in modules["tissue_metabolism"].required_signals()
    assert (
        ARTERIAL_OXYGEN_SATURATION
        in modules["pulmonary_gas_exchange"].provided_signals()
    )
    # circulation -> lungs: real capillary flow replaces the held value
    assert (
        PULMONARY_CAPILLARY_FLOW in modules["pulmonary_flow_bridge"].required_signals()
    )
    assert PULMONARY_BLOOD_FLOW in modules["pulmonary_flow_bridge"].provided_signals()


def test_the_metabolic_organs_are_not_yet_joined_to_the_circulation() -> None:
    # The finding WP-10 has to state rather than hide. The eight metabolic
    # organs -- gut, liver, pancreas, kidney, periphery, the two
    # distributions and adipose -- share no signal and no pool with the
    # other fifty, in either direction. They co-integrate in one engine
    # without interacting, so the union is one *system* in the engineering
    # sense and two in the physiological one.
    modules = trajectory_modules()
    metabolic = set(build_baseline(BASELINE_CONFIG).evaluation_order()) | {
        "adipose_tissue"
    }
    rest = set(modules) - metabolic

    def union(names: set[str], attribute: str) -> set[str]:
        found: set[str] = set()
        for name in names:
            found |= set(getattr(modules[name], attribute)())
        return found

    assert (
        union(metabolic, "provided_signals") & union(rest, "required_signals") == set()
    )
    assert (
        union(rest, "provided_signals") & union(metabolic, "required_signals") == set()
    )
    assert (
        union(metabolic, "contributed_pools") & union(rest, "required_pools") == set()
    )
    assert (
        union(rest, "contributed_pools") & union(metabolic, "required_pools") == set()
    )


def test_the_two_halves_keep_different_time_bases() -> None:
    # Why joining them is not a matter of adding a signal. The
    # cardiovascular half is written in seconds and the renal, endocrine
    # and body modules carry an explicit `time_scale` to convert into it.
    # The metabolic half is written in minutes and converts nothing, so one
    # unit of the engine's `t` is a second to the heart and a minute to the
    # liver. Nothing crosses between them today, which is exactly why this
    # has been harmless; it stops being harmless the moment something does.
    modules = trajectory_modules()
    cardiovascular = modules["tissue_metabolism"].signal_units()
    assert "mL/s" in set(cardiovascular.values())
    metabolic = modules["periphery"].parameters
    assert metabolic.units["V_m0"] == "mg/kg/min"
    assert metabolic.units["p_2U"] == "1/min"
    assert "time_scale" not in metabolic.values


def test_the_beating_heart_caps_the_horizon() -> None:
    # The third limit on a whole-body trajectory, and the one that decides
    # what scenarios are reachable: the right ventricle fires a terminal
    # event every cardiac cycle, so a run long enough for a meal fires
    # thousands and the engine's own guard stops it. A 7-hour scenario with
    # a beat-resolved heart needs cardiac averaging or a multi-rate
    # integrator, and neither is built.
    engine = trajectory_system()
    ventricle = engine.module("right_ventricle")
    names = [event.name for event in ventricle.events()]
    assert "atrial_kick" in names, names
    # Five events per cardiac cycle from this one chamber. The engine stops
    # a run at a thousand, and a 420-unit run reaches that at t = 151.9 --
    # 1.32 beats per unit of t, which is 79 per minute if the unit is a
    # second. That is both a physiological heart rate and independent
    # confirmation that this half of the union reads t as seconds.
    assert len(names) == 5, names
