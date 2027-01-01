"""The endocrine subsystem runs on its own and composes with the rest of EVA.

WP-07's acceptance asks that a defined collection of endocrine feedback
loops run independently and integrate with the cardiovascular, renal and
metabolic simulators. These tests say exactly what each half of that is
shown to mean, and one of them records what is not possible yet.
"""

from __future__ import annotations

import numpy as np
import pytest

from backend.organs.endocrine import calcium, growth_hormone, hpa
from backend.organs.endocrine.system import (
    endocrine_compartment,
    endocrine_modules,
    endocrine_pool_units,
    endocrine_system,
    integrated_modules,
    integrated_system,
)
from backend.simulation.coupling.engine import MAX_EVENT_FIRINGS
from backend.simulation.standards import endocrine_reference as reference
from backend.simulation.standards.sbml_reference import worst_deviation

HOUR = 3600.0


# --- the subsystem on its own ------------------------------------------------


def test_the_three_axes_are_nineteen_organs_over_thirty_nine_pools() -> None:
    modules = endocrine_modules()
    assert len(modules) == 19
    assert len(endocrine_pool_units()) == 39
    engine = endocrine_system()
    engine.assemble_rhs()
    assert set(engine.evaluation_order()) == set(modules)
    assert len(engine.pool_names()) == 39


def test_no_two_axes_claim_the_same_pool_or_organ() -> None:
    # Three separate encodings: a shared pool name would merge two quantities
    # into one balance, and a shared organ name would drop one of them.
    names = [
        set(hpa.INITIAL_POOLS),
        set(growth_hormone.INITIAL_POOLS),
        set(calcium.SYMBOLS),
    ]
    for first in range(len(names)):
        for second in range(first + 1, len(names)):
            assert not names[first] & names[second]
    organs = [
        set(hpa.hpa_modules()),
        set(growth_hormone.growth_hormone_modules()),
        set(calcium.calcium_modules()),
    ]
    for first in range(len(organs)):
        for second in range(first + 1, len(organs)):
            assert not organs[first] & organs[second]


def test_each_axis_reproduces_its_reference_inside_the_subsystem() -> None:
    # The three run together without disturbing each other. A day is enough:
    # it covers the HPA's five stressors and the first calcium dose.
    engine = endocrine_system()
    trajectory = engine.run((0.0, 24.0 * HOUR), np.linspace(0.0, 24.0 * HOUR, 145))
    rows = {name: trajectory.y[index] for index, name in enumerate(trajectory.names)}

    adrenal = reference.simulate("hpa", t_end=24.0, samples=145)
    for symbol, pool in (
        ("c", "hypophyseal_portal_crh"),
        ("a", "plasma_corticotropin"),
        ("o", "plasma_cortisol"),
    ):
        assert worst_deviation(rows[pool], adrenal[symbol]) < 1e-6, symbol

    somatotropic = reference.simulate("growth_hormone", t_end=24.0, samples=145)
    assert worst_deviation(rows["plasma_growth_hormone"], somatotropic["GH"]) < 1e-7

    mineral = reference.simulate("calcium", t_end=24.0, samples=145)
    assert worst_deviation(rows["plasma_parathyroid_hormone"], mineral["PTH"]) < 1e-6
    assert worst_deviation(rows["plasma_calcium"], mineral["P"]) < 1e-6


def test_a_pool_the_subsystem_does_not_have_is_refused_by_name() -> None:
    with pytest.raises(KeyError, match="not endocrine pools"):
        endocrine_compartment({"plasma_glucose": 5.0})


# --- composition with the rest of EVA ---------------------------------------


def test_four_partitions_assemble_into_one_engine() -> None:
    # This is the integration claim, over all three simulators WP-07 names. The engine refuses a pool with two
    # producers, a signal with none or two, a unit mismatch across a boundary
    # and a cycle in the signal graph, so a union that assembles is a union
    # whose interfaces agree.
    engine = integrated_system()
    engine.assemble_rhs()
    assert len(integrated_modules()) == 49
    assert len(engine.pool_names()) == 68
    assert len(engine.variable_names()) == 99
    # And the endocrine and metabolic organs are all in it, none renamed.
    assert set(endocrine_modules()) <= set(engine.evaluation_order())
    assert {"gut", "liver", "pancreas", "periphery"} <= set(engine.evaluation_order())


def test_the_respiratory_partition_is_the_one_that_does_not_join() -> None:
    # A finding, not an omission. Two producers of the arterial oxygen
    # content, and the engine is right to refuse: choosing between them is a
    # modelling judgement, and the registry records it as an absence.
    from backend.organs.respiratory.system import build_respiratory_system

    respiratory = build_respiratory_system()
    union = integrated_system()
    published = {
        signal
        for key in union.evaluation_order()
        for signal in union.module(key).provided_signals()
    }
    clashing = {
        signal
        for module in respiratory.values()
        for signal in module.provided_signals()
    } & published
    assert clashing == {"arterial_oxygen_content"}
    # Named, so that resolving it later has to change this test too.
    assert (
        "arterial_oxygen_content"
        in respiratory["pulmonary_gas_exchange"].provided_signals()
    )
    assert (
        "arterial_oxygen_content"
        in union.module("tissue_metabolism").provided_signals()
    )


def test_composition_does_not_perturb_the_endocrine_axes() -> None:
    # The part that would break if the union interfered: every endocrine pool
    # inside the union follows the trajectory it has on its own. Measured at
    # five seconds, which is the cardiovascular partition's timescale --
    # 1.1e-08 at eight seconds, 5.0e-08 at sixty.
    span = 5.0
    times = np.linspace(0.0, span, 41)

    union = integrated_system()
    together = union.run((0.0, span), times)
    inside = {name: together.y[i] for i, name in enumerate(together.names)}

    alone = endocrine_system()
    apart = alone.run((0.0, span), times)

    for index, name in enumerate(apart.names):
        assert worst_deviation(inside[name], apart.y[index]) < 1e-6, name

    # The heart really is beating in that run, so this is composition under
    # load and not a union that sat still.
    assert any("beat" in name for name, _ in together.events)


def test_an_endocrine_span_of_the_union_is_out_of_reach_for_now() -> None:
    """The multi-scale gap, measured rather than asserted.

    The cardiovascular partition resolves individual heartbeats, each a
    terminal event the engine stops and restarts at. The endocrine axes run
    over hours and days. Counting the beats in a few seconds of the union
    and extrapolating shows the collision: a day needs tens of thousands of
    event restarts, far past `MAX_EVENT_FIRINGS`.

    Measured by exhausting the guard once, which is why this test does not:
    a 24-hour union run takes 461 seconds to reach the refusal, and the
    refusal is the engine's own tested behaviour. What belongs here is the
    rate that causes it.
    """
    span = 5.0
    union = integrated_system()
    trajectory = union.run((0.0, span), np.linspace(0.0, span, 11))
    beats = sum(1 for name, _ in trajectory.events if "beat" in name)
    assert beats > 0

    a_day = beats * (24.0 * HOUR / span)
    assert a_day > 10.0 * MAX_EVENT_FIRINGS, (
        f"{beats} beats in {span} s extrapolates to {a_day:.0f} a day, "
        f"against a guard of {MAX_EVENT_FIRINGS}"
    )


def test_the_fluid_regulatory_hormones_are_in_the_union_from_elsewhere() -> None:
    # WP-07 lists fluid-regulatory hormones. They are not in these three
    # axes: renin, angiotensin, aldosterone and the antidiuretic hormone come
    # from the cardiovascular and renal reference, and the union is where the
    # two partitions meet.
    modules = integrated_modules()
    assert {"renin", "angiotensin", "regulated_aldosterone"} <= set(modules)
    pools = set(integrated_system().pool_names())
    assert "plasma_renin_concentration" in pools
    assert "at1_bound_angiotensin_ii" in pools
