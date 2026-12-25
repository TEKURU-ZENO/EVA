"""The claim this whole slice exists to test.

Five organ modules, each owning only its own state, exchanging only through
pools and signals the coupling engine controls, must reproduce the monolithic
published model they were partitioned from. If they do, the decomposition is
faithful. If they do not, either the partition or the engine is wrong, and
nothing built on top of it means anything.
"""

import numpy as np
import pytest

from backend.experiments.config import BASELINE_CONFIG, ScenarioConfig, build_baseline
from backend.simulation.parameters.sets import (
    NORMAL_SUBJECT,
    ParameterConflict,
    merge_parameter_sets,
)
from backend.simulation.standards.sbml_reference import load_golden
from backend.validation.equivalence import max_relative_deviation

GOLDEN = "tests/fixtures/reference_trajectory.npz"

#: The plan's criterion, from the design's validation section.
EQUIVALENCE_TOLERANCE = 1e-4


def test_partitioned_system_reproduces_reference():
    """The headline claim: partitioned equals monolithic, within 1e-4."""
    reference = load_golden(GOLDEN)
    engine = build_baseline(BASELINE_CONFIG)
    trajectory = engine.run(
        t_span=(0.0, BASELINE_CONFIG.t_end_min),
        t_eval=reference.time,
        rtol=1e-9,
        atol=1e-11,
    )

    volume_glucose = NORMAL_SUBJECT.require("V_G")
    volume_insulin = NORMAL_SUBJECT.require("V_I")
    glucose = trajectory["plasma_glucose"] / volume_glucose
    insulin = trajectory["plasma_insulin"] / volume_insulin

    glucose_deviation = max_relative_deviation(glucose, reference.plasma_glucose)
    insulin_deviation = max_relative_deviation(insulin, reference.plasma_insulin)

    assert glucose_deviation < EQUIVALENCE_TOLERANCE, (
        f"plasma glucose deviates by {glucose_deviation:.3e}"
    )
    assert insulin_deviation < EQUIVALENCE_TOLERANCE, (
        f"plasma insulin deviates by {insulin_deviation:.3e}"
    )


def test_every_state_variable_reproduces_reference():
    """Not just the two observables: every partitioned state variable.

    Agreement on glucose and insulin alone could hide compensating errors --
    a gut that empties too fast against a liver that produces too little. This
    pins each compartment to the reference separately.
    """
    reference = load_golden(GOLDEN)
    trajectory = build_baseline(BASELINE_CONFIG).run(
        t_span=(0.0, BASELINE_CONFIG.t_end_min),
        t_eval=reference.time,
        rtol=1e-9,
        atol=1e-11,
    )

    mapping = {
        "plasma_glucose": "G_p",
        "tissue_glucose": "G_t",
        "liver_insulin": "I_l",
        "plasma_insulin": "I_p",
        "portal_insulin": "I_po",
        "gut.Q_sto1": "Q_sto1",
        "gut.Q_sto2": "Q_sto2",
        "gut.Q_gut": "Q_gut",
        "liver.I_1": "I_1",
        "liver.I_d": "I_d",
        "periphery.X": "X",
        "pancreas.Y": "Y",
    }

    deviations = {
        ours: max_relative_deviation(trajectory[ours], reference.species[theirs])
        for ours, theirs in mapping.items()
    }
    worst = max(deviations, key=deviations.get)

    assert deviations[worst] < EQUIVALENCE_TOLERANCE, (
        f"worst variable {worst} deviates by {deviations[worst]:.3e}; "
        f"all: { {k: f'{v:.2e}' for k, v in deviations.items()} }"
    )


def test_every_parameter_is_cited_or_marked_unsourced():
    """No unattributed numbers reach a result."""
    for key in NORMAL_SUBJECT.values:
        assert NORMAL_SUBJECT.citation is not None or NORMAL_SUBJECT.is_unsourced(
            key
        ), f"parameter {key!r} has no provenance"
        assert key in NORMAL_SUBJECT.units, f"parameter {key!r} has no unit"


def test_merge_rejects_conflicting_values():
    """Two modules declaring one parameter differently is caught, not averaged.

    m_1 and V_G are each declared by two modules. The merge is what keeps the
    copies honest; without this check they could drift apart silently.
    """
    from backend.digital_human.state.schema import ParameterSet

    first = ParameterSet(
        values={"m_1": 0.19}, units={"m_1": "1/min"}, citation="a"
    )
    second = ParameterSet(
        values={"m_1": 0.20}, units={"m_1": "1/min"}, citation="b"
    )

    with pytest.raises(ParameterConflict) as excinfo:
        merge_parameter_sets(first, second)

    assert "m_1" in str(excinfo.value)


def test_merge_rejects_conflicting_units():
    from backend.digital_human.state.schema import ParameterSet

    first = ParameterSet(values={"k": 1.0}, units={"k": "1/min"}, citation="a")
    second = ParameterSet(values={"k": 1.0}, units={"k": "1/h"}, citation="b")

    with pytest.raises(ParameterConflict):
        merge_parameter_sets(first, second)


def test_baseline_meal_is_the_published_dose():
    assert BASELINE_CONFIG.meal.dose_mg == 78_000.0
    assert BASELINE_CONFIG.meal.is_instantaneous
    assert BASELINE_CONFIG.t_end_min == 420.0


def test_scenario_parameter_override_reaches_every_module():
    """A subject-level override must not be shadowed by a module default.

    V_G is read by two modules. If either held its own copy instead of reading
    the scenario's parameters, this would change one and not the other.
    """
    altered = BASELINE_CONFIG.model_copy(
        update={
            "name": "altered",
            "parameters": NORMAL_SUBJECT.model_copy(
                update={"values": {**NORMAL_SUBJECT.values, "V_G": 2.5}}
            ),
        }
    )
    engine = build_baseline(altered)

    for key in ("glucose_distribution", "pancreas"):
        module = engine._modules[key]
        assert module.parameters.require("V_G") == 2.5, (
            f"{key} did not see the override"
        )


def test_assembled_system_has_no_unused_or_missing_pool():
    """Every pool is both fed and read; nothing is wired to nothing."""
    engine = build_baseline(BASELINE_CONFIG)
    modules = engine._modules.values()

    contributed = set().union(*(m.contributed_pools() for m in modules))
    required = set().union(*(m.required_pools() for m in modules))
    pools = set(engine.variable_names()[:5])

    assert contributed == pools, f"pools nothing feeds: {pools - contributed}"
    assert required <= pools
