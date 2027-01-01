"""The abnormality scenarios, each judged by its own mechanism.

A scenario is only worth having if it is distinguishable from the others. So
these tests do not merely check that each one makes gas exchange worse: they
check that each worsens it in the *pattern* its mechanism implies, because a
model in which shunt and hypoventilation look the same cannot be used to
tell them apart, which is the only reason a clinician would want either.

**These are four-minute responses, not steady states.** The system is still
drifting at 240 s -- hypoventilation's arterial oxygen is 101 mmHg at 90 s,
97 at 120 and 82 at 240 -- because the mixed venous point is held fixed and
nothing closes the loop back to it. Every number here is therefore a
comparison at a common horizon, never an equilibrium, and the thresholds
below would change if the horizon did.

**This file is the slowest thing in the suite**, and knowingly so: seven
independent integrations of eighteen coupled states through a Picard-solved
signal cycle, which coverage instrumentation makes several times slower
again. Shortening the window was tried and rejected -- at 120 s the
scenarios have not separated enough for the pattern tests to mean anything,
so the cost buys the only result the file exists for. `lru_cache` on
`_arterial` already removes the duplicate runs.
"""

from __future__ import annotations

from functools import cache

import pytest
from scipy.integrate import solve_ivp

from backend.digital_human.state.schema import Pool
from backend.organs.respiratory.abnormalities import (
    ABNORMALITIES,
    apply_abnormality,
)
from backend.organs.respiratory.gas_exchange import (
    PULMONARY_GAS_EXCHANGE_PARAMETERS,
)
from backend.organs.respiratory.mechanics import LUNG_MECHANICS_PARAMETERS
from backend.organs.respiratory.spencer import partial_pressures
from backend.organs.respiratory.system import build_respiratory_system
from backend.simulation.coupling.blood import BloodCompartment
from backend.simulation.coupling.engine import CouplingEngine
from backend.simulation.standards.respiratory_reference import PASCAL_PER_MMHG

T_END = 240.0

_BASE = {
    "pulmonary_gas_exchange": PULMONARY_GAS_EXCHANGE_PARAMETERS,
    "lung_mechanics": LUNG_MECHANICS_PARAMETERS,
}


@cache
def _arterial(scenario: str | None) -> tuple[float, float]:
    """Arterial tensions in mmHg after four minutes, healthy or not."""
    modules = build_respiratory_system()

    if scenario is not None:
        abnormality = ABNORMALITIES[scenario]
        target = modules[abnormality.module]
        target.initialize(
            apply_abnormality(_BASE[abnormality.module], abnormality),
            target.initial_state(),
        )

    return _solve(modules)


def _solve(modules: dict[str, object]) -> tuple[float, float]:
    blood = BloodCompartment(
        pools={"plasma_glucose": Pool(name="plasma_glucose", value=90.0, unit="mg/dL")}
    )
    engine = CouplingEngine(modules=modules, blood=blood)  # type: ignore[arg-type]

    solution = solve_ivp(
        engine.assemble_rhs(),
        (0.0, T_END),
        engine.initial_vector(),
        method="LSODA",
        rtol=1e-7,
        atol=1e-9,
    )
    assert solution.success, solution.message

    final = engine.unpack(solution.y[:, -1]).organs["arterial_gas_transport"].variables
    oxygen, carbon_dioxide = partial_pressures(
        final["arterial_compartment_oxygen_content"],
        final["arterial_compartment_carbon_dioxide_content"],
    )
    return oxygen / PASCAL_PER_MMHG, carbon_dioxide / PASCAL_PER_MMHG


def _arterial_with(
    module: str, changes: tuple[tuple[str, float], ...]
) -> tuple[float, float]:
    """The same run with an ad-hoc parameter change, for tests that need one."""
    from backend.digital_human.state.schema import ParameterSet

    base = _BASE[module]
    changed = dict(changes)
    modules = build_respiratory_system()
    target = modules[module]
    target.initialize(
        ParameterSet(
            values={**base.values, **changed},
            units=dict(base.units),
            citation=base.citation,
            unsourced=sorted(set(base.unsourced) | set(changed)),
        ),
        target.initial_state(),
    )
    return _solve(modules)


@pytest.fixture(scope="module")
def healthy() -> tuple[float, float]:
    return _arterial(None)


def test_every_scenario_names_a_module_that_has_its_parameters() -> None:
    for name, abnormality in ABNORMALITIES.items():
        assert abnormality.name == name
        assert abnormality.module in _BASE
        assert set(abnormality.changes) <= set(_BASE[abnormality.module].values), name


def test_a_scenario_applied_to_the_wrong_module_is_refused() -> None:
    """Silently doing nothing would be the worst available failure."""
    with pytest.raises(KeyError, match="silently do nothing"):
        apply_abnormality(LUNG_MECHANICS_PARAMETERS, ABNORMALITIES["shunt"])


def test_a_scenario_value_is_never_inherited_as_sourced() -> None:
    changed = apply_abnormality(
        LUNG_MECHANICS_PARAMETERS, ABNORMALITIES["hypoventilation"]
    )

    # P_mus_min is sourced in the healthy parameter set and must not stay so.
    assert "P_mus_min" not in LUNG_MECHANICS_PARAMETERS.unsourced
    assert "P_mus_min" in changed.unsourced


def test_the_healthy_system_is_the_baseline_the_scenarios_depart_from(
    healthy: tuple[float, float],
) -> None:
    oxygen, carbon_dioxide = healthy

    assert 100.0 < oxygen < 120.0
    assert 35.0 < carbon_dioxide < 42.0


@pytest.mark.parametrize(
    "scenario", ["shunt", "diffusion_impairment", "hypoventilation"]
)
def test_the_three_working_scenarios_lower_arterial_oxygen(
    healthy: tuple[float, float], scenario: str
) -> None:
    """Three of the five. The other two are listed, and tested, separately:
    `dead_space` because this model cannot represent it, and
    `compensated_weakness` because the control loop more than covers it.
    """
    oxygen, _ = _arterial(scenario)

    assert oxygen < healthy[0], f"{scenario} did not impair oxygenation"


def test_shunt_costs_oxygen_far_more_than_it_costs_carbon_dioxide(
    healthy: tuple[float, float],
) -> None:
    """The signature of shunt, and the reason it answers poorly to oxygen.

    Carbon dioxide's dissociation curve is nearly linear where both venous
    and capillary blood sit, so mixing the two costs it little. Oxygen's is
    flat at the capillary end and steep at the venous end, so the same
    mixture loses a great deal of tension.
    """
    oxygen, carbon_dioxide = _arterial("shunt")

    oxygen_cost = healthy[0] - oxygen
    carbon_dioxide_cost = carbon_dioxide - healthy[1]

    assert oxygen_cost > 15.0
    assert carbon_dioxide_cost < oxygen_cost / 3.0


def test_diffusion_impairment_spares_carbon_dioxide(
    healthy: tuple[float, float],
) -> None:
    """k_CO2 is 29 times k_O2, so the membrane fails for oxygen first."""
    oxygen, carbon_dioxide = _arterial("diffusion_impairment")

    assert oxygen < healthy[0] - 5.0
    assert carbon_dioxide < healthy[1] + 3.0


def test_hypoventilation_moves_both_gases_together(
    healthy: tuple[float, float],
) -> None:
    """What distinguishes it from the two gas-exchange scenarios.

    Shunt and diffusion impairment leave carbon dioxide near normal because
    its transport has margin to spare. Hypoventilation reduces alveolar
    ventilation itself, so both gases move, and the ratio of the two
    movements is what a clinician would use to tell them apart.
    """
    oxygen, carbon_dioxide = _arterial("hypoventilation")

    assert oxygen < healthy[0] - 20.0
    assert carbon_dioxide > healthy[1] + 5.0


def test_the_control_loop_is_quiet_at_the_resting_point(
    healthy: tuple[float, float],
) -> None:
    """Disabling the chemoreceptors changes nothing in a healthy model.

    Arterial P_CO2 settles at 38 mmHg, below the 40 mmHg nominal, so the
    central drive is negative and the threshold is never crossed. Worth
    asserting because it establishes that every difference the control
    scenarios show is the loop responding to a disturbance, not the loop
    having been active all along.
    """
    quiet = _arterial_with(
        "lung_mechanics",
        (("flag_P_mus_control", 0.0), ("flag_RR_control", 0.0)),
    )

    assert quiet == pytest.approx(healthy, rel=1e-6)


def test_the_chemoreceptor_loop_overcompensates_a_weak_muscle(
    healthy: tuple[float, float],
) -> None:
    """The finding that forced `hypoventilation` to suppress the loop.

    Identical mechanics in both scenarios -- a -600 Pa inspiratory muscle
    against -980 -- and opposite outcomes. With the loop intact the rising
    carbon dioxide engages a central response whose authority exceeds the
    deficit, so the arterial gases end up better than healthy; with it
    suppressed they are frankly abnormal. The difference is the control
    loop and nothing else, which is why both are kept.
    """
    compensated = _arterial("compensated_weakness")
    uncompensated = _arterial("hypoventilation")

    assert compensated[0] > healthy[0]
    assert compensated[1] < healthy[1]
    assert uncompensated[0] < healthy[0] - 20.0
    assert uncompensated[1] > healthy[1] + 5.0


def test_this_model_cannot_represent_dead_space_disease(
    healthy: tuple[float, float],
) -> None:
    """A recorded limitation, asserted so it cannot be forgotten.

    Five times the anatomical dead space -- 60 mL to 300 mL, against a tidal
    volume near 500 mL -- should cost tens of mmHg. It costs under one,
    because the reference's dead space is a well-mixed compartment that a
    single breath washes to nearly inspired composition, rather than a
    conduit that returns the previous breath's alveolar gas first.

    If a future change to the airway model makes this test fail, that is
    good news and the scenario's `expected` text should change with it.
    """
    oxygen, carbon_dioxide = _arterial("dead_space")

    assert abs(oxygen - healthy[0]) < 1.0
    assert abs(carbon_dioxide - healthy[1]) < 1.0
