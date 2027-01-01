"""The restored renal and endocrine regulation, checked against the reference.

Every quantity here was frozen by the SBML export at the value its equation
takes at the reference's operating point. So recomputing it from the equation
has a target that nobody chose: the export's own constant. A transcription
that is wrong in any way that matters at this operating point fails.
"""

from __future__ import annotations

import math
from pathlib import Path

import pytest

from backend.organs.renal import regulation
from backend.simulation.standards import biouml_reference as reference

ASSIGNMENTS = tuple(
    sorted(
        qualified
        for qualified in reference.frozen_variable_split()[0]
        if reference.equation(*qualified.split("__", 1)).kind == "scalar"
    )
)

RATES = tuple(
    sorted(
        qualified
        for qualified in reference.frozen_variable_split()[0]
        if reference.equation(*qualified.split("__", 1)).kind == "rate"
    )
)


def test_the_restored_set_is_the_whole_renal_and_endocrine_freeze() -> None:
    assert len(ASSIGNMENTS) == 27
    assert len(RATES) == 1
    assert set(regulation.RESTORED) == set(ASSIGNMENTS) | set(RATES)


#: Quantities whose frozen constant is only as consistent as the export's own
#: snapshot of the variable they read. Fourteen restored equations read an
#: assignment-ruled input, whose `value` attribute in the export is a recorded
#: sample rather than a defining constant. Thirteen still agree to 1e-9
#: because they sit on flat parts of their own sigmoids. `alpha_map` sits on
#: the steep part of its -- the sympathetic drive is most sensitive to
#: pressure exactly where pressure normally is -- so the sample's granularity
#: shows. `test_the_drive_is_exact_at_the_pressure_its_own_constant_implies`
#: locates the discrepancy in that sample, not in the equation.
SNAPSHOT_SENSITIVE = {"Nervous_system__alpha_map": 1e-5}


def _snapshot_closure() -> dict[str, float]:
    """`SNAPSHOT_SENSITIVE`, plus everything that reads it, however far down.

    When the whole cascade is recomputed from itself rather than from the
    export, a quantity that multiplies `alpha_map` inherits its discrepancy:
    the sympathetic drive does, and so in turn do the two gains that read the
    drive and the reabsorption fractions that read those. Computed from the
    dependency graph rather than listed, so that restoring another equation
    cannot quietly leave a stale list behind.
    """
    dependencies: dict[str, set[str]] = {}
    for qualified in regulation.RESTORED:
        module, variable = qualified.split("__", 1)
        formula = reference.equation(module, variable).formula
        dependencies[qualified] = {
            regulation.resolve(module, bare) for bare in reference.free_names(formula)
        }

    inherited = dict(SNAPSHOT_SENSITIVE)
    changed = True
    while changed:
        changed = False
        for qualified, reads in dependencies.items():
            if qualified in inherited:
                continue
            touched = reads & set(inherited)
            if touched:
                inherited[qualified] = max(inherited[name] for name in touched)
                changed = True
    return inherited


@pytest.mark.parametrize("qualified", ASSIGNMENTS)
def test_each_restored_assignment_reproduces_its_frozen_constant(
    qualified: str,
) -> None:
    frozen = reference.reference_steady_state()[qualified]
    module, variable = qualified.split("__", 1)
    tolerance = SNAPSHOT_SENSITIVE.get(qualified, 1e-9)
    assert regulation.recompute(module, variable) == pytest.approx(
        frozen, rel=tolerance
    )


def test_the_drive_is_exact_at_the_pressure_its_own_constant_implies() -> None:
    # The one quantity above 1e-9, diagnosed rather than tolerated. Inverting
    # the restored sigmoid for the mean arterial pressure that would produce
    # the export's frozen `alpha_map` gives a pressure 3.9e-05 mmHg from the
    # one the export stores for `MAP`. At that pressure the equation is exact,
    # so what differs is the export's sample of a ruled variable, not the
    # transcription of the equation that reads it.
    state = reference.reference_steady_state()
    frozen = state["Nervous_system__alpha_map"]
    implied = 100.0 + 15.0 * math.log(1.1 / (frozen - 0.5) - 1.0)

    assert implied == pytest.approx(state["Left_ventricle__MAP"], abs=1e-4)
    assert regulation.recompute(
        "Nervous_system", "alpha_map", overrides={"Left_ventricle__MAP": implied}
    ) == pytest.approx(frozen, rel=1e-12)


@pytest.mark.parametrize("qualified", RATES)
def test_each_restored_rate_vanishes_at_the_reference_steady_state(
    qualified: str,
) -> None:
    # The export was deposited at a steady state, so a restored derivative has
    # a different target from a restored assignment: not the constant, but
    # zero. `N_al` is the aldosterone pool, whose secretion and clearance
    # balance there.
    module, variable = qualified.split("__", 1)
    assert regulation.recompute(module, variable) == pytest.approx(0.0, abs=1e-6)


def test_the_cascade_is_self_consistent_not_merely_anchored() -> None:
    # Each assignment above was checked with its inputs taken from the
    # reference. That leaves open whether the chain agrees with itself: the
    # proximal reabsorption reads three multipliers which are themselves
    # restored. Recomputing it from recomputed inputs is the stronger claim.
    recomputed = {
        name: regulation.recompute(*name.split("__", 1)) for name in ASSIGNMENTS
    }
    frozen = reference.reference_steady_state()
    inherited = _snapshot_closure()
    for name, value in recomputed.items():
        tolerance = inherited.get(name, 1e-9)
        nested = regulation.recompute(*name.split("__", 1), overrides=recomputed)
        assert nested == pytest.approx(value, rel=tolerance)
        assert nested == pytest.approx(frozen[name], rel=tolerance)


def test_a_name_resolves_inside_its_own_module_first() -> None:
    # `glucose` exists in two modules. The osmolality equation is the hormonal
    # system's, so it must read the hormonal system's glucose.
    assert (
        regulation.resolve("Hormonal_system", "glucose") == "Hormonal_system__glucose"
    )
    assert regulation.resolve("Sodium", "glucose") == "Sodium__glucose"


def test_a_name_absent_from_its_module_resolves_across_the_model() -> None:
    # The sympathetic drive reads the mean arterial pressure, which the left
    # ventricle owns.
    assert regulation.resolve("Nervous_system", "MAP") == "Left_ventricle__MAP"


def test_an_unresolvable_name_is_an_error() -> None:
    with pytest.raises(KeyError, match="not_a_quantity"):
        regulation.resolve("Sodium", "not_a_quantity")


def test_an_override_is_used_in_place_of_the_reference_value() -> None:
    # This is how a scenario is run: the equation is the reference's, the
    # operating point is not.
    frozen = reference.reference_steady_state()["Sodium__psi_al"]
    raised = regulation.recompute(
        "Sodium",
        "psi_al",
        overrides={"Aldosterone__C_al": 4.0 * frozen * 0 + 400.0},
    )
    assert raised > frozen


def test_aldosterone_rises_with_angiotensin() -> None:
    # The mechanism WP-06 exists to restore: in the export this is a constant,
    # so angiotensin could not reach aldosterone at all.
    low = regulation.recompute(
        "Aldosterone", "ksi_at", overrides={"Angiotensin__AT1_ANGII": 5.0}
    )
    high = regulation.recompute(
        "Aldosterone", "ksi_at", overrides={"Angiotensin__AT1_ANGII": 50.0}
    )
    assert high > low


def test_sodium_reabsorption_is_capped_at_unity() -> None:
    # `min(1, ...)` in all three reabsorption fractions. A fraction above one
    # would reabsorb more sodium than was delivered.
    for variable in ("eta_pt_sodreab", "eta_dt_sodreab", "eta_cd_sodreab"):
        enormous = regulation.recompute(
            "Sodium",
            variable,
            overrides={
                "Sodium__n_eta_pt": 1e6,
                "Sodium__n_eps_dt": 1e6,
                "Sodium__n_eta_cd": 1e6,
            },
        )
        assert enormous == pytest.approx(1.0)


def test_the_glucose_excretion_kidney_is_not_touched_by_any_of_this() -> None:
    # WP-06 requires the original glucose-excretion mechanism to stay a
    # separately testable component. It is a different reference and a
    # different publication; nothing here may import it or be imported by it.
    import backend.organs.renal.kidney as kidney

    assert "regulation" not in Path(kidney.__file__).read_text(encoding="utf-8")
    assert "kidney" not in Path(regulation.__file__).read_text(encoding="utf-8")
