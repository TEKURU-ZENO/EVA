"""The regulated nephron: the same modules, with their control loops closed.

Each test here has two halves. First, at the reference's own operating point a
regulated module must agree with the pinned module it replaces -- otherwise
closing a loop has silently moved the model. Second, away from that point it
must respond, which the pinned module cannot: in the export these quantities
are constants, so aldosterone cannot reach the distal tubule at all.
"""

from __future__ import annotations

import pytest

from backend.organs.body.fluids import ADH_CONCENTRATION
from backend.organs.cardiovascular.control import RENAL_SYMPATHETIC_ACTIVITY
from backend.organs.cardiovascular.signals import (
    BLOOD_VISCOSITY,
    DISTAL_SODIUM_DELIVERY,
    GLOMERULAR_FILTRATION_RATE,
    MACULA_DENSA_SODIUM_FLOW,
    MEAN_ARTERIAL_PRESSURE,
    NATRIURETIC_PEPTIDE,
    PLASMA_SODIUM_CONCENTRATION,
    URINE_FLOW,
)
from backend.organs.cardiovascular.systemic import HAEMATOCRIT
from backend.organs.endocrine.raas import ALDOSTERONE_CONCENTRATION, Aldosterone
from backend.organs.renal import regulated
from backend.organs.renal.glomerulus import (
    GLOMERULUS_PARAMETERS,
    GlomerularFiltration,
)
from backend.organs.renal.tubules import (
    DIURESIS_PARAMETERS,
    TUBULAR_SODIUM_PARAMETERS,
    URINARY_SODIUM_EXCRETION,
    Diuresis,
    TubularSodium,
)
from backend.simulation.standards import biouml_reference as reference

STATE = reference.reference_steady_state()


def _started(organ, parameters):  # type: ignore[no-untyped-def]
    organ.initialize(parameters, organ.initial_state())
    organ.validate()
    return organ


# --- aldosterone ------------------------------------------------------------


def test_regulated_aldosterone_carries_the_pool_the_export_froze() -> None:
    organ = _started(
        regulated.RegulatedAldosterone(), regulated.REGULATED_ALDOSTERONE_PARAMETERS
    )
    assert set(organ.initial_state().variables) == {"aldosterone_secretion_signal"}
    assert organ.required_pools() == frozenset({"at1_bound_angiotensin_ii"})


def test_regulated_aldosterone_matches_the_frozen_concentration() -> None:
    organ = _started(
        regulated.RegulatedAldosterone(), regulated.REGULATED_ALDOSTERONE_PARAMETERS
    )
    computed = organ._compute(
        0.0,
        {"at1_bound_angiotensin_ii": STATE["Angiotensin__AT1_ANGII"]},
        organ.initial_state(),
        {},
    )
    assert computed.signals[ALDOSTERONE_CONCENTRATION] == pytest.approx(
        STATE["Aldosterone__C_al"], rel=1e-9
    )


def test_regulated_aldosterone_is_at_rest_where_the_reference_is() -> None:
    # The export was deposited at a steady state, so the restored secretion
    # must balance its clearance there rather than drift.
    organ = _started(
        regulated.RegulatedAldosterone(), regulated.REGULATED_ALDOSTERONE_PARAMETERS
    )
    computed = organ._compute(
        0.0,
        {"at1_bound_angiotensin_ii": STATE["Angiotensin__AT1_ANGII"]},
        organ.initial_state(),
        {},
    )
    assert computed.derivatives["aldosterone_secretion_signal"] == pytest.approx(
        0.0, abs=1e-8
    )


def test_aldosterone_follows_angiotensin() -> None:
    # The loop WP-06 restores. In the pinned module this is flat.
    organ = _started(
        regulated.RegulatedAldosterone(), regulated.REGULATED_ALDOSTERONE_PARAMETERS
    )
    state = organ.initial_state()
    low = organ._compute(0.0, {"at1_bound_angiotensin_ii": 5.0}, state, {})
    high = organ._compute(0.0, {"at1_bound_angiotensin_ii": 60.0}, state, {})
    assert (
        high.derivatives["aldosterone_secretion_signal"]
        > low.derivatives["aldosterone_secretion_signal"]
    )

    pinned = _started(Aldosterone(), regulated.pinned_aldosterone_parameters())
    flat_low = pinned._compute(0.0, {}, pinned.initial_state(), {})
    flat_high = pinned._compute(0.0, {}, pinned.initial_state(), {})
    assert (
        flat_low.signals[ALDOSTERONE_CONCENTRATION]
        == flat_high.signals[ALDOSTERONE_CONCENTRATION]
    )


# --- distal sodium ----------------------------------------------------------


def _tubular_signals() -> dict[str, float]:
    return {
        MACULA_DENSA_SODIUM_FLOW: STATE["Sodium__Fi_md_sod"],
        ALDOSTERONE_CONCENTRATION: STATE["Aldosterone__C_al"],
        NATRIURETIC_PEPTIDE: STATE["Hormonal_system__C_anp"],
    }


def test_regulated_tubule_agrees_with_the_pinned_one_at_the_reference_point() -> None:
    regulated_organ = _started(
        regulated.RegulatedTubularSodium(), regulated.REGULATED_TUBULAR_PARAMETERS
    )
    pinned = _started(TubularSodium(), TUBULAR_SODIUM_PARAMETERS)

    here = regulated_organ._compute(
        0.0, {}, regulated_organ.initial_state(), _tubular_signals()
    )
    there = pinned._compute(
        0.0,
        {},
        pinned.initial_state(),
        {MACULA_DENSA_SODIUM_FLOW: STATE["Sodium__Fi_md_sod"]},
    )
    assert here.signals[URINARY_SODIUM_EXCRETION] == pytest.approx(
        there.signals[URINARY_SODIUM_EXCRETION], rel=1e-9
    )
    assert here.signals[DISTAL_SODIUM_DELIVERY] == pytest.approx(
        there.signals[DISTAL_SODIUM_DELIVERY], rel=1e-9
    )


def test_aldosterone_retains_sodium() -> None:
    organ = _started(
        regulated.RegulatedTubularSodium(), regulated.REGULATED_TUBULAR_PARAMETERS
    )
    state = organ.initial_state()
    signals = _tubular_signals()
    baseline = organ._compute(0.0, {}, state, signals).signals[URINARY_SODIUM_EXCRETION]

    raised = dict(signals)
    raised[ALDOSTERONE_CONCENTRATION] = 4.0 * signals[ALDOSTERONE_CONCENTRATION]
    with_more = organ._compute(0.0, {}, state, raised).signals[URINARY_SODIUM_EXCRETION]

    assert with_more < baseline


def test_the_natriuretic_peptide_opposes_aldosterone() -> None:
    organ = _started(
        regulated.RegulatedTubularSodium(), regulated.REGULATED_TUBULAR_PARAMETERS
    )
    state = organ.initial_state()
    signals = _tubular_signals()
    baseline = organ._compute(0.0, {}, state, signals).signals[URINARY_SODIUM_EXCRETION]

    raised = dict(signals)
    raised[NATRIURETIC_PEPTIDE] = 3.0 * signals[NATRIURETIC_PEPTIDE]
    with_more = organ._compute(0.0, {}, state, raised).signals[URINARY_SODIUM_EXCRETION]

    assert with_more > baseline


# --- water ------------------------------------------------------------------


def _diuresis_signals() -> dict[str, float]:
    return {
        GLOMERULAR_FILTRATION_RATE: STATE["Glomerular_filtration__GFR"],
        ADH_CONCENTRATION: STATE["Hormonal_system__C_adh"],
        regulated.PROXIMAL_SODIUM_REABSORPTION_FRACTION: STATE[
            "Sodium__eta_pt_sodreab"
        ],
    }


def test_regulated_diuresis_agrees_with_the_pinned_one() -> None:
    regulated_organ = _started(
        regulated.RegulatedDiuresis(), regulated.REGULATED_DIURESIS_PARAMETERS
    )
    pinned = _started(Diuresis(), DIURESIS_PARAMETERS)

    here = regulated_organ._compute(
        0.0, {}, regulated_organ.initial_state(), _diuresis_signals()
    )
    there = pinned._compute(
        0.0,
        {},
        pinned.initial_state(),
        {GLOMERULAR_FILTRATION_RATE: STATE["Glomerular_filtration__GFR"]},
    )
    assert here.signals[URINE_FLOW] == pytest.approx(
        there.signals[URINE_FLOW], rel=1e-9
    )


def test_antidiuretic_hormone_is_antidiuretic() -> None:
    organ = _started(
        regulated.RegulatedDiuresis(), regulated.REGULATED_DIURESIS_PARAMETERS
    )
    state = organ.initial_state()
    signals = _diuresis_signals()
    baseline = organ._compute(0.0, {}, state, signals).signals[URINE_FLOW]

    raised = dict(signals)
    raised[ADH_CONCENTRATION] = 5.0
    with_more = organ._compute(0.0, {}, state, raised).signals[URINE_FLOW]

    assert with_more < baseline


# --- osmolality -------------------------------------------------------------


def test_regulated_hormonal_system_reproduces_the_frozen_hormone() -> None:
    organ = _started(
        regulated.RegulatedHormonalSystem(), regulated.REGULATED_HORMONAL_PARAMETERS
    )
    computed = organ._compute(
        0.0,
        {},
        organ.initial_state(),
        {
            PLASMA_SODIUM_CONCENTRATION: STATE["Sodium__C_sod"],
            regulated.RIGHT_ATRIAL_PRESSURE_FOR_PEPTIDE: STATE["Nervous_system__P_ra"],
        },
    )
    assert computed.signals[ADH_CONCENTRATION] == pytest.approx(
        STATE["Hormonal_system__C_adh"], rel=1e-9
    )


def test_sodium_drives_the_antidiuretic_hormone() -> None:
    organ = _started(
        regulated.RegulatedHormonalSystem(), regulated.REGULATED_HORMONAL_PARAMETERS
    )
    state = organ.initial_state()

    def adh(sodium: float) -> float:
        return organ._compute(
            0.0,
            {},
            state,
            {
                PLASMA_SODIUM_CONCENTRATION: sodium,
                regulated.RIGHT_ATRIAL_PRESSURE_FOR_PEPTIDE: STATE[
                    "Nervous_system__P_ra"
                ],
            },
        ).signals[ADH_CONCENTRATION]

    assert adh(150.0) > adh(140.0)


def test_the_hormone_cannot_go_negative() -> None:
    # `max(0, ...)` in the restored equation. A negative concentration would
    # make the piecewise reabsorption curve meaningless.
    organ = _started(
        regulated.RegulatedHormonalSystem(), regulated.REGULATED_HORMONAL_PARAMETERS
    )
    computed = organ._compute(
        0.0,
        {},
        organ.initial_state(),
        {
            PLASMA_SODIUM_CONCENTRATION: 100.0,
            regulated.RIGHT_ATRIAL_PRESSURE_FOR_PEPTIDE: STATE["Nervous_system__P_ra"],
        },
    )
    assert computed.signals[ADH_CONCENTRATION] == 0.0


# --- the assembled loop -----------------------------------------------------


def test_the_regulated_system_builds_and_declares_a_closed_loop() -> None:
    system = regulated.build_regulated_nephron()
    names = {organ.name for organ in system}
    assert {
        "regulated_aldosterone",
        "regulated_glomerular_filtration",
        "regulated_tubular_sodium",
        "regulated_diuresis",
        "regulated_hormonal_system",
    } <= names

    provided = {signal for organ in system for signal in organ.provided_signals()}
    required = {signal for organ in system for signal in organ.required_signals()}
    # Aldosterone reaches the tubule, and the hormone reaches the duct. In the
    # pinned partition neither edge exists.
    assert ALDOSTERONE_CONCENTRATION in provided & required
    assert ADH_CONCENTRATION in provided & required


# --- the proximal tubule, inside the glomerular module ----------------------


def _glomerulus_signals() -> dict[str, float]:
    return {
        MEAN_ARTERIAL_PRESSURE: STATE["Left_ventricle__MAP"],
        BLOOD_VISCOSITY: STATE["Systemic_arteries__Vis"],
        HAEMATOCRIT: STATE["Systemic_arteries__Hct"],
        RENAL_SYMPATHETIC_ACTIVITY: STATE["Nervous_system__RSNA"],
        PLASMA_SODIUM_CONCENTRATION: STATE["Sodium__C_sod"],
    }


def test_the_regulated_glomerulus_replaces_the_pinned_one_signal_for_signal() -> None:
    # It must be a drop-in, or it cannot be swapped into the assembled system.
    regulated_organ = regulated.RegulatedGlomerularFiltration()
    pinned = GlomerularFiltration()
    assert pinned.provided_signals() < regulated_organ.provided_signals()
    assert regulated_organ.provided_signals() - pinned.provided_signals() == frozenset(
        {regulated.PROXIMAL_SODIUM_REABSORPTION_FRACTION}
    )
    assert regulated_organ.required_signals() == pinned.required_signals()
    # Identical, not merely compatible: the pinned glomerulus already reads
    # the AT1 pool for its arteriolar tone, so the regulated proximal tubule
    # asks the engine for nothing new.
    assert regulated_organ.required_pools() == pinned.required_pools()
    assert "at1_bound_angiotensin_ii" in pinned.required_pools()


def test_the_regulated_glomerulus_agrees_with_the_pinned_one_at_the_reference() -> None:
    regulated_organ = _started(
        regulated.RegulatedGlomerularFiltration(),
        regulated.REGULATED_GLOMERULUS_PARAMETERS,
    )
    pinned = _started(GlomerularFiltration(), GLOMERULUS_PARAMETERS)
    inputs = {"at1_bound_angiotensin_ii": STATE["Angiotensin__AT1_ANGII"]}

    here = regulated_organ._compute(
        0.0, inputs, regulated_organ.initial_state(), _glomerulus_signals()
    )
    there = pinned._compute(0.0, inputs, pinned.initial_state(), _glomerulus_signals())

    for signal in pinned.provided_signals():
        assert here.signals[signal] == pytest.approx(there.signals[signal], rel=1e-5), (
            signal
        )
    for name, derivative in there.derivatives.items():
        assert here.derivatives[name] == pytest.approx(derivative, abs=1e-6), name


def test_angiotensin_raises_proximal_reabsorption_and_lowers_the_densa_load() -> None:
    organ = _started(
        regulated.RegulatedGlomerularFiltration(),
        regulated.REGULATED_GLOMERULUS_PARAMETERS,
    )
    state = organ.initial_state()
    signals = _glomerulus_signals()

    low = organ._compute(0.0, {"at1_bound_angiotensin_ii": 5.0}, state, signals)
    high = organ._compute(0.0, {"at1_bound_angiotensin_ii": 60.0}, state, signals)

    assert (
        high.signals[regulated.PROXIMAL_SODIUM_REABSORPTION_FRACTION]
        > low.signals[regulated.PROXIMAL_SODIUM_REABSORPTION_FRACTION]
    )
    assert (
        high.signals[MACULA_DENSA_SODIUM_FLOW] < low.signals[MACULA_DENSA_SODIUM_FLOW]
    )


def test_the_tubuloglomerular_feedback_sees_the_regulated_load() -> None:
    # The pinned module's feedback reads a load built from a constant, so the
    # proximal tubule cannot reach the afferent arteriole. Here it can.
    organ = _started(
        regulated.RegulatedGlomerularFiltration(),
        regulated.REGULATED_GLOMERULUS_PARAMETERS,
    )
    state = organ.initial_state()
    signals = _glomerulus_signals()

    low = organ._compute(0.0, {"at1_bound_angiotensin_ii": 5.0}, state, signals)
    high = organ._compute(0.0, {"at1_bound_angiotensin_ii": 60.0}, state, signals)

    assert low.derivatives["sigma_tgf"] != high.derivatives["sigma_tgf"]
