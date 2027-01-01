"""WP-06's acceptance check, at the level of the whole kidney.

The regulated nephron computes from equations what the deposited encoding
gives as constants. Two things have to be true of it at once, and they pull
in opposite directions:

* at the reference's operating point it must land where the pinned system
  lands, or restoring the equations has moved the model rather than filled
  it in;
* away from that point it must respond, or the equations are decoration.

These are characterisation tests: the figures were measured from the
assembled systems, not predicted. They pin the behaviour so a later change
cannot move it unnoticed.
"""

from __future__ import annotations

import pytest

from backend.organs.cardiovascular.system import cardiovascular_system
from backend.organs.renal.regulated_system import regulated_renal_system

#: Renal quantities a clinician would read, and the agreement required
#: between the regulated system and the pinned one at the reference point.
SHARED = {
    "glomerular_filtration_rate": 1e-9,
    "mean_arterial_pressure": 1e-9,
    "aldosterone_concentration": 1e-9,
    "adh_concentration": 1e-9,
    "macula_densa_sodium_flow": 1e-4,
    "urine_flow": 1e-3,
    "urinary_sodium_excretion": 1e-3,
}


def _signals(engine, state=None):  # type: ignore[no-untyped-def]
    """What the modules publish at one state.

    The engine only answers this once a right-hand side exists, because the
    values it returns are the ones the right-hand side computed rather than a
    second evaluation that could disagree with it.
    """
    engine.assemble_rhs()
    return engine.published_signals(
        0.0, engine.initial_vector() if state is None else state
    )


@pytest.fixture(scope="module")
def pinned() -> dict[str, float]:
    return _signals(cardiovascular_system())


@pytest.fixture(scope="module")
def regulated() -> dict[str, float]:
    return _signals(regulated_renal_system())


@pytest.mark.parametrize(("signal", "tolerance"), sorted(SHARED.items()))
def test_the_regulated_kidney_lands_where_the_pinned_one_does(
    signal: str, tolerance: float, pinned: dict[str, float], regulated: dict[str, float]
) -> None:
    assert regulated[signal] == pytest.approx(pinned[signal], rel=tolerance)


def test_the_kidney_is_in_sodium_balance(regulated: dict[str, float]) -> None:
    # Excretion equals intake at the operating point, which is what makes it
    # an operating point. The intake is the reference's `Fi_sodin`.
    assert regulated["urinary_sodium_excretion"] == pytest.approx(0.0565, rel=2e-3)


def test_the_restored_fractions_are_physiological(regulated: dict[str, float]) -> None:
    # The proximal tubule reabsorbs most of the filtered sodium, and a
    # fraction is a fraction. Neither is asserted by the equations: both are
    # consequences of them, and either could come out wrong.
    fraction = regulated["proximal_sodium_reabsorption_fraction"]
    assert 0.6 < fraction < 1.0
    assert regulated["macula_densa_sodium_flow"] > 0.0


def test_the_whole_kidney_sits_in_the_resting_human_range(
    regulated: dict[str, float],
) -> None:
    # A plausibility gate, not a validation against data: these are the
    # ranges a reader would check before believing anything else here.
    litres_per_minute = regulated["glomerular_filtration_rate"]
    assert 0.08 < litres_per_minute < 0.14, "GFR outside 80-140 mL/min"
    assert 0.0005 < regulated["urine_flow"] < 0.004, "urine flow outside 0.7-5.8 L/day"
    assert 50.0 < regulated["aldosterone_concentration"] < 250.0
    assert 0.0 < regulated["adh_concentration"] < 10.0


def test_the_pinned_system_cannot_respond_to_aldosterone_and_this_one_can() -> None:
    # The same perturbation in both systems: more AT1-bound angiotensin II.
    # In the deposited encoding aldosterone is a constant, so the distal
    # tubule cannot hear it; here the whole chain moves.
    def excretion_after(engine, factor: float) -> tuple[float, float]:  # type: ignore[no-untyped-def]
        start = engine.initial_vector().copy()
        index = engine.variable_names().index("at1_bound_angiotensin_ii")
        start[index] *= factor
        published = _signals(engine, start)
        return (
            published["aldosterone_concentration"],
            published["urinary_sodium_excretion"],
        )

    pinned_engine = cardiovascular_system()
    regulated_engine = regulated_renal_system()

    pinned_base = excretion_after(pinned_engine, 1.0)
    pinned_raised = excretion_after(pinned_engine, 3.0)
    assert pinned_raised[0] == pytest.approx(pinned_base[0], rel=1e-12)

    regulated_base = excretion_after(regulated_engine, 1.0)
    regulated_raised = excretion_after(regulated_engine, 3.0)
    # Aldosterone secretion rises with its stimulus, and the kidney holds on
    # to sodium: less is excreted than at baseline.
    assert regulated_raised[1] < regulated_base[1]
