"""Glucose mass balance across the assembled system.

Not a closed-system invariant: glucose genuinely leaves, through utilization
and urine. The balance checks that what the organs *say* they did accounts for
what actually happened to the pools. Reading the fluxes back out of the engine
would make it a tautology -- a dropped flux would be missing from both sides.
"""

import numpy as np
import pytest

from backend.experiments.config import BASELINE_CONFIG, build_baseline
from backend.validation.balance import glucose_balance_residual
from backend.validation.conservation import quantity_balance_residual

#: Sampling for the balance: the residual integrates reported rates by
#: trapezoid, so it needs a finer grid than the equivalence comparison.
SAMPLES = 4201


def _run(engine):
    return engine.run(
        t_span=(0.0, BASELINE_CONFIG.t_end_min),
        t_eval=np.linspace(0.0, BASELINE_CONFIG.t_end_min, SAMPLES),
        rtol=1e-10,
        atol=1e-12,
    )


def test_glucose_balance_closes():
    """Stored mass change equals reported production minus reported disposal."""
    engine = build_baseline(BASELINE_CONFIG)
    trajectory = _run(engine)

    residual, throughput = glucose_balance_residual(trajectory, engine)

    relative = float(np.max(np.abs(residual))) / throughput
    assert relative < 1e-6, (
        f"glucose balance leaves {relative:.3e} of total throughput unaccounted"
    )


def test_balance_detects_a_lost_flux():
    """Proof the check can fail: an organ that reports more than it delivers.

    Without this, a passing balance would say nothing -- a residual computed
    from the same fluxes the solver used is zero whether or not a flux was
    dropped.
    """
    engine = build_baseline(BASELINE_CONFIG)
    kidney = engine._modules["kidney"]

    class SilentlyLosingLiver:
        """Reports its production honestly, delivers only half of it."""

        def __init__(self, real):
            self._real = real

        def __getattr__(self, name):
            return getattr(self._real, name)

        def step(self, t, inputs, state, signals=None):
            result = self._real.step(t, inputs, state, signals)
            from backend.simulation.core.contracts import OrganDerivatives

            return OrganDerivatives(
                derivatives=result.derivatives,
                fluxes={
                    **result.fluxes,
                    "plasma_glucose": result.fluxes["plasma_glucose"] * 0.5,
                },
                signals=result.signals,
            )

    engine._modules["liver"] = SilentlyLosingLiver(engine._modules["liver"])
    assert kidney is engine._modules["kidney"], "sanity: other modules untouched"

    # The whole point of this liver is that it loses glucose, which starves
    # the insulin system until the hepatic pool goes negative. The
    # non-negativity guard catches that first and correctly -- but stopping
    # the run here would leave the balance checker unproven, which is what
    # this test exists to establish. See ledger Ruling 59.
    trajectory = engine.run(
        t_span=(0.0, BASELINE_CONFIG.t_end_min),
        t_eval=np.linspace(0.0, BASELINE_CONFIG.t_end_min, SAMPLES),
        rtol=1e-10,
        atol=1e-12,
        non_negative=[],
    )
    residual, throughput = glucose_balance_residual(trajectory, engine)

    relative = float(np.max(np.abs(residual))) / throughput
    assert relative > 1e-3, (
        f"a liver delivering half what it reports went undetected "
        f"(residual {relative:.3e})"
    )


def test_balance_residual_starts_at_zero():
    engine = build_baseline(BASELINE_CONFIG)
    residual, _ = glucose_balance_residual(_run(engine), engine)

    assert residual[0] == pytest.approx(0.0, abs=1e-12)


def test_the_declared_glucose_book_matches_the_hand_written_one():
    """Contract V2's generic validator must reach the same number.

    `glucose_balance_residual` knows glucose: which pools store it, and which
    output key of which organ means production or disposal. The V2 path knows
    none of that and reads it from the modules' own declarations. If the two
    disagree, a declaration is wrong -- and the hand-written one is the
    version the reproduction claim was checked with, so it is the reference.
    """
    engine = build_baseline(BASELINE_CONFIG)
    trajectory = _run(engine)

    hand_written, hand_throughput = glucose_balance_residual(trajectory, engine)
    declared, declared_throughput = quantity_balance_residual(
        trajectory, engine, "glucose"
    )

    assert declared_throughput == pytest.approx(hand_throughput, rel=1e-12)
    np.testing.assert_allclose(declared, hand_written, rtol=1e-12, atol=1e-12)


def test_the_baseline_declares_the_pools_that_store_glucose():
    """A book with no pools would close trivially and mean nothing."""
    engine = build_baseline(BASELINE_CONFIG)

    book = engine.conserved_quantities()["glucose"]

    assert book.pools == frozenset({"plasma_glucose", "tissue_glucose"})
    assert book.produces  # the gut and the liver
    assert book.disposes  # the kidney and the periphery
