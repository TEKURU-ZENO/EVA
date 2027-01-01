"""The growth-hormone axis, partitioned into organs.

Farhy and Veldhuis in five states: growth hormone from the pituitary
somatotrophs, somatostatin from two hypothalamic nuclei that do different
jobs, releasing hormone from the arcuate neurons they gate, and the
compartment the deposit's injected bolus arrives in. Every coupling is a
Hill function, and the deposit's own unit definitions give real units --
growth hormone in ng/mL, the neuropeptides in pg/mL -- unlike the HPA axis,
where there are none.

What the deposit encodes is one secretagogue experiment, not the paper's
spontaneous pulsatility; `endocrine_reference` records why. The benchmark
here is therefore that bolus response, measured on a grid fine enough to
see it.
"""

from __future__ import annotations

import pytest

from backend.organs.endocrine import growth_hormone as gh
from backend.simulation.standards import endocrine_reference as reference
from backend.simulation.standards.sbml_reference import worst_deviation

HOUR = 3600.0


# --- the partition against the reference ------------------------------------


def test_every_derivative_matches_the_reference_at_its_own_initial_state() -> None:
    expected = reference.rates_of_change("growth_hormone")
    measured = gh.initial_derivatives()
    assert set(measured) == set(expected)
    for name, value in expected.items():
        assert measured[name] == pytest.approx(value, rel=1e-12, abs=1e-15), name


def test_the_axis_assembles() -> None:
    assert set(gh.growth_hormone_system().evaluation_order()) == {
        "secretagogue_exposure",
        "somatotrophs",
        "periventricular_nucleus",
        "arcuate_somatostatin_neurons",
        "arcuate_ghrh_neurons",
        "ghrh_bolus",
    }


def test_the_assembled_axis_reproduces_the_bolus_response() -> None:
    # Twelve hours at 0.05 h, which the reference's own tests establish is
    # fine enough to see the peak. A coarser grid would agree with a coarser
    # reference run and prove nothing about the spike.
    trace = reference.simulate("growth_hormone", t_end=12.0, samples=241)
    run = gh.run_growth_hormone_axis(t_end=12.0 * HOUR, samples=241)

    # Measured against each series' own peak: 8.4e-09 (GH), 6.7e-09 (PeV),
    # 1.7e-09 (ArC), 5.1e-09 (GHRH), 1.5e-09 (bolus). Plain relative error
    # would divide a 3e-18 rounding difference by the bolus pool's value at
    # the instant the infusion starts and report 3.5e-06; see
    # `worst_deviation` for why that measure is the wrong one here.
    for name in ("GH", "SRIF_PeV", "SRIF_ArC", "GHRH", "ghr_GHRH"):
        worst = worst_deviation(run[name], trace[name])
        assert worst < 1e-8, f"{name}: worst deviation {worst:.3e}"

    # And it is the response, not a flat line: the peak is there.
    assert run["GH"].max() > 70.0


# --- the bolus --------------------------------------------------------------


@pytest.mark.parametrize(
    ("hours", "infusing"),
    [(0.0, False), (1.9, False), (2.0, True), (2.1, True), (2.2, True), (2.3, False)],
)
def test_the_bolus_runs_for_its_declared_window(hours: float, infusing: bool) -> None:
    organ = gh.GhrhBolus()
    organ.initialize(gh.BOLUS_PARAMETERS, organ.initial_state())
    flux = organ._compute(
        hours * HOUR, {"injected_ghrh": 0.0}, organ.initial_state(), {}
    ).fluxes["injected_ghrh"]
    expected = gh.BOLUS_PARAMETERS.require("C") / HOUR if infusing else 0.0
    assert flux == pytest.approx(expected, rel=1e-12)


def test_the_bolus_declares_both_edges_of_its_window() -> None:
    # A 0.2 h infusion inside a 12 h run: without the edges an adaptive
    # solver steps over it, and the reference's own grid test shows what a
    # missed spike looks like.
    organ = gh.GhrhBolus()
    organ.initialize(gh.BOLUS_PARAMETERS, organ.initial_state())
    assert set(organ.breakpoints()) == {2.0 * HOUR, 2.2 * HOUR}


# --- the mechanisms ---------------------------------------------------------


def test_periventricular_somatostatin_restrains_growth_hormone() -> None:
    organ = gh.Somatotrophs()
    organ.initialize(gh.SOMATOTROPH_PARAMETERS, organ.initial_state())

    def secretion(somatostatin: float) -> float:
        pools = {
            "plasma_growth_hormone": 5.5,
            "periventricular_somatostatin": somatostatin,
            "hypophyseal_portal_ghrh": 0.05,
            "injected_ghrh": 0.0,
        }
        return organ._compute(
            0.0, pools, organ.initial_state(), {gh.SECRETAGOGUE_EXPOSURE: 20.0}
        ).fluxes["plasma_growth_hormone"]

    assert secretion(500.0) < secretion(50.0)


def test_growth_hormone_drives_the_somatostatin_that_restrains_it() -> None:
    # The long negative feedback, and the reason the two nuclei are separate
    # modules: this one answers to growth hormone, the arcuate one does not.
    organ = gh.PeriventricularNucleus()
    organ.initialize(gh.PERIVENTRICULAR_PARAMETERS, organ.initial_state())

    def rate(hormone: float) -> float:
        pools = {
            "plasma_growth_hormone": hormone,
            "periventricular_somatostatin": 226.0,
        }
        return organ._compute(0.0, pools, organ.initial_state(), {}).fluxes[
            "periventricular_somatostatin"
        ]

    assert rate(50.0) > rate(1.0)


def test_releasing_hormone_drives_the_arcuate_somatostatin_that_gates_it() -> None:
    # The short feedback loop inside the hypothalamus.
    organ = gh.ArcuateSomatostatinNeurons()
    organ.initialize(gh.ARCUATE_SOMATOSTATIN_PARAMETERS, organ.initial_state())

    def rate(releasing: float) -> float:
        pools = {
            "hypophyseal_portal_ghrh": releasing,
            "injected_ghrh": 0.0,
            "arcuate_somatostatin": 0.0,
        }
        return organ._compute(0.0, pools, organ.initial_state(), {}).fluxes[
            "arcuate_somatostatin"
        ]

    assert rate(500.0) > rate(5.0)


def test_both_somatostatin_pools_restrain_the_releasing_neurons() -> None:
    # Summed, as the encoding sums them: the arcuate neurons cannot tell
    # which nucleus a molecule came from.
    organ = gh.ArcuateGhrhNeurons()
    organ.initialize(gh.ARCUATE_GHRH_PARAMETERS, organ.initial_state())

    def rate(periventricular: float, arcuate: float) -> float:
        pools = {
            "periventricular_somatostatin": periventricular,
            "arcuate_somatostatin": arcuate,
            "hypophyseal_portal_ghrh": 0.05,
            "injected_ghrh": 0.0,
        }
        return organ._compute(
            0.0, pools, organ.initial_state(), {gh.SECRETAGOGUE_EXPOSURE: 20.0}
        ).fluxes["hypophyseal_portal_ghrh"]

    baseline = rate(100.0, 100.0)
    assert rate(400.0, 100.0) < baseline
    assert rate(100.0, 400.0) < baseline
    assert rate(250.0, 250.0) == pytest.approx(rate(100.0, 400.0), rel=1e-12)


def test_the_secretagogue_is_a_dose_the_axis_reads() -> None:
    # Held as a signal rather than a parameter because it is the experiment's
    # knob: the deposit fixes it at 20, and a scenario that wants a
    # dose-response needs to turn it.
    organ = gh.Somatotrophs()
    organ.initialize(gh.SOMATOTROPH_PARAMETERS, organ.initial_state())

    def secretion(dose: float) -> float:
        pools = {
            "plasma_growth_hormone": 5.5,
            "periventricular_somatostatin": 226.0,
            "hypophyseal_portal_ghrh": 0.05,
            "injected_ghrh": 0.0,
        }
        return organ._compute(
            0.0, pools, organ.initial_state(), {gh.SECRETAGOGUE_EXPOSURE: dose}
        ).fluxes["plasma_growth_hormone"]

    assert secretion(400.0) > secretion(20.0) > secretion(0.0)
    assert gh.SECRETAGOGUE_PARAMETERS.require("GHS") == 20.0


# --- units ------------------------------------------------------------------


def test_the_axis_carries_the_units_the_deposit_declares() -> None:
    # This deposit, unlike the HPA one, states its units. Growth hormone in
    # ng/mL and the neuropeptides in pg/mL, so the pools say so.
    assert gh.POOL_UNITS["plasma_growth_hormone"] == "ng/mL"
    for name in (
        "periventricular_somatostatin",
        "arcuate_somatostatin",
        "hypophyseal_portal_ghrh",
        "injected_ghrh",
    ):
        assert gh.POOL_UNITS[name] == "pg/mL", name
    # And they agree with what the SBML itself declares, read not typed.
    declared = reference.axis("growth_hormone").units["quantities"]
    assert declared["GH"] == "ng_ml"
    assert declared["SRIF_PeV"] == "pg_ml"
