"""The hypothalamic-pituitary-adrenal axis, partitioned into organs.

Four of Gupta 2007's states become four modules -- hypothalamus, anterior
pituitary, adrenal cortex, and the glucocorticoid receptor that closes the
loop -- with a fifth module carrying the stress schedule the encoding
forces the axis with. The three hormones travel as pools, because a hormone
in blood is a mass in a shared compartment and not a message: that is also
what keeps the feedback loop out of the signal graph, which may not contain
a cycle.

The partition is checked against the reference two ways: its derivatives at
the reference's own initial state, taken from the reference rather than
restated here, and its trajectory over a day.
"""

from __future__ import annotations

import pytest

from backend.organs.endocrine import hpa
from backend.simulation.standards import endocrine_reference as reference
from backend.simulation.standards.sbml_reference import worst_deviation

HOUR = 3600.0


def _engine():  # type: ignore[no-untyped-def]
    return hpa.hpa_system()


# --- the stress schedule ----------------------------------------------------


@pytest.mark.parametrize(
    ("hours", "expected"),
    [
        (0.0, 0.0),  # the window is open, not closed: `time > 0`, strictly
        (0.5, 1.0),
        (1.0, 0.0),
        (2.0, 0.0),
        (4.5, 1.0),
        (8.5, 1.0),
        (12.5, 1.0),
        (16.5, 1.0),
        (17.5, 0.0),
        (23.0, 0.0),
    ],
)
def test_the_stress_schedule_is_the_encodings_own(
    hours: float, expected: float
) -> None:
    organ = hpa.CircadianStressor()
    organ.initialize(hpa.STRESSOR_PARAMETERS, organ.initial_state())
    computed = organ._compute(hours * HOUR, {}, organ.initial_state(), {})
    assert computed.signals[hpa.PSYCHOSOCIAL_STRESS] == expected


def test_the_stressor_declares_every_edge_of_its_schedule() -> None:
    # Ten edges, five one-hour pulses. Without them an adaptive solver steps
    # over a pulse and reports success.
    organ = hpa.CircadianStressor()
    organ.initialize(hpa.STRESSOR_PARAMETERS, organ.initial_state())
    edges = organ.breakpoints()
    assert len(edges) == 10
    assert set(edges) == {h * HOUR for h in (0, 1, 4, 5, 8, 9, 12, 13, 16, 17)}


def test_the_schedule_stops_after_one_day() -> None:
    # Recorded because it is the encoding's behaviour and not physiology: the
    # piecewise has five windows and no period, so a run past hour 17 is an
    # unstressed axis. A multi-day claim may not cite this.
    organ = hpa.CircadianStressor()
    organ.initialize(hpa.STRESSOR_PARAMETERS, organ.initial_state())
    for hours in (28.5, 52.5, 100.0):
        computed = organ._compute(hours * HOUR, {}, organ.initial_state(), {})
        assert computed.signals[hpa.PSYCHOSOCIAL_STRESS] == 0.0


# --- the partition against the reference ------------------------------------


def test_every_derivative_matches_the_reference_at_its_own_initial_state() -> None:
    expected = reference.rates_of_change("hpa")
    measured = hpa.initial_derivatives()
    assert set(measured) == set(expected)
    for name, value in expected.items():
        # Per hour, as the reference states it: the modules work per second
        # and `initial_derivatives` converts back, so the comparison is
        # against the reference's own numbers and not a rescaling of them.
        assert measured[name] == pytest.approx(value, rel=1e-12, abs=1e-15), name


def test_the_axis_assembles() -> None:
    engine = _engine()
    names = set(engine.evaluation_order())
    assert names == {
        "circadian_stressor",
        "hypothalamus",
        "anterior_pituitary",
        "adrenal_cortex",
        "glucocorticoid_receptor",
    }


def test_the_assembled_axis_reproduces_a_day_of_the_reference() -> None:
    # The acceptance check: the partition, integrated by EVA's engine in
    # seconds, against the reference integrated in hours.
    trace = reference.simulate("hpa", t_end=24.0, samples=145)
    run = hpa.run_hpa_axis(t_end=24.0 * HOUR, samples=145)

    assert run["time"].size == trace["time"].size
    # Measured against each series' own peak: 4.1e-08 (c), 3.2e-08 (a),
    # 1.6e-07 (r), 2.4e-08 (o). The bound is an order above the worst of
    # those: two independent integrations of the same system agreeing, not a
    # loose tolerance.
    for name in ("c", "a", "r", "o"):
        worst = worst_deviation(run[name], trace[name])
        assert worst < 1e-6, f"{name}: worst deviation {worst:.3e}"


def test_each_stressor_raises_cortisol_less_than_the_one_before() -> None:
    # The result the receptor is in the model for. Five identical stressors
    # produce five falling cortisol peaks -- habituation -- because each one
    # leaves more receptor behind, and the receptor is what gates the
    # pituitary. A model with cortisol feeding back directly cannot do this.
    run = hpa.run_hpa_axis(t_end=24.0 * HOUR, samples=145)
    cortisol = run["o"]
    peaks = [
        float(cortisol[i])
        for i in range(1, cortisol.size - 1)
        if cortisol[i] > cortisol[i - 1] and cortisol[i] >= cortisol[i + 1]
    ]
    assert len(peaks) == 5, peaks
    assert peaks == sorted(peaks, reverse=True), peaks
    # And the receptor is what rises across the day, thirtyfold.
    assert run["r"][-1] > 10.0 * run["r"][0]


# --- the mechanisms ---------------------------------------------------------


def test_cortisol_inhibits_its_own_releasing_hormone() -> None:
    # The long negative feedback. Same stress, more cortisol, less drive.
    organ = hpa.Hypothalamus()
    organ.initialize(hpa.HYPOTHALAMUS_PARAMETERS, organ.initial_state())
    signals = {hpa.PSYCHOSOCIAL_STRESS: 1.0}

    def secretion(cortisol: float) -> float:
        pools = {
            "plasma_cortisol": cortisol,
            "hypophyseal_portal_crh": hpa.INITIAL_POOLS["hypophyseal_portal_crh"],
        }
        return organ._compute(0.0, pools, organ.initial_state(), signals).fluxes[
            "hypophyseal_portal_crh"
        ]

    assert secretion(0.5) < secretion(0.055)


def test_the_receptor_and_not_the_hormone_gates_the_pituitary() -> None:
    # Gupta's addition, and the reason this model was pinned: cortisol
    # inhibits corticotropin only as the bound complex, so with no receptor
    # there is no inhibition however much cortisol is present.
    organ = hpa.AnteriorPituitary()
    organ.initialize(hpa.PITUITARY_PARAMETERS, organ.initial_state())

    def secretion(cortisol: float, receptor: float) -> float:
        pools = {
            "hypophyseal_portal_crh": 0.6,
            "plasma_cortisol": cortisol,
            "plasma_corticotropin": 0.055,
        }
        return organ._compute(
            0.0,
            pools,
            organ.initial_state(),
            {hpa.GLUCOCORTICOID_RECEPTOR_OCCUPANCY: receptor},
        ).fluxes["plasma_corticotropin"]

    assert secretion(0.5, 0.0) == pytest.approx(secretion(0.055, 0.0), rel=1e-12)
    assert secretion(0.5, 1.0) < secretion(0.5, 0.0)


def test_the_receptor_upregulates_itself() -> None:
    # The Hill term: the bound complex drives receptor synthesis, which is
    # what makes the axis bistable in the paper.
    organ = hpa.GlucocorticoidReceptor()
    organ.initialize(hpa.RECEPTOR_PARAMETERS, organ.initial_state())

    def rate(receptor: float) -> float:
        state = organ.initial_state()
        state.variables["glucocorticoid_receptor"] = receptor
        return organ._compute(0.0, {"plasma_cortisol": 0.5}, state, {}).derivatives[
            "glucocorticoid_receptor"
        ]

    # Below saturation a larger bound complex means faster synthesis, which
    # the linear degradation eventually overtakes -- so compare the synthesis
    # term's effect near the bottom of the curve.
    assert rate(0.02) > rate(0.001)


def test_the_hormones_travel_as_pools_not_signals() -> None:
    # If a hormone were a signal, the loop would be a cycle in the signal
    # graph and the engine would refuse the system. This records the design.
    modules = hpa.hpa_modules()
    published = {s for module in modules.values() for s in module.provided_signals()}
    assert published == {hpa.PSYCHOSOCIAL_STRESS, hpa.GLUCOCORTICOID_RECEPTOR_OCCUPANCY}
    contributed = {p for module in modules.values() for p in module.contributed_pools()}
    assert contributed == set(hpa.INITIAL_POOLS)


def test_the_axis_says_its_quantities_are_dimensionless() -> None:
    # The deposit declares no units for any of the four states, so neither
    # does this. A module claiming pg/mL here would be inventing a scale.
    for module in hpa.hpa_modules().values():
        for unit in module.signal_units().values():
            assert unit == "dimensionless"
