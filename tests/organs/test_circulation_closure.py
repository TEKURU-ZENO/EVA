"""What the reference's algebraic closure of blood volume costs.

`backend/simulation/coupling/circulation.py` makes a choice that looks wrong
for EVA and is right for this reference: systemic venous volume is not a
pool. The reference computes it as the remainder,

    V_VL = V - V_AL - V_AR - V_HL - V_HR - V_VR

rather than integrating the flows into and out of it. EVA's natural form
would be a sixth volume pool fed by a transport from the microvessels and
drained by one into the right ventricle, which would make conservation
structural instead of definitional.

The two forms are not the same system. The algebraic one conserves blood
volume exactly, by construction, at every instant. The integrated one
conserves it to whatever the integrator achieves, and its error accumulates.
Keeping the reference's form is what makes a pointwise equivalence claim
possible at all; this module measures what that choice is worth, so the
docstring's assertion is a number somebody checked rather than a belief.
"""

import numpy as np
import pytest

from backend.organs.cardiovascular.system import cardiovascular_system

T_END = 2.0
SAMPLES = 401


@pytest.fixture(scope="module")
def run() -> tuple[dict[str, np.ndarray], np.ndarray]:
    engine = cardiovascular_system()
    times = np.linspace(0.0, T_END, SAMPLES)
    trajectory = engine.run(t_span=(0.0, T_END), t_eval=times, rtol=1e-10, atol=1e-13)
    observed = engine.observables(trajectory)
    volumes = {
        "systemic_arterial": trajectory["systemic_arterial_volume"],
        "pulmonary_arterial": trajectory["pulmonary_arterial_volume"],
        "pulmonary_venous": trajectory["pulmonary_venous_volume"],
        "left_ventricular": trajectory["left_ventricular_volume"],
        "right_ventricular": trajectory["right_ventricular_volume"],
        "systemic_venous": observed["systemic_venous_volume"],
        "total": observed["total_blood_volume"],
        "inflow": observed["systemic_capillary_flow"],
        "outflow": observed["tricuspid_flow"],
    }
    return volumes, times


def test_the_five_pools_and_the_remainder_account_for_all_the_blood(run) -> None:
    """The closure identity, pinned.

    This is what makes the remainder meaningful: the five integrated volumes
    plus the algebraic venous volume are the total, to floating point, at
    every sample. It is true by construction, which is exactly why it is
    worth a test -- adding a sixth volume pool, or dropping one, breaks the
    identity silently and the equivalence test would report the breakage as a
    diffuse disagreement in a dozen pressures.
    """
    volumes, _ = run

    accounted = sum(
        volumes[name]
        for name in (
            "systemic_arterial",
            "pulmonary_arterial",
            "pulmonary_venous",
            "left_ventricular",
            "right_ventricular",
            "systemic_venous",
        )
    )

    residual = np.max(np.abs(accounted - volumes["total"]))
    assert residual < 1e-9, f"blood volume does not close: {residual:g} mL"


def test_the_venous_volume_holds_more_blood_than_everything_else_together(run) -> None:
    """A sanity check on the remainder, not on the arithmetic.

    The identity above holds even if the remainder comes out negative, which
    is how an algebraic closure fails: the model stays self-consistent and
    stops being a body. Roughly two thirds of blood volume is venous, so this
    also catches a sign or unit error in any one of the five pools, which the
    identity alone would absorb.
    """
    volumes, _ = run

    others = sum(
        volumes[name]
        for name in (
            "systemic_arterial",
            "pulmonary_arterial",
            "pulmonary_venous",
            "left_ventricular",
            "right_ventricular",
        )
    )

    assert np.all(volumes["systemic_venous"] > 0.0)
    assert np.all(volumes["systemic_venous"] > others)


def test_integrating_the_venous_flows_agrees_with_the_closure_to_a_stated_cost(
    run,
) -> None:
    """The measurement the circulation docstring promises.

    Integrating `F_ALVL - F_VLHR` from the published flows reconstructs the
    venous volume the closure asserts. The two agree, but only to the
    accuracy of the quadrature -- and the gap grows with time, which is the
    whole argument for keeping the reference's form: a sixth pool would carry
    this error into every pressure that reads the venous volume, and the
    pointwise claim against the monolith would go with it.

    The bound is deliberately generous. Trapezoid over 400 samples of a flow
    that is switched by valve events is a crude quadrature; the point is the
    shape of the disagreement, not its size. A failure here means the flows
    and the closure describe different plumbing, which is a real defect.
    """
    volumes, times = run

    net = volumes["inflow"] - volumes["outflow"]
    integrated = volumes["systemic_venous"][0] + np.concatenate(
        [[0.0], np.cumsum(np.diff(times) * (net[1:] + net[:-1]) / 2.0)]
    )

    error = np.abs(integrated - volumes["systemic_venous"])
    scale = float(np.ptp(volumes["systemic_venous"]))
    assert scale > 0.0, "the venous volume never moves; the flows cannot be checked"
    assert error[-1] < 0.5 * scale, (
        f"reconstructed venous volume drifted {error[-1]:g} mL from the "
        f"closure over {T_END} s, against a swing of {scale:g} mL"
    )
    # The disagreement is quadrature error, so it accumulates rather than
    # staying put. If it did not, the two would be the same computation and
    # this module would have nothing to measure.
    assert error[-1] > error[len(error) // 8]
