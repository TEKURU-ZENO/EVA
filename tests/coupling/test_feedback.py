"""Whether circular physiological feedback already runs.

WP-03's premise is that the engine's topological ordering "will not be
sufficient for every physiological feedback system", and it draws the loop

    cardiac output -> renal perfusion -> fluid balance
                   -> blood volume -> cardiac preload -> cardiac output

as the case that breaks it. This module builds exactly that loop and finds
out. The claim under test is structural, not numerical: a cycle closed through
a shared pool is closed by integration over time, not within one evaluation of
the right-hand side, so there is nothing for a topological sort to reject.

The mini-model is deliberately analytic. With output Q relaxing toward a
preload-proportional target and the kidney filtering in proportion to Q:

    dQ/dt = alpha * (k * V - Q)
    dV/dt = intake - c * Q

whose steady state is Q* = intake / c and V* = Q* / k, so the test can assert
where the loop settles rather than merely that it ran.
"""

import numpy as np
import pytest

from backend.digital_human.state.schema import OrganState, ParameterSet, Pool
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.coupling.blood import BloodCompartment
from backend.simulation.coupling.engine import CouplingEngine

CARDIAC_OUTPUT = "cardiac_output"

# Chosen so the loop's own time constant -- 1 / (FILTRATION * PRELOAD_GAIN),
# here 50 min -- is short against the 1200 min the tests integrate. The first
# draft used a 500 min constant and the assertions failed on a model that was
# behaving correctly and simply had not arrived yet.
ALPHA = 0.5  # 1/min, how fast output tracks preload
PRELOAD_GAIN = 0.2  # (mL/min) per mL of volume
FILTRATION = 0.1  # fraction of output the kidney removes
INTAKE = 2.0  # mL/min


def _params() -> ParameterSet:
    return ParameterSet(
        values={
            "alpha": ALPHA,
            "preload_gain": PRELOAD_GAIN,
            "filtration": FILTRATION,
            "intake": INTAKE,
        },
        units={
            "alpha": "1/min",
            "preload_gain": "1/min",
            "filtration": "dimensionless",
            "intake": "mL/min",
        },
        unsourced=["alpha", "preload_gain", "filtration", "intake"],
    )


class Heart(OrganSimulator):
    """Output relaxes toward a target set by preload. Reads the volume pool."""

    name = "heart"

    def required_pools(self):
        return frozenset({"blood_volume"})

    def contributed_pools(self):
        return frozenset()

    def provided_signals(self):
        return frozenset({CARDIAC_OUTPUT})

    def initial_state(self):
        return OrganState(variables={"output": 0.0}, units={"output": "mL/min"})

    def _compute(self, t, inputs, state, signals):
        output = state.variables["output"]
        target = self.parameters.require("preload_gain") * inputs["blood_volume"]
        return OrganDerivatives(
            derivatives={"output": self.parameters.require("alpha") * (target - output)},
            signals={CARDIAC_OUTPUT: output},
        )

    def get_outputs(self):
        return {}

    def validate(self):
        return None


class Kidney(OrganSimulator):
    """Filters in proportion to perfusion, and so drains the volume pool."""

    name = "kidney"

    def required_pools(self):
        return frozenset()

    def contributed_pools(self):
        return frozenset({"blood_volume"})

    def required_signals(self):
        return frozenset({CARDIAC_OUTPUT})

    def initial_state(self):
        return OrganState(variables={}, units={})

    def _compute(self, t, inputs, state, signals):
        filtered = self.parameters.require("filtration") * signals[CARDIAC_OUTPUT]
        return OrganDerivatives(
            derivatives={},
            fluxes={"blood_volume": self.parameters.require("intake") - filtered},
        )

    def get_outputs(self):
        return {}

    def validate(self):
        return None


def _loop(initial_volume: float = 50.0) -> CouplingEngine:
    blood = BloodCompartment(
        pools={
            "blood_volume": Pool(
                name="blood_volume", value=initial_volume, unit="mL"
            )
        }
    )
    modules: dict[str, OrganSimulator] = {"heart": Heart(), "kidney": Kidney()}
    for module in modules.values():
        module.initialize(_params(), module.initial_state())
    return CouplingEngine(modules=modules, blood=blood)


def test_the_circular_loop_assembles_at_all():
    """The engine must not reject it: the cycle is not in the signal graph.

    The heart reads the volume pool and publishes output; the kidney consumes
    output and writes the volume pool. Volume therefore depends on output and
    output on volume -- a genuine cycle in the physiology -- while the signal
    graph stays acyclic, because a pool imposes no ordering on its readers.
    """
    engine = _loop()

    assert engine.evaluation_order() == ["heart", "kidney"]


def test_the_loop_settles_where_the_algebra_says_it_should():
    engine = _loop()
    t_eval = np.linspace(0.0, 1200.0, 1201)

    traj = engine.run(t_span=(0.0, 1200.0), t_eval=t_eval, rtol=1e-10, atol=1e-12)

    expected_output = INTAKE / FILTRATION
    expected_volume = expected_output / PRELOAD_GAIN
    assert traj["heart.output"][-1] == pytest.approx(expected_output, rel=1e-6)
    assert traj["blood_volume"][-1] == pytest.approx(expected_volume, rel=1e-6)


def test_the_loop_corrects_a_disturbance():
    """Negative feedback, not merely a fixed point it happened to start on."""
    high = _loop(initial_volume=4.0 * (INTAKE / FILTRATION) / PRELOAD_GAIN)
    t_eval = np.linspace(0.0, 1200.0, 1201)

    traj = high.run(t_span=(0.0, 1200.0), t_eval=t_eval, rtol=1e-10, atol=1e-12)

    volume = traj["blood_volume"]
    assert volume[0] > volume[-1], "an overfilled system must shed volume"
    assert volume[-1] == pytest.approx(
        (INTAKE / FILTRATION) / PRELOAD_GAIN, rel=1e-6
    ), "it must settle on the same steady state it was perturbed away from"
