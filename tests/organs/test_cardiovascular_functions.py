"""The function library, checked against the published bodies themselves.

`backend/organs/cardiovascular/functions.py` transcribes ten function bodies
out of the reference's twenty-two `functionDefinition` elements. A test that
restated those bodies in Python would be a copy of the transcription checked
against itself: if a sign were wrong in the module it would be wrong in the
test too, written from the same reading.

So these tests evaluate the SBML abstract syntax trees directly, out of the
committed file, and compare. The expected values are not written down
anywhere -- they come from the reference. A transcription error is then a
test failure, which is the only arrangement under which "transcribed from
the published encoding" is a claim rather than an assurance.

What the AST walk cannot check is the parts that are not in the file:
`REFERENCE_MASS_KG` naming the bare 70, and the deduplication of twenty-two
names onto ten bodies. Those get their own tests below.
"""

from __future__ import annotations

import math
from itertools import pairwise
from typing import Any

import libsbml
import pytest

from backend.organs.cardiovascular import functions
from backend.simulation.standards.cardiovascular_reference import REFERENCE_PATH


@pytest.fixture(scope="module")
def model() -> Any:
    document = libsbml.readSBMLFromFile(str(REFERENCE_PATH))
    assert document.getNumErrors() == 0, document.getError(0).getMessage()
    return document.getModel()


def _evaluate(model: Any, name: str, values: dict[str, float]) -> float:
    """Evaluate one published function body at the given arguments.

    The argument names come from the file, so a test that passed a wrong
    name would raise here rather than silently evaluate a body with a free
    variable.
    """
    definition = model.getFunctionDefinition(name)
    assert definition is not None, f"{name} is not a function in the reference"
    arguments = {
        definition.getArgument(index).getName()
        for index in range(definition.getNumArguments())
    }
    assert arguments == set(values), (
        f"{name} takes {sorted(arguments)}, test supplied {sorted(values)}"
    )

    body = definition.getBody().deepCopy()

    def substitute(node: Any) -> None:
        for child in range(node.getNumChildren()):
            substitute(node.getChild(child))
        name = node.getName() if node.isName() else None
        if name in values:
            # Read the name before retyping: `setType` clears it, so asking
            # again afterwards returns None.
            node.setType(libsbml.AST_REAL)
            node.setValue(float(values[name]))

    substitute(body)
    return float(libsbml.SBMLTransforms.evaluateASTNode(body))


#: `(SBML name, EVA function, argument names in EVA's positional order)`.
#: The third element is what makes an argument-order mistake detectable: the
#: reference names its arguments and EVA takes them positionally, so a
#: transposition of, say, `r_plus`'s `a` and `b` would otherwise go unseen
#: wherever the test happened to pass equal values.
BODIES: tuple[tuple[str, Any, tuple[str, ...]], ...] = (
    ("sigm", functions.sigm, ("x",)),
    ("r_plus", functions.r_plus, ("a", "b", "x", "x0")),
    ("r_minus", functions.r_minus, ("a", "b", "x", "x0")),
    ("min", functions.bounded_min, ("x", "y")),
    ("sgn", functions.positive_gate, ("x", "y")),
    ("valve", functions.valve, ("P_in", "P_out", "R_factor", "YY")),
    ("atrium_pulse", functions.atrium_pulse, ("T", "TS", "P_AL", "t")),
    ("mass_conductivity", functions.mass_conductivity, ("c", "m")),
    ("mass_elasticity", functions.mass_elasticity, ("e", "m")),
    ("mass_volume", functions.mass_volume, ("v", "m")),
)

#: Argument ranges wide enough to straddle every branch these bodies take.
#: Deliberately asymmetric: `r_plus(a, b, x, x0)` with `a == b` would survive
#: a transposition of the two, and a valve with `P_in == P_out` would never
#: reach its backward branch.
RANGES: dict[str, tuple[float, float]] = {
    "x": (-5.0, 5.0),
    "y": (-5.0, 5.0),
    "a": (0.05, 3.0),
    "b": (0.2, 8.0),
    "x0": (-2.0, 2.0),
    "P_in": (-10.0, 130.0),
    "P_out": (-10.0, 130.0),
    "R_factor": (0.0, 0.4),
    "YY": (0.1, 40.0),
    "T": (0.5, 1.4),
    "TS": (0.1, 0.5),
    "P_AL": (40.0, 160.0),
    "t": (0.0, 1.4),
    "c": (0.1, 50.0),
    "e": (0.1, 5.0),
    "m": (35.0, 140.0),
    "v": (10.0, 600.0),
}


def _samples(names: tuple[str, ...], count: int = 60) -> list[dict[str, float]]:
    """A deterministic spread over each argument's range.

    Seeded per function name so a failure is reproducible from the test id
    alone, and so adding a function does not move another's inputs.
    """
    import random

    generator = random.Random("|".join(names))
    return [
        {name: generator.uniform(*RANGES[name]) for name in names} for _ in range(count)
    ]


@pytest.mark.parametrize(
    ("sbml_name", "eva", "argument_order"), BODIES, ids=[b[0] for b in BODIES]
)
def test_the_transcription_agrees_with_the_published_body(
    model, sbml_name, eva, argument_order
) -> None:
    """Evaluated out of the file, not restated in the test."""
    for values in _samples(argument_order):
        expected = _evaluate(model, sbml_name, values)
        actual = eva(*(values[name] for name in argument_order))
        assert actual == pytest.approx(expected, rel=1e-13, abs=1e-13), (
            f"{sbml_name}{tuple(values[n] for n in argument_order)}: "
            f"EVA {actual!r} vs reference {expected!r}"
        )


def test_each_piecewise_body_is_exercised_on_both_branches(model) -> None:
    """The sampling above is only worth anything if it reaches both sides.

    A grid that happened to land on one branch of every `piecewise` would
    pass while leaving half of four functions untested, and nothing in the
    parametrised test above would say so. So the branches are counted.
    """
    taken: dict[str, set[bool]] = {}
    checks = {
        "min": lambda v: v["x"] <= v["y"],
        "sgn": lambda v: v["x"] <= 0.0 and v["y"] <= 0.0,
        "valve": lambda v: v["P_in"] >= v["P_out"],
        "atrium_pulse": lambda v: v["t"] <= v["T"] - 0.2 * (v["T"] - v["TS"]),
    }
    for sbml_name, _eva, argument_order in BODIES:
        if sbml_name not in checks:
            continue
        taken[sbml_name] = {
            checks[sbml_name](values) for values in _samples(argument_order)
        }

    for sbml_name, branches in taken.items():
        assert branches == {True, False}, (
            f"{sbml_name} was only sampled on the {branches.pop()} branch"
        )


def test_twenty_two_published_names_collapse_onto_ten_bodies(model) -> None:
    """The deduplication the module exists to perform, verified.

    The `comp` flattening suffixes a copy of each function per importing
    submodel, so the file declares `mass_elasticity` through
    `mass_elasticity_5`. EVA keeps one. If a suffixed copy ever differed
    from its base -- which flattening should never produce but nothing in the
    file prevents -- calling one function for all six would be wrong, so the
    bodies are compared rather than assumed identical.
    """
    bodies: dict[str, list[str]] = {}
    for index in range(model.getNumFunctionDefinitions()):
        definition = model.getFunctionDefinition(index)
        formula = libsbml.formulaToL3String(definition.getBody())
        arguments = ",".join(
            definition.getArgument(position).getName()
            for position in range(definition.getNumArguments())
        )
        bodies.setdefault(f"({arguments}) {formula}", []).append(definition.getId())

    assert model.getNumFunctionDefinitions() == 22
    assert len(bodies) == 10, (
        f"expected ten distinct bodies, found {len(bodies)}: {dict(bodies)}"
    )
    # Every body EVA transcribes is one of the ten, under its base name.
    transcribed = {sbml_name for sbml_name, _eva, _order in BODIES}
    base_names = {sorted(names, key=len)[0] for names in bodies.values()}
    assert transcribed == base_names, (
        f"transcribed {sorted(transcribed)}, file has {sorted(base_names)}"
    )


def test_the_reference_mass_is_the_constant_the_scaling_body_hard_codes(
    model,
) -> None:
    """`REFERENCE_MASS_KG` names a bare number in the published body.

    `mass_volume` is written `(m / 70) * v`. The 70 is a reference body mass
    and nothing in the file says so, so EVA names it -- and a named constant
    that drifts from the body it stands for is worse than the bare number.
    """
    body = libsbml.formulaToL3String(
        model.getFunctionDefinition("mass_volume").getBody()
    )

    assert str(int(functions.REFERENCE_MASS_KG)) in body
    assert functions.mass_volume(100.0, functions.REFERENCE_MASS_KG) == 100.0


def test_the_allometric_scalings_are_neutral_at_no_particular_mass(model) -> None:
    """A property worth stating: only `mass_volume` has a fixed point at 70.

    The conductance and elastance scalings carry coefficients (0.042, 29.97)
    that do not cancel at 70 kg, so they are not normalised to the reference
    body at all -- they convert units as well as scale. Reading them as
    "multiply by one at 70 kg" is the natural mistake, and it would make a
    plausible-looking wrong fix if a future comparison drifted.
    """
    assert functions.mass_volume(1.0, 70.0) == pytest.approx(1.0)
    assert functions.mass_conductivity(1.0, 70.0) != pytest.approx(1.0, rel=1e-3)
    assert functions.mass_elasticity(1.0, 70.0) != pytest.approx(1.0, rel=1e-3)
    # Both are monotone in mass, in opposite directions: a bigger body has
    # more conductance and softer vessels.
    assert functions.mass_conductivity(1.0, 90.0) > functions.mass_conductivity(
        1.0, 50.0
    )
    assert functions.mass_elasticity(1.0, 90.0) < functions.mass_elasticity(1.0, 50.0)


def test_the_oxygen_debt_gate_floors_the_derivative_rather_than_the_state() -> None:
    """Why `positive_gate` is in the equations and not in `non_negative_state`.

    With the debt at or below zero and the forcing also negative, the
    reference returns zero: the debt cannot be driven further negative. With
    either one positive it returns the forcing untouched, including a
    negative forcing that is repaying a positive debt. A solver-side
    non-negativity guard would clamp the state instead and would clamp that
    repayment too.
    """
    assert functions.positive_gate(0.0, -1.0) == 0.0
    assert functions.positive_gate(-0.5, -1.0) == 0.0
    assert functions.positive_gate(2.0, -1.0) == -1.0
    assert functions.positive_gate(-0.5, 1.0) == 1.0


def test_a_shut_valve_passes_nothing_while_the_model_keeps_the_regurgitation_term(
    model,
) -> None:
    """All four cardiac valves pass `R_factor = 0`, and the term stays anyway.

    Dropping it would simplify the function and lose the only thing that
    makes the valve model extensible to regurgitation, which is a disease
    state EVA will want. Pinned so that a future simplification has to argue
    with a test.
    """
    assert functions.valve(10.0, 20.0, 0.0, 3.0) == 0.0
    assert functions.valve(20.0, 10.0, 0.0, 3.0) == 30.0
    # A leaking valve lets blood back, proportionally and in the right sign.
    assert functions.valve(10.0, 20.0, 0.25, 3.0) == pytest.approx(-7.5)


def test_the_atrial_pulse_is_silent_until_the_last_fifth_of_diastole() -> None:
    """The timing the body encodes, read back as behaviour.

    `onset = T - 0.2 * (T - TS)`: a fifth of the way back from the end of the
    cycle towards the end of systole. Before it the pulse is exactly zero;
    after it the square-root rise is positive and falls to zero as the cycle
    closes.
    """
    cycle, systole, pressure = 0.8, 0.3, 100.0
    onset = cycle - 0.2 * (cycle - systole)

    assert functions.atrium_pulse(cycle, systole, pressure, onset) == 0.0
    assert functions.atrium_pulse(cycle, systole, pressure, onset - 1e-9) == 0.0
    assert functions.atrium_pulse(cycle, systole, pressure, onset + 1e-6) > 0.0
    assert functions.atrium_pulse(cycle, systole, pressure, cycle) == 0.0
    # The rise is a square root of time remaining, so it is steepest at onset.
    early = functions.atrium_pulse(cycle, systole, pressure, onset + 0.01)
    late = functions.atrium_pulse(cycle, systole, pressure, cycle - 0.01)
    assert early > late


def test_the_sigmoid_and_the_receptor_responses_are_bounded_and_monotone() -> None:
    """Properties every caller relies on and no single-point test shows.

    The Frank-Starling curve and the contractility window both assume `sigm`
    stays in (0, 1); `r_plus` and `r_minus` are a complementary pair used as
    fractional gains, so neither may leave [0, 1] over its working range or a
    gain becomes an amplifier.
    """
    xs = [x / 10.0 for x in range(-200, 201)]

    assert all(0.0 < functions.sigm(x) < 1.0 for x in xs)
    assert all(functions.sigm(a) < functions.sigm(b) for a, b in pairwise(xs))
    assert functions.sigm(0.0) == 0.5

    rising = [functions.r_plus(0.5, 2.0, x, 0.0) for x in xs if x >= 0.0]
    assert all(0.0 <= value <= 1.0 for value in rising)
    assert all(a <= b for a, b in pairwise(rising))
    # The pair is complementary by construction, to floating point.
    for x in xs:
        assert functions.r_plus(0.5, 2.0, x, 0.0) + functions.r_minus(
            0.5, 2.0, x, 0.0
        ) == pytest.approx(1.0, abs=1e-15)
    assert functions.r_plus(0.5, 2.0, 1.25, 1.25) == 0.0


def test_r_minus_is_transcribed_as_written_not_as_one_minus_r_plus() -> None:
    """The deliberate redundancy, and the reason for it.

    The encoding writes `r_minus` out in full rather than as a subtraction.
    EVA follows it, because `1 - r_plus(...)` is a different floating-point
    expression and the claim is bit-level reproduction of the published
    bodies. The two agree here to within an ulp, which is the point: the
    difference is real but tiny, and a reader who 'simplifies' the function
    should see this test and know why not.
    """
    import inspect

    source = inspect.getsource(functions.r_minus)

    assert "r_plus(" not in source.split('"""')[-1], (
        "r_minus now delegates to r_plus; the published body writes it out"
    )
    assert math.isclose(
        functions.r_minus(0.5, 2.0, 1.0, 0.0),
        1.0 - functions.r_plus(0.5, 2.0, 1.0, 0.0),
        rel_tol=1e-15,
    )
