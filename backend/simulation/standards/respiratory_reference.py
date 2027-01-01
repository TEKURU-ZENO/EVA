"""Running the composed respiratory reference.

The counterpart of `cardiovascular_reference`, which hands an SBML file to
libroadrunner. Nothing can do that here: the reference is eleven CellML
modules, and no simulator reads them as they stand. So this builds the
monolith the way the format intends -- libcellml analyses the composed model
and generates Python from it -- and integrates that with the same SciPy
solver EVA uses everywhere else.

Generating rather than transcribing is what keeps the comparison honest. The
reference implementation comes out of the pinned bytes mechanically, by a
pinned version of libcellml, so EVA's own partition is being checked against
the library's equations and not against EVA's reading of them.

The generated code is executed. That is code produced here from 69
checksum-verified files by a pinned library, not code fetched and run: the
checksum gate in `cellml_reference.verify_module_checksums` runs before the
composition, and nothing else is read from the network.
"""

from __future__ import annotations

import csv
from functools import lru_cache
from types import ModuleType
from typing import Any

import libcellml
import numpy as np
from scipy.integrate import solve_ivp

from backend.simulation.standards.cellml_composition import (
    compose_pulmonary_rig,
    compose_respiratory_loop,
)
from backend.simulation.standards.cellml_reference import (
    RESPIRATORY_ROOT,
    verify_module_checksums,
)
from backend.simulation.standards.sbml_reference import ReferenceDrift

__all__ = [
    "COMPOSITIONS",
    "PASCAL_PER_MMHG",
    "generate_reference_code",
    "normal_blood_gas_targets",
    "reference_variable_names",
    "simulate_respiratory_reference",
]

#: Exact by definition of the conventional millimetre of mercury.
PASCAL_PER_MMHG = 133.322

_VALIDATION_CSV = (
    RESPIRATORY_ROOT
    / "respiratory"
    / "pulmonary_GE"
    / "Albanese2016_v01"
    / "parameterisations"
    / "pulmonary_GE_normal_blood_gases"
    / "pulmonary_GE_normal_blood_gases.csv"
)


#: The compositions this module can run, by name.
COMPOSITIONS = {
    "loop": compose_respiratory_loop,
    "rig": compose_pulmonary_rig,
}


@lru_cache(maxsize=len(COMPOSITIONS))
def generate_reference_code(composition: str = "loop") -> str:
    """Generate Python for the composed loop, checksum-gated.

    Cached because composing, analysing and generating takes about a second
    and the result is a pure function of the pinned bytes.
    """
    verify_module_checksums()

    model = COMPOSITIONS[composition]()
    analyser = libcellml.Analyser()
    analyser.analyseModel(model)

    errors = [analyser.error(i).description() for i in range(analyser.errorCount())]
    if errors:
        raise ReferenceDrift(f"the composed reference does not analyse: {errors[:4]}")

    analysed = analyser.analyserModel()
    if analysed.type() != libcellml.AnalyserModel.Type.ODE:
        raise ReferenceDrift(
            f"the composed reference is {analysed.typeAsString(analysed.type())}, "
            f"not an ODE system; it cannot be integrated"
        )

    profile = libcellml.GeneratorProfile(libcellml.GeneratorProfile.Profile.PYTHON)
    return libcellml.Generator().implementationCode(analysed, profile)


@lru_cache(maxsize=len(COMPOSITIONS))
def _reference_module(composition: str = "loop") -> ModuleType:
    """The generated reference as an importable module."""
    module = ModuleType(f"eva_respiratory_reference_{composition}")
    exec(generate_reference_code(composition), module.__dict__)
    return module


def _qualified(info: dict[str, Any]) -> str:
    """`component.name`, because names repeat across modules.

    Two modules both call a capillary content `C_O2_p`, so a bare name would
    silently collide and a comparison would read the wrong series.
    """
    return f"{info['component']}.{info['name']}"


def reference_variable_names(composition: str = "loop") -> tuple[str, ...]:
    """Every variable the reference reports, component-qualified."""
    generated = _reference_module(composition)
    return tuple(
        _qualified(info)
        for group in (
            generated.STATE_INFO,
            generated.CONSTANT_INFO,
            generated.COMPUTED_CONSTANT_INFO,
            generated.ALGEBRAIC_VARIABLE_INFO,
        )
        for info in group
    )


def simulate_respiratory_reference(
    *,
    t_end: float,
    samples: int,
    composition: str = "loop",
    relative_tolerance: float = 1e-8,
    absolute_tolerance: float = 1e-10,
) -> dict[str, np.ndarray]:
    """Integrate the composed reference, returning every variable by name.

    Tolerances default tighter than a solver's own default for the same
    reason the cardiovascular reference does: a reproduction claim has to
    rest on a converged trajectory, not on the solver's convenience.
    """
    generated = _reference_module(composition)

    states = generated.create_states_array()
    rates = generated.create_states_array()
    constants = generated.create_constants_array()
    computed = generated.create_computed_constants_array()
    algebraic = generated.create_algebraic_variables_array()

    generated.initialise_arrays(states, rates, constants, computed, algebraic)
    generated.compute_computed_constants(
        0.0, states, rates, constants, computed, algebraic
    )
    initial = np.array(states, dtype=float, copy=True)

    def derivative(t: float, y: np.ndarray) -> np.ndarray:
        current = list(y)
        generated.compute_rates(t, current, rates, constants, computed, algebraic)
        return np.array(rates, dtype=float)

    when = np.linspace(0.0, t_end, samples)
    solution = solve_ivp(
        derivative,
        (0.0, t_end),
        initial,
        method="LSODA",
        t_eval=when,
        rtol=relative_tolerance,
        atol=absolute_tolerance,
        dense_output=False,
    )

    if not solution.success:
        raise ReferenceDrift(
            f"the reference did not integrate to {t_end} s: {solution.message}"
        )

    trace: dict[str, np.ndarray] = {"time": solution.t}

    for index, info in enumerate(generated.STATE_INFO):
        trace[_qualified(info)] = solution.y[index]

    # Constants are reported too, broadcast to the sample grid. They are part
    # of what the reference says about itself -- a flow split or a
    # compartment volume is as much a claim as a trajectory -- and a
    # comparison that had to restate them in the test could drift from them.
    for values, infos in (
        (constants, generated.CONSTANT_INFO),
        (computed, generated.COMPUTED_CONSTANT_INFO),
    ):
        for index, info in enumerate(infos):
            trace[_qualified(info)] = np.full(solution.t.size, float(values[index]))

    # The algebraic variables are not integrated, so they are recomputed at
    # each reported sample rather than carried out of the solver.
    algebraic_history = np.empty(
        (len(generated.ALGEBRAIC_VARIABLE_INFO), solution.t.size), dtype=float
    )
    # The rates too. A partition that matches the reference's trajectory has
    # only been checked where the solver happened to put its samples; one
    # that matches its derivatives at a given state has been checked on the
    # equations themselves, which is the claim a partition actually makes.
    rate_history = np.empty((len(generated.STATE_INFO), solution.t.size), dtype=float)
    for column, moment in enumerate(solution.t):
        current = list(solution.y[:, column])
        generated.compute_variables(
            moment, current, rates, constants, computed, algebraic
        )
        algebraic_history[:, column] = algebraic
        generated.compute_rates(moment, current, rates, constants, computed, algebraic)
        rate_history[:, column] = rates

    for index, info in enumerate(generated.ALGEBRAIC_VARIABLE_INFO):
        trace[_qualified(info)] = algebraic_history[index]

    for index, info in enumerate(generated.STATE_INFO):
        trace[f"d({_qualified(info)})/dt"] = rate_history[index]

    return trace


def normal_blood_gas_targets() -> dict[str, np.ndarray]:
    """The library's pinned arterial targets, read from its own CSV."""
    with _VALIDATION_CSV.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))

    return {
        key: np.array([float(row[key]) for row in rows], dtype=float)
        for key in ("t", "P_O2_mmHg", "P_CO2_mmHg", "P_O2_Pa", "P_CO2_Pa")
    }
