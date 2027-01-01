"""The reference model's own function definitions, transcribed once.

`MODEL2202160001` declares twenty-two SBML `functionDefinition` elements, but
only ten distinct bodies: the `comp` flattening suffixes a copy per importing
submodel, so `sigm` and `sigm_1` are the same function and `mass_elasticity`
through `mass_elasticity_5` are six copies of one. They are transcribed here
once, by body, and every module calls these.

That is deliberate. A function duplicated across six organ modules is six
places for the same equation to drift, which is the failure the organ
decomposition exists to prevent -- so the duplication the published encoding
needed in order to be composable is undone here rather than carried forward.
The mapping from each SBML name to the function below is in
`research/literature/cardiovascular_equation_traceability.csv`, generated
from the file by `scripts/build_traceability.py`.

**Provenance.** Transcribed from the committed
`models/published/cardiovascular/MODEL2202160001_flat.xml`, SHA-256 pinned in
that directory's `manifest.json`. Model: Kutumova, Kiselev, Sharipov,
Lifshits & Kolpakov (2021), Front. Physiol. 12:746300,
doi:10.3389/fphys.2021.746300. The reference is NON_CURATED in BioModels; see
the manifest's `curation_status` before citing any result from it.
"""

from __future__ import annotations

import math

__all__ = [
    "atrium_pulse",
    "bounded_min",
    "mass_conductivity",
    "mass_elasticity",
    "mass_volume",
    "positive_gate",
    "r_minus",
    "r_plus",
    "sigm",
    "valve",
]

#: The body mass the allometric scalings are normalised to, in kg. It is
#: written as a bare 70 in `mass_volume`'s SBML body; named here so the two
#: places a reader has to connect carry the same word.
REFERENCE_MASS_KG = 70.0


def sigm(x: float) -> float:
    """Logistic sigmoid. SBML: `sigm`, `sigm_1`.

    Used for the Frank-Starling stroke-volume curve in both ventricles and
    for the contractility window in `K_L` / `K_R`.
    """
    return 1.0 / (1.0 + math.exp(-x))


def r_plus(a: float, b: float, x: float, x0: float) -> float:
    """Rising receptor response. SBML: `r_plus`.

    Zero at `x == x0`, approaching 1 as `x` grows. `b` sets how sharply it
    saturates; `a` the slope at the foot.
    """
    decay = math.exp(-a * (x - x0))
    return (1.0 - decay) / (1.0 + b * decay)


def r_minus(a: float, b: float, x: float, x0: float) -> float:
    """Falling receptor response. SBML: `r_minus`.

    `1 - r_plus(a, b, x, x0)` as written in the encoding, and transcribed in
    that form rather than as the subtraction: the published body is the thing
    being reproduced, and `1 - r_plus(...)` in floating point is not bit-wise
    the same expression.
    """
    decay = math.exp(-a * (x - x0))
    return 1.0 - (1.0 - decay) / (1.0 + b * decay)


def bounded_min(x: float, y: float) -> float:
    """SBML: `min`. Kept under another name because `min` is a builtin.

    The encoding defines it as `piecewise(x, x <= y, y)`, which differs from
    Python's `min` for NaN and is transcribed as written.
    """
    return x if x <= y else y


def positive_gate(x: float, y: float) -> float:
    """SBML: `sgn`. Suppresses `y` while `x` is already at or below zero.

    The oxygen debt uses it so the debt cannot be driven negative: with
    `DO_2 <= 0` and the forcing also negative, the derivative is zero rather
    than negative. It is the model's own floor, not a solver guard, which is
    why it lives in the equations and not in `non_negative_state`.
    """
    return 0.0 if (x <= 0.0 and y <= 0.0) else y


def valve(p_in: float, p_out: float, r_factor: float, conductance: float) -> float:
    """Flow through a one-way valve. SBML: `valve`, `valve_1`.

    Forward flow is `conductance * (p_in - p_out)`. Backward flow is that
    times `r_factor`, which is zero for all four cardiac valves in this
    model, so a shut valve passes nothing. The parameter is kept because the
    encoding keeps it: a regurgitant valve is `r_factor > 0` and the
    equation already admits it.
    """
    if p_in >= p_out:
        return conductance * (p_in - p_out)
    return r_factor * conductance * (p_in - p_out)


def atrium_pulse(
    cycle_length: float, systole_length: float, p_arterial: float, cycle_time: float
) -> float:
    """Atrial contraction pressure wave. SBML: `atrium_pulse`, `atrium_pulse_1`.

    Zero for most of the cycle, then a square-root rise over the last fifth
    of diastole, scaled to a tenth of the arterial pressure. `cycle_time`
    runs from 0 at the start of the cycle, so the pulse begins at
    `cycle_length - 0.2 * (cycle_length - systole_length)`.
    """
    onset = cycle_length - 0.2 * (cycle_length - systole_length)
    if cycle_time <= onset:
        return 0.0
    return 0.1 * p_arterial * math.sqrt(abs(cycle_length - cycle_time))


def mass_conductivity(conductance: float, mass_kg: float) -> float:
    """Allometric scaling of a conductance. SBML: `mass_conductivity`(`_1`..`_3`)."""
    return 0.042 * mass_kg**0.75 * conductance


def mass_elasticity(elastance: float, mass_kg: float) -> float:
    """Allometric scaling of an elastance. SBML: `mass_elasticity`(`_1`..`_5`)."""
    return (29.97 / mass_kg**0.75) * elastance


def mass_volume(volume: float, mass_kg: float) -> float:
    """Linear scaling of a volume with body mass. SBML: `mass_volume`, `_1`."""
    return (mass_kg / REFERENCE_MASS_KG) * volume
