"""Oxygen and carbon dioxide carriage: the Spencer (1979) dissociation curves.

This is what WP-05 means by representing the gases properly rather than
mixing them in one pool. Three quantities are distinct here and related by a
published curve:

- **content**, the volume of gas carried per volume of blood (ml/ml), which
  is what a compartment conserves;
- **partial pressure**, which is what drives diffusion across the alveolar
  membrane;
- **saturation**, the fraction of haemoglobin's capacity in use.

The two gases are coupled in both directions, which is why neither curve can
be written alone: carbon dioxide shifts the oxygen curve (Bohr) and oxygen
shifts the carbon dioxide curve (Haldane). Spencer's form makes that coupling
analytic, so the inversion from contents to pressures is a quadratic rather
than a root-find -- which is what lets a solver take it at every step.

**Provenance.** Transcribed from the generated reference, by name, so the
expressions match what EVA integrates rather than a reading of the paper:

    pulmonary_GE_type.d_1                -> _tension_term (oxygen)
    pulmonary_GE_type.d_2                -> _tension_term (carbon dioxide)
    pulmonary_GE_type.r_1, .s_1          -> partial_pressures
    pulmonary_GE_type.P_O2_p             -> partial_pressures
    pulmonary_GE_type.P_CO2_p            -> partial_pressures
    pulmonary_GE_type.C_O2_p_capped      -> partial_pressures
    pulmonary_GE_type.C_O2_p_extra_ub    -> partial_pressures

The constants are read from the pinned module rather than written here, so
they cannot drift from the reference. Eight of the ten are marked
`sourced: yes` against Albanese's thesis Table 2-6; `saturation_cap` and
`overcap_solubility` are the library's own numerical devices and are marked
`unreferenced_placeholder`.
"""

from __future__ import annotations

import math
from functools import lru_cache
from typing import Any

__all__ = [
    "SPENCER_CONSTANTS",
    "carbon_dioxide_content",
    "oxygen_content",
    "oxygen_saturation",
    "partial_pressures",
    "severinghaus_saturation",
]

#: Names taken from the pinned pulmonary_GE parameterisation.
_WANTED = (
    "k_1",
    "k_2",
    "h_1",
    "h_2",
    "alpha_1",
    "alpha_2",
    "beta_1",
    "beta_2",
    "C_O2_sat",
    "C_CO2_sat",
    "saturation_cap",
    "overcap_solubility",
)


@lru_cache(maxsize=1)
def _constants() -> dict[str, float]:
    from backend.simulation.standards.cellml_reference import module_parameters

    parameters = module_parameters("respiratory", "pulmonary_GE", "Albanese2016_v01")
    shared: dict[str, Any] = dict(parameters.get("global", {}))
    for key, value in parameters.items():
        if key not in {"schema_version", "global"}:
            shared[key] = value

    return {name: float(shared[name]["value"]) for name in _WANTED}


class _Constants(dict):
    """A dict that reads the pinned values on first use."""

    def __missing__(self, key: str) -> float:
        value = _constants()[key]
        self[key] = value
        return value

    def __getitem__(self, key: str) -> float:
        if key not in self:
            return self.__missing__(key)
        return super().__getitem__(key)


#: The ten Spencer constants plus the library's two numerical devices.
SPENCER_CONSTANTS: dict[str, float] = _Constants()


def _tension_term(
    content: float, saturated: float, scale: float, exponent: float
) -> float:
    """Spencer's `d`: the tension a content implies, before the gases couple.

    `max(..., 0)` and the cap on `content` are the library's own guards. The
    ratio diverges as the content approaches saturation, so without the cap a
    compartment that momentarily overshoots would hand the solver an
    infinity.
    """
    cap = saturated * SPENCER_CONSTANTS["saturation_cap"]
    capped = min(cap, content)
    if capped <= 0.0:
        return 0.0
    return max(scale * (capped / (saturated - capped)) ** exponent, 0.0)


def partial_pressures(oxygen: float, carbon_dioxide: float) -> tuple[float, float]:
    """Partial pressures (Pa) from contents (ml/ml), both gases coupled.

    The oxygen pressure solves the quadratic Spencer's coupling produces; the
    carbon dioxide pressure then follows directly from it. Content carried
    above saturation is charged a steep linear pressure
    (`overcap_solubility`) so the curve stays finite and monotone there -- a
    numerical device, not physiology, and marked as such in the reference.
    """
    k = SPENCER_CONSTANTS
    d_1 = _tension_term(oxygen, k["C_O2_sat"], k["k_1"], k["h_1"])
    d_2 = _tension_term(carbon_dioxide, k["C_CO2_sat"], k["k_2"], k["h_2"])

    denominator = k["beta_2"] + k["alpha_2"] * k["beta_1"] * d_2
    r_1 = (
        -0.5
        * (
            1.0
            + k["beta_1"] * d_2
            - k["beta_2"] * d_1
            - k["alpha_1"] * k["alpha_2"] * d_1 * d_2
        )
        / denominator
    )
    s_1 = -1.0 * (d_1 + k["alpha_1"] * d_1 * d_2) / denominator

    excess = max(oxygen - k["C_O2_sat"] * k["saturation_cap"], 0.0)
    p_o2 = r_1 + math.sqrt(max(r_1**2 - s_1, 0.0)) + k["overcap_solubility"] * excess
    p_co2 = d_2 * (1.0 + k["alpha_2"] * p_o2) / (1.0 + k["beta_2"] * p_o2)

    return p_o2, p_co2


def oxygen_saturation(p_o2: float, p_co2: float) -> float:
    """Haemoglobin saturation from the two partial pressures (Pa).

    The forward direction of the same curve. Spencer's `d_1` is the oxygen
    tension corrected for the Bohr shift, and the saturation is the binding
    isotherm in that corrected tension.
    """
    k = SPENCER_CONSTANTS
    if p_o2 <= 0.0:
        return 0.0

    corrected = p_o2 * (1.0 + k["beta_1"] * p_co2) / (1.0 + k["alpha_1"] * p_co2)
    ratio = (corrected / k["k_1"]) ** (1.0 / k["h_1"])
    return ratio / (1.0 + ratio)


def oxygen_content(p_o2: float, p_co2: float) -> float:
    """Oxygen content (ml/ml) from the two partial pressures (Pa)."""
    return oxygen_saturation(p_o2, p_co2) * SPENCER_CONSTANTS["C_O2_sat"]


def carbon_dioxide_content(p_o2: float, p_co2: float) -> float:
    """Carbon dioxide content (ml/ml) from the two partial pressures (Pa)."""
    k = SPENCER_CONSTANTS
    if p_co2 <= 0.0:
        return 0.0

    corrected = p_co2 * (1.0 + k["beta_2"] * p_o2) / (1.0 + k["alpha_2"] * p_o2)
    ratio = (corrected / k["k_2"]) ** (1.0 / k["h_2"])
    return (ratio / (1.0 + ratio)) * k["C_CO2_sat"]


def severinghaus_saturation(p_o2_mmhg: float) -> float:
    """The standard human oxygen dissociation curve, Severinghaus (1979).

    An independent published check on the curve above: a different equation
    fitted to different data, stated accurate to +/-0.0055 saturation at
    37 C, pH 7.40 and PCO2 40 mmHg. Takes mmHg because that is the unit the
    published equation is written in; converting it would hide the constants.

        S = 1 / (23400 / (P^3 + 150 P) + 1)
    """
    if p_o2_mmhg <= 0.0:
        return 0.0
    return 1.0 / (23400.0 / (p_o2_mmhg**3 + 150.0 * p_o2_mmhg) + 1.0)
