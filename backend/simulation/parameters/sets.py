"""Subject-level parameter sets, assembled from the organ modules.

One simulated subject has one parameter set. The organ modules each declare
the published defaults for the parameters they read, and this module merges
them into `NORMAL_SUBJECT`, checking that any parameter two modules both
declare is declared identically.

That check is what makes the duplication safe. `m_1` is read by the liver and
by the insulin distribution; `V_G` by the pancreas and the glucose
distribution. Each module reads them from the parameter set it is given, so a
scenario that overrides one reaches every module that uses it -- which is why
the modules do not import each other's constants. See ledger Ruling 41.
"""

from __future__ import annotations

from backend.digital_human.state.schema import ParameterSet
from backend.organs.circulatory.distribution import (
    GLUCOSE_DISTRIBUTION_PARAMETERS,
    INSULIN_DISTRIBUTION_PARAMETERS,
)
from backend.organs.endocrine.pancreas import PANCREAS_PARAMETERS
from backend.organs.gastrointestinal.gut import GUT_PARAMETERS
from backend.organs.hepatic.liver import LIVER_PARAMETERS
from backend.organs.periphery.periphery import PERIPHERY_PARAMETERS
from backend.organs.renal.kidney import KIDNEY_PARAMETERS

__all__ = ["NORMAL_SUBJECT", "ParameterConflict", "merge_parameter_sets"]


class ParameterConflict(Exception):
    """Two modules declare the same parameter differently."""


def merge_parameter_sets(*sets: ParameterSet) -> ParameterSet:
    """Combine parameter sets, refusing any disagreement.

    A parameter present in several sets must have the same value and the same
    unit in all of them. Silently preferring one copy is how two modules end up
    simulating two different subjects.
    """
    values: dict[str, float] = {}
    units: dict[str, str] = {}
    unsourced: list[str] = []
    citations: list[str] = []

    for parameter_set in sets:
        for key, value in parameter_set.values.items():
            unit = parameter_set.units[key]
            if key in values:
                if values[key] != value:
                    raise ParameterConflict(
                        f"parameter {key!r} is declared as {values[key]!r} and "
                        f"as {value!r}. Both modules that read it must agree; "
                        f"fix the one that is wrong rather than choosing."
                    )
                if units[key] != unit:
                    raise ParameterConflict(
                        f"parameter {key!r} is declared in {units[key]!r} and "
                        f"in {unit!r}. Same number, different meaning."
                    )
                continue
            values[key] = value
            units[key] = unit

        for key in parameter_set.unsourced:
            if key not in unsourced:
                unsourced.append(key)
        if parameter_set.citation is not None:
            citations.append(parameter_set.citation)

    sourced = [key for key in values if key not in unsourced]
    return ParameterSet(
        values=values,
        units=units,
        unsourced=unsourced,
        citation="; ".join(dict.fromkeys(citations)) if sourced else None,
    )


#: The published normal-subject parameter set: every parameter the five organ
#: modules and the two distribution modules read, with the citation each
#: module carries.
NORMAL_SUBJECT: ParameterSet = merge_parameter_sets(
    GUT_PARAMETERS,
    LIVER_PARAMETERS,
    PANCREAS_PARAMETERS,
    KIDNEY_PARAMETERS,
    PERIPHERY_PARAMETERS,
    GLUCOSE_DISTRIBUTION_PARAMETERS,
    INSULIN_DISTRIBUTION_PARAMETERS,
)
