"""Comparing scenarios on a common protocol.

The three scenarios share one protocol: a fasting period, then a meal. The
fasting period exists because "fasting glucose" is otherwise not a measurable
quantity -- with the meal at time zero, a drug given at time zero has not yet
acted, and the treated and untreated arms would report identical fasting values
by construction. See ledger Ruling 55.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
from pydantic import BaseModel, ConfigDict

from backend.disease.metabolic.t2d import T2D_PARAMETERS
from backend.experiments.config import BASELINE_CONFIG, ScenarioConfig
from backend.experiments.record import RunRecord, load_trajectory
from backend.organs.gastrointestinal.gut import Meal
from backend.pharmacology.intervention import Intervention

__all__ = [
    "COMPARISON_PROTOCOL",
    "ComparisonReport",
    "ScenarioMetrics",
    "build_comparison_scenarios",
    "compare_scenarios",
]

#: The shared protocol. Dosing begins at zero, the meal arrives after ten
#: hours of fasting, and the run continues long enough to see the excursion
#: resolve.
COMPARISON_PROTOCOL = {
    "meal_start_min": 600.0,
    "meal_duration_min": 1.0,
    "t_end_min": 1200.0,
    "dose_interval_min": 480.0,
    "dose_mg": 500.0,
}


class ScenarioMetrics(BaseModel):
    """What one scenario did."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    scenario: str
    fasting_glucose_mg_dl: float
    peak_glucose_mg_dl: float
    time_to_peak_min: float
    auc_above_fasting_mg_dl_min: float
    unvalidated_components: list[str]


class ComparisonReport(BaseModel):
    """Several scenarios side by side, with everything they rest on."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    rows: list[ScenarioMetrics]
    unvalidated_components: list[str]

    @property
    def rests_on_unvalidated_components(self) -> bool:
        """True when any scenario in this report needs a caveat."""
        return bool(self.unvalidated_components)


def build_comparison_scenarios() -> dict[str, ScenarioConfig]:
    """The three arms: healthy, untreated disease, treated disease."""
    protocol = COMPARISON_PROTOCOL
    meal = Meal(
        dose_mg=BASELINE_CONFIG.meal.dose_mg,
        start_min=protocol["meal_start_min"],
        duration_min=protocol["meal_duration_min"],
    )
    doses = [
        float(time)
        for time in np.arange(
            0.0, protocol["t_end_min"], protocol["dose_interval_min"]
        )
    ]

    common = {"meal": meal, "t_end_min": protocol["t_end_min"]}
    return {
        "baseline": BASELINE_CONFIG.model_copy(
            update={"name": "baseline", **common}
        ),
        "disease": BASELINE_CONFIG.model_copy(
            update={"name": "disease", "parameters": T2D_PARAMETERS, **common}
        ),
        "treated": BASELINE_CONFIG.model_copy(
            update={
                "name": "treated",
                "parameters": T2D_PARAMETERS,
                "interventions": [
                    Intervention(
                        drug="metformin",
                        dose_mg=protocol["dose_mg"],
                        times_min=doses,
                        target="egp",
                    )
                ],
                **common,
            }
        ),
    }


def _metrics(record: RunRecord) -> ScenarioMetrics:
    trajectory = load_trajectory(record.trajectory_path)
    volume = record.config.parameters.require("V_G")
    glucose = trajectory["plasma_glucose"] / volume
    time = trajectory.time

    meal_start = record.config.meal.start_min
    before_meal = time <= meal_start
    if not before_meal.any():
        raise ValueError(
            f"run {record.run_id!r} has no sample before its meal at "
            f"{meal_start} min, so it has no fasting glucose to report"
        )

    fasting = float(glucose[before_meal][-1])
    after = time >= meal_start
    excursion = glucose[after]
    peak_index = int(np.argmax(excursion))

    return ScenarioMetrics(
        scenario=record.config.name,
        fasting_glucose_mg_dl=fasting,
        peak_glucose_mg_dl=float(excursion[peak_index]),
        time_to_peak_min=float(time[after][peak_index] - meal_start),
        auc_above_fasting_mg_dl_min=float(
            np.trapezoid(np.maximum(excursion - fasting, 0.0), time[after])
        ),
        unvalidated_components=list(record.unvalidated_components),
    )


def compare_scenarios(records: Sequence[RunRecord]) -> ComparisonReport:
    """Build a report over several completed runs."""
    if not records:
        raise ValueError("a comparison of no scenarios compares nothing")

    rows = [_metrics(record) for record in records]
    return ComparisonReport(
        rows=rows,
        unvalidated_components=sorted(
            {component for row in rows for component in row.unvalidated_components}
        ),
    )
