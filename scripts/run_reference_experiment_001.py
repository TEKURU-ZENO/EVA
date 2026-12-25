"""EVA Reference Experiment 001 -- multi-organ glucose homeostasis.

Runs the three scenarios end to end, writes a report and plots, and states in
both what the results do and do not support.

    uv run python scripts/run_reference_experiment_001.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from backend.experiments.compare import (  # noqa: E402
    build_comparison_scenarios,
    compare_scenarios,
)
from backend.experiments.record import load_trajectory  # noqa: E402
from backend.experiments.runner import run_experiment  # noqa: E402
from backend.experiments.sensitivity import sweep  # noqa: E402
from backend.registry.entries import REGISTRY  # noqa: E402
from backend.simulation.parameters.sets import NORMAL_SUBJECT  # noqa: E402
from backend.simulation.standards.sbml_reference import load_golden  # noqa: E402
from backend.validation.equivalence import max_relative_deviation  # noqa: E402

OUTPUT_DIR = Path("experiments/outputs")
GOLDEN = Path("tests/fixtures/reference_trajectory.npz")

#: Insulin sensitivity values for the sweep, spanning half to double the
#: published value. Chosen as a range to explore, not as measurements.
SENSITIVITY_VALUES = (0.0235, 0.0353, 0.047, 0.0705, 0.094)


def _equivalence() -> dict[str, float]:
    """Re-establish the headline claim as part of the experiment."""
    from backend.experiments.config import BASELINE_CONFIG, build_baseline

    reference = load_golden(GOLDEN)
    trajectory = build_baseline(BASELINE_CONFIG).run(
        t_span=(0.0, BASELINE_CONFIG.t_end_min),
        t_eval=reference.time,
        rtol=1e-9,
        atol=1e-11,
    )
    return {
        "plasma_glucose": max_relative_deviation(
            trajectory["plasma_glucose"] / NORMAL_SUBJECT.require("V_G"),
            reference.plasma_glucose,
        ),
        "plasma_insulin": max_relative_deviation(
            trajectory["plasma_insulin"] / NORMAL_SUBJECT.require("V_I"),
            reference.plasma_insulin,
        ),
    }


def _plot_scenarios(records, path: Path) -> None:
    figure, axes = plt.subplots(2, 1, figsize=(9, 8), sharex=True)
    for record in records:
        trajectory = load_trajectory(record.trajectory_path)
        parameters = record.config.parameters
        label = record.config.name
        if record.unvalidated_components:
            label += " [unvalidated]"
        axes[0].plot(
            trajectory.time,
            trajectory["plasma_glucose"] / parameters.require("V_G"),
            label=label,
        )
        axes[1].plot(
            trajectory.time,
            trajectory["plasma_insulin"] / parameters.require("V_I"),
            label=label,
        )

    axes[0].set_ylabel("plasma glucose (mg/dL)")
    axes[1].set_ylabel("plasma insulin (pmol/L)")
    axes[1].set_xlabel("time (min)")
    axes[0].set_title(
        "EVA Reference Experiment 001 -- scenarios share one protocol:\n"
        "fasting, then a 78 g meal at 600 min"
    )
    for axis in axes:
        axis.legend()
        axis.grid(alpha=0.3)
    figure.text(
        0.01,
        0.01,
        "Scenarios marked [unvalidated] depend on components with no "
        "supporting evidence; see the coverage registry.",
        fontsize=8,
        style="italic",
    )
    figure.tight_layout(rect=(0, 0.03, 1, 1))
    figure.savefig(path, dpi=140)
    plt.close(figure)


def _plot_equivalence(deviations: dict[str, float], path: Path) -> None:
    from backend.experiments.config import BASELINE_CONFIG, build_baseline

    reference = load_golden(GOLDEN)
    trajectory = build_baseline(BASELINE_CONFIG).run(
        t_span=(0.0, BASELINE_CONFIG.t_end_min),
        t_eval=reference.time,
        rtol=1e-9,
        atol=1e-11,
    )

    figure, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    axes[0].plot(reference.time, reference.plasma_glucose, label="BIOMD0000000379")
    axes[0].plot(
        trajectory.time,
        trajectory["plasma_glucose"] / NORMAL_SUBJECT.require("V_G"),
        "--",
        label="EVA, partitioned",
    )
    axes[0].set_xlabel("time (min)")
    axes[0].set_ylabel("plasma glucose (mg/dL)")
    axes[0].legend()
    axes[0].grid(alpha=0.3)
    axes[0].set_title("Partitioned vs monolithic")

    axes[1].bar(
        list(deviations),
        list(deviations.values()),
        color=["#3b6ea5", "#a5553b"],
    )
    axes[1].axhline(1e-4, linestyle="--", color="k", label="criterion 1e-4")
    axes[1].set_yscale("log")
    axes[1].set_ylabel("max relative deviation")
    axes[1].legend()
    axes[1].grid(alpha=0.3, axis="y")
    axes[1].set_title("Agreement against the criterion")

    figure.tight_layout()
    figure.savefig(path, dpi=140)
    plt.close(figure)


def _plot_sensitivity(records, path: Path) -> None:
    figure, axis = plt.subplots(figsize=(9, 5))
    for record in records:
        trajectory = load_trajectory(record.trajectory_path)
        value = record.config.parameters.require("V_mX")
        axis.plot(
            trajectory.time,
            trajectory["plasma_glucose"] / record.config.parameters.require("V_G"),
            label=f"V_mX = {value:g}",
        )
    axis.set_xlabel("time (min)")
    axis.set_ylabel("plasma glucose (mg/dL)")
    axis.set_title(
        "Sensitivity to insulin-dependent uptake responsivity (V_mX)\n"
        "swept values are this project's choice, not measurements"
    )
    axis.legend()
    axis.grid(alpha=0.3)
    figure.tight_layout()
    figure.savefig(path, dpi=140)
    plt.close(figure)


def main() -> int:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    print("Reference Experiment 001: multi-organ glucose homeostasis")
    print("=" * 62)

    deviations = _equivalence()
    print("\nEquivalence against BIOMD0000000379 (criterion 1e-4):")
    for name, deviation in deviations.items():
        verdict = "PASS" if deviation < 1e-4 else "FAIL"
        print(f"  {name:<16} {deviation:.3e}  {verdict}")

    print("\nRunning scenarios...")
    records = [
        run_experiment(scenario, OUTPUT_DIR)
        for scenario in build_comparison_scenarios().values()
    ]
    report = compare_scenarios(records)

    print(
        f"\n  {'scenario':<10} {'fasting':>9} {'peak':>9} {'t-peak':>8} "
        f"{'AUC>fast':>10}  flags"
    )
    for row in report.rows:
        print(
            f"  {row.scenario:<10} {row.fasting_glucose_mg_dl:>9.2f} "
            f"{row.peak_glucose_mg_dl:>9.2f} {row.time_to_peak_min:>8.0f} "
            f"{row.auc_above_fasting_mg_dl_min:>10.0f}  "
            f"{len(row.unvalidated_components)}"
        )

    print("\nRunning sensitivity sweep on V_mX...")
    swept = sweep(
        build_comparison_scenarios()["baseline"],
        "V_mX",
        SENSITIVITY_VALUES,
        OUTPUT_DIR,
    )

    _plot_equivalence(deviations, OUTPUT_DIR / "equivalence.png")
    _plot_scenarios(records, OUTPUT_DIR / "scenarios.png")
    _plot_sensitivity(swept, OUTPUT_DIR / "sensitivity.png")

    summary = {
        "experiment": "EVA Reference Experiment 001",
        "equivalence_vs_BIOMD0000000379": deviations,
        "equivalence_criterion": 1e-4,
        "scenarios": [row.model_dump() for row in report.rows],
        "unvalidated_components": report.unvalidated_components,
        "rests_on_unvalidated_components": report.rests_on_unvalidated_components,
        "sensitivity": {
            "parameter": "V_mX",
            "values": list(SENSITIVITY_VALUES),
            "runs": [record.run_id for record in swept],
            "note": (
                "Swept values are this project's choice. Each swept run marks "
                "V_mX unsourced and declares it."
            ),
        },
        "coverage_registry": [entry.model_dump() for entry in REGISTRY],
        "what_this_does_not_support": [
            "Any quantitative claim about an individual patient.",
            "Any dosing conclusion: the drug model is unvalidated and its "
            "parameters are illustrative placeholders.",
            "Any claim about the type 2 diabetes scenario's realism: it is a "
            "labelled perturbation, not a published parameter set.",
            "Anything outside glucose-insulin dynamics in five organs; see the "
            "registry's not-implemented entries.",
        ],
    }
    report_path = OUTPUT_DIR / "reference_experiment_001.json"
    report_path.write_text(json.dumps(summary, indent=2, default=str))

    print(f"\nWrote {report_path}")
    for plot in ("equivalence.png", "scenarios.png", "sensitivity.png"):
        print(f"Wrote {OUTPUT_DIR / plot}")

    if report.rests_on_unvalidated_components:
        print("\nThis experiment rests on unvalidated components:")
        for component in report.unvalidated_components:
            print(f"  - {component}")
        print(
            "Results involving them are structural demonstrations, not "
            "predictions."
        )

    return 0 if all(value < 1e-4 for value in deviations.values()) else 1


if __name__ == "__main__":
    sys.exit(main())
