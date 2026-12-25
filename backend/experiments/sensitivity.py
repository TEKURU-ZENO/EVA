"""One-at-a-time parameter sweeps.

A swept value is no longer the published one, so the sweep marks it unsourced:
a run at a parameter this project chose must not inherit the citation that
covered the value it replaced.
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

from backend.digital_human.state.schema import ParameterSet
from backend.experiments.config import ScenarioConfig
from backend.experiments.record import RunRecord
from backend.experiments.runner import run_experiment

__all__ = ["sweep"]


def sweep(
    config: ScenarioConfig,
    parameter: str,
    values: Sequence[float],
    out_dir: Path,
) -> list[RunRecord]:
    """Run `config` once per value of `parameter`.

    `out_dir` is part of the signature -- the plan's interface omitted it --
    because every run writes a trajectory and a record, and a function that
    chose its own output directory would scatter results somewhere the caller
    did not name. See ledger Ruling 56.

    Raises on a parameter the set does not contain: a mistyped name would
    otherwise produce a sweep of identical runs that looks like a flat
    sensitivity curve.
    """
    if not values:
        raise ValueError(
            f"a sweep of {parameter!r} over no values runs no experiments"
        )
    if parameter not in config.parameters.values:
        raise KeyError(
            f"{parameter!r} is not in this scenario's parameter set, so "
            f"sweeping it would change nothing. Available: "
            f"{sorted(config.parameters.values)}"
        )

    records: list[RunRecord] = []
    for value in values:
        parameters = ParameterSet(
            values={**config.parameters.values, parameter: value},
            units=dict(config.parameters.units),
            citation=(
                f"{config.parameters.citation}. {parameter!r} has been swept "
                f"to {value!r} by this project and is NOT covered by that "
                f"citation"
            ),
            unsourced=sorted(set(config.parameters.unsourced) | {parameter}),
        )
        records.append(
            run_experiment(
                config.model_copy(
                    update={
                        "name": f"{config.name}-{parameter}-{value}",
                        "parameters": parameters,
                    }
                ),
                out_dir,
            )
        )
    return records
