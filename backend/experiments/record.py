"""What a run has to carry with it to mean anything later.

A trajectory on its own is a table of numbers. A `RunRecord` says which code
produced it, which library versions, which pinned reference the claim rests on,
and which of its components are not validated -- so a reader can tell whether
the numbers still stand.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from pydantic import BaseModel, ConfigDict

from backend.experiments.config import ScenarioConfig
from backend.simulation.solvers.integrator import Trajectory

__all__ = ["RunRecord", "load_trajectory", "save_trajectory"]


class RunRecord(BaseModel):
    """Provenance for one simulated experiment."""

    model_config = ConfigDict(extra="forbid")

    run_id: str
    config: ScenarioConfig
    git_commit: str
    package_versions: dict[str, str]
    reference_sha256: str
    created_utc: str
    trajectory_path: Path
    unvalidated_components: list[str] = []


def save_trajectory(trajectory: Trajectory, path: Path) -> Path:
    """Write a trajectory as plain arrays.

    Variable names are stored as a fixed-width string array rather than a
    Python object, so the file loads without `allow_pickle`: reading a result
    must never be able to execute code.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        path,
        time=trajectory.time,
        values=np.array([trajectory[name] for name in trajectory.names]),
        names=np.array(trajectory.names, dtype="U64"),
    )
    return path


def load_trajectory(path: Path) -> Trajectory:
    """Read a trajectory back, without `allow_pickle`."""
    with np.load(path, allow_pickle=False) as data:
        return Trajectory(
            time=data["time"],
            y=data["values"],
            names=[str(name) for name in data["names"]],
        )
