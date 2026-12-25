"""Load, pin and run the published SBML reference model.

EVA's first scientific claim is that a system assembled from independent organ
modules reproduces a published whole-body model. That claim is only meaningful
against a reference whose bytes cannot drift, so every load is checksum-gated
against `models/published/manifest.json`.

This module reads and runs the reference. It does not reimplement it: the organ
modules do that, and `backend/validation/equivalence.py` compares the two.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import roadrunner

__all__ = [
    "ReferenceDrift",
    "ReferenceModel",
    "ReferenceTrajectory",
    "load_golden",
    "load_reference",
    "save_golden",
    "sha256_of",
    "verify_checksum",
]


_MANIFEST_NAME = "manifest.json"


class ReferenceDrift(Exception):
    """The reference model on disk is not the one that was validated."""


def sha256_of(path: Path) -> str:
    """Hex SHA-256 of a file, read as bytes."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(65536), b""):
            digest.update(chunk)
    return digest.hexdigest()


def verify_checksum(path: Path, manifest: Path) -> None:
    """Raise `ReferenceDrift` unless `path` matches the manifest's SHA-256.

    Named rather than silent: a drifted reference voids every reproduction
    claim that cites it, so this must never be recoverable by accident.
    """
    path = Path(path)
    expected = json.loads(Path(manifest).read_text(encoding="utf-8"))["sha256"]
    actual = sha256_of(path)
    if actual != expected:
        raise ReferenceDrift(
            f"{path.name} does not match the pinned reference: "
            f"manifest records sha256 {expected}, file on disk is {actual}. "
            f"Re-fetch with scripts/fetch_reference_model.py, or if the "
            f"reference genuinely changed, revalidate before updating "
            f"{Path(manifest).name}."
        )


@dataclass(frozen=True)
class ReferenceTrajectory:
    """A simulated run of the reference model.

    `time` is in minutes. `plasma_glucose` and `plasma_insulin` are the
    observables the manifest's `species_map` names; `species` carries every
    recorded variable, including the per-organ fluxes used to localise a
    failing equivalence test.
    """

    time: np.ndarray
    plasma_glucose: np.ndarray
    plasma_insulin: np.ndarray
    species: dict[str, np.ndarray]


class ReferenceModel:
    """A checksum-verified, runnable handle on the reference SBML."""

    def __init__(self, runtime: roadrunner.RoadRunner, species_map: dict[str, str]):
        self._rr = runtime
        self._species_map = species_map

    def available_ids(self) -> list[str]:
        """Every variable the model can report: state variables and derived."""
        model = self._rr.model
        if model is None:
            raise RuntimeError(
                "the reference runtime holds no loaded model, so its "
                "variables cannot be listed"
            )
        state = list(model.getFloatingSpeciesIds())
        derived = list(self._rr.getAssignmentRuleIds())
        return state + derived

    def simulate(
        self,
        t_end_min: float,
        n_points: int,
        rtol: float,
        atol: float,
    ) -> ReferenceTrajectory:
        """Integrate from the model's own initial state over [0, t_end_min]."""
        ids = self.available_ids()
        self._rr.reset()
        self._rr.selections = ["time", *ids]
        self._rr.integrator.relative_tolerance = rtol
        self._rr.integrator.absolute_tolerance = atol

        result = np.array(self._rr.simulate(0.0, t_end_min, points=n_points))
        columns = list(self._rr.selections)
        series = {
            name: np.ascontiguousarray(result[:, index])
            for index, name in enumerate(columns)
        }

        return ReferenceTrajectory(
            time=series["time"],
            plasma_glucose=series[self._species_map["plasma_glucose"]],
            plasma_insulin=series[self._species_map["plasma_insulin"]],
            species={k: v for k, v in series.items() if k != "time"},
        )


def load_reference(path: Path, manifest: Path | None = None) -> ReferenceModel:
    """Verify the reference's checksum, then load it into roadrunner."""
    path = Path(path)
    manifest = Path(manifest) if manifest else path.parent / _MANIFEST_NAME
    verify_checksum(path, manifest)
    species_map = json.loads(manifest.read_text(encoding="utf-8"))["species_map"]
    return ReferenceModel(roadrunner.RoadRunner(str(path)), species_map)


def save_golden(traj: ReferenceTrajectory, path: Path) -> None:
    """Write a trajectory to `.npz` so tests need not re-run roadrunner.

    Variable names are stored as a unicode array, not as pickled objects, so
    the fixture loads without `allow_pickle` and reading it can never execute
    code.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    names = sorted(traj.species)
    arrays: dict[str, np.ndarray] = {
        "time": traj.time,
        "plasma_glucose": traj.plasma_glucose,
        "plasma_insulin": traj.plasma_insulin,
        "species_names": np.array(names, dtype="U64"),
    }
    arrays.update({f"species__{name}": traj.species[name] for name in names})
    # mypy cannot rule out a key colliding with savez_compressed's own
    # `allow_pickle` keyword; every key here is a species or axis name.
    np.savez_compressed(path, **arrays)  # type: ignore[arg-type]


def load_golden(path: Path) -> ReferenceTrajectory:
    """Read back a trajectory written by `save_golden`."""
    with np.load(Path(path)) as archive:
        names = [str(name) for name in archive["species_names"]]
        return ReferenceTrajectory(
            time=archive["time"],
            plasma_glucose=archive["plasma_glucose"],
            plasma_insulin=archive["plasma_insulin"],
            species={name: archive[f"species__{name}"] for name in names},
        )
