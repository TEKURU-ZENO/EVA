"""Loading the pinned Guyton 1972 systemic-control submodels.

The third sibling of `sbml_reference` and `endocrine_reference`, for a
reference that arrives as seventeen files rather than one. What differs from
the endocrine axes, and why this is not a copy of that module:

- **The derivative column names have a different shape.** roadrunner reports
  these as ``NAE'`` -- the variable with a trailing apostrophe -- and not as
  ``dNAE/dt``. A parser written for one form silently mangles the other, so
  `rates_of_change` strips both and asserts it recognised the form.
- **States are parameters, not species.** Every one of the seventeen has
  zero floating species; its states are parameters carrying rate rules. So
  `getFloatingSpeciesIds` is empty and the state names must come from the
  manifest, which took them from the rate rules themselves.
- **The seventeen disagree about their own clock.** Fifteen never define the
  `time` unit they name, one defines it as seconds, one as minutes. Each is
  therefore run on the reference's own time axis and reproduced there;
  `clock_note` carries the manifest's warning so that nothing cites an
  absolute rate from this set in physical units.

Provenance, per-submodel units, curation status and the two control areas
that could not be pinned at all are in
`models/published/control/manifest.json`. Read it before citing any of this.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any

import numpy as np

__all__ = [
    "MANIFEST_PATH",
    "SUBMODELS",
    "ControlSubmodel",
    "clock_note",
    "initial_values",
    "load_manifest",
    "not_pinned",
    "rates_of_change",
    "simulate",
    "submodel",
    "verify",
]

MANIFEST_PATH = Path("models/published/control/manifest.json")


@dataclass(frozen=True)
class ControlSubmodel:
    """One pinned submodel, as the manifest records it."""

    key: str
    model_id: str
    title: str
    citation: str
    pubmed: int
    curation_status: str
    covers: str
    states: tuple[str, ...]
    path: Path
    sha256: str
    units: dict[str, Any]

    @property
    def time_unit(self) -> str:
        """What this file says one unit of time is, which is often nothing."""
        return str(self.units["time"])

    @property
    def dimensionless_throughout(self) -> bool:
        """True where every quantity in the file is declared dimensionless."""
        return bool(self.units["all_dimensionless"])


@lru_cache(maxsize=1)
def load_manifest() -> dict[str, Any]:
    """The manifest, read once."""
    return dict(json.loads(MANIFEST_PATH.read_text(encoding="utf-8")))


@lru_cache(maxsize=1)
def _submodels() -> dict[str, ControlSubmodel]:
    manifest = load_manifest()
    built: dict[str, ControlSubmodel] = {}
    for key, entry in manifest["submodels"].items():
        built[key] = ControlSubmodel(
            key=key,
            model_id=entry["model_id"],
            title=entry["title"],
            citation=entry["citation"],
            pubmed=int(entry["pubmed"]),
            curation_status=entry["curation_status"],
            covers=entry["covers"],
            states=tuple(entry["states"]),
            path=Path(entry["file"]),
            sha256=entry["sha256"],
            units=dict(entry["units"]),
        )
    return built


SUBMODELS: tuple[str, ...] = tuple(_submodels())


def submodel(key: str) -> ControlSubmodel:
    """One submodel by key, refusing an unknown one by name."""
    try:
        return _submodels()[key]
    except KeyError:
        raise KeyError(
            f"unknown control submodel {key!r}; pinned are {sorted(_submodels())}"
        ) from None


def not_pinned() -> dict[str, str]:
    """The control areas WP-08 names that no reference could be found for."""
    return dict(load_manifest()["not_pinned"])


def clock_note() -> str:
    """What the manifest says about the seventeen disagreeing about time."""
    return str(load_manifest()["clock"])


def verify(key: str, *, path: Path | None = None) -> None:
    """Raise `ReferenceDrift` unless the submodel's file is the pinned one."""
    from backend.simulation.standards.sbml_reference import ReferenceDrift, sha256_of

    this = submodel(key)
    target = Path(path) if path is not None else this.path
    actual = sha256_of(target)
    if actual != this.sha256:
        raise ReferenceDrift(
            f"{this.key}: {target} is not the pinned reference. "
            f"Manifest records {this.sha256}, file is {actual}. "
            "Every claim citing this submodel is void until it matches."
        )


def _state_name(column: str) -> str:
    """The state a derivative column refers to.

    roadrunner writes these as ``NAE'`` for this reference and ``dNAE/dt``
    for others. Both are stripped, and a column matching neither raises
    rather than being passed through as if it were a name -- a mangled name
    would compare against nothing and the comparison would silently pass.
    """
    text = str(column).strip('[]" ')
    if text.endswith("'"):
        return text[:-1]
    if text.startswith("d") and text.endswith("/dt"):
        return text[1:-3]
    raise ValueError(
        f'unrecognised derivative column {column!r}: expected "NAME\'" or "dNAME/dt"'
    )


def rates_of_change(key: str) -> dict[str, float]:
    """The reference's own derivatives at its own initial state.

    What a partition is checked against, taken from the reference rather
    than restated in a test: a test that recomputed the right-hand side
    would pass whenever the partition and the test made the same mistake.
    """
    import roadrunner

    this = submodel(key)
    verify(key)
    runtime = roadrunner.RoadRunner(str(this.path))
    named = runtime.getRatesOfChangeNamedArray()
    columns = [_state_name(name) for name in named.colnames]
    row = np.asarray(named).reshape(-1)
    return {name: float(value) for name, value in zip(columns, row, strict=True)}


def initial_values(key: str) -> dict[str, float]:
    """Each state's initial value, as the pinned file sets it."""
    import roadrunner

    this = submodel(key)
    verify(key)
    runtime = roadrunner.RoadRunner(str(this.path))
    return {name: float(runtime[name]) for name in this.states}


def simulate(
    key: str,
    *,
    t_end: float,
    samples: int,
    relative_tolerance: float = 1e-9,
    absolute_tolerance: float = 1e-12,
) -> dict[str, np.ndarray]:
    """Integrate one pinned submodel from its own initial state.

    Returns `time` and every state the manifest names. A fresh runtime every
    call, deliberately: reusing one while reassigning the integrator's
    tolerances corrupts the comparison, the hazard
    `backend.simulation.standards.cardiovascular_reference` records.

    Time is the reference's own, whatever that file calls a unit of it.
    """
    import roadrunner

    this = submodel(key)
    verify(key)
    if not this.states:
        raise ValueError(
            f"{key} has no state of its own: it is algebraic throughout, so "
            "there is nothing to integrate. Evaluate its assignment rules "
            "instead."
        )

    runtime = roadrunner.RoadRunner(str(this.path))
    runtime.integrator.relative_tolerance = relative_tolerance
    runtime.integrator.absolute_tolerance = absolute_tolerance
    wanted = list(this.states)
    runtime.timeCourseSelections = ["time", *wanted]
    result = np.array(runtime.simulate(0.0, t_end, samples))

    trace = {"time": np.ascontiguousarray(result[:, 0])}
    trace.update(
        {
            name: np.ascontiguousarray(result[:, index])
            for index, name in enumerate(wanted, start=1)
        }
    )
    return trace
