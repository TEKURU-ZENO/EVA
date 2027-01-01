"""Load and run the pinned endocrine axis references.

One module for three references rather than three near-identical modules,
because what differs between them is data -- an identifier, a checksum, a
citation, a list of states -- and what is the same is the loading. The data
lives in `models/published/endocrine/manifest.json`, written by
`scripts/fetch_endocrine_models.py`; nothing here restates it.

Each axis supplies a mechanism WP-07 asks for:

* `hpa` -- Gupta 2007, the hypothalamic-pituitary-adrenal axis with the
  glucocorticoid receptor as a state, so the feedback is a receptor and not
  a gain.
* `growth_hormone` -- Farhy 2007, growth hormone under releasing-hormone
  drive and two somatostatin pools, responding to a secretagogue bolus. The
  deposit reaches a fixed point and does not reproduce the paper's
  spontaneous pulsatility; its caveats say so, and so does
  `tests/standards/test_endocrine_reference.py`.
* `calcium` -- Peterson 2010, parathyroid hormone, calcitriol, calcium and
  phosphate across plasma, gut, kidney and bone, with the osteoblast and
  osteoclast pools that remodel it.

What these references are not: two of the three are in BioModels'
non-curated branch, which means nobody has certified that the encoding
reproduces its publication. That bound travels with every claim made from
them, and `curation_status` on each axis is where a reader finds it.
"""

from __future__ import annotations

import json
from collections.abc import Mapping
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any

import numpy as np

__all__ = [
    "AXES",
    "MANIFEST_PATH",
    "EndocrineAxis",
    "axis",
    "load_manifest",
    "not_pinned",
    "rates_of_change",
    "simulate",
    "verify",
]

MANIFEST_PATH = Path("models/published/endocrine/manifest.json")


@dataclass(frozen=True)
class EndocrineAxis:
    """One pinned reference, as the manifest records it."""

    key: str
    model_id: str
    title: str
    citation: str
    pubmed: str
    curation_status: str
    covers: tuple[str, ...]
    states: tuple[str, ...]
    caveats: tuple[str, ...]
    path: Path
    sha256: str
    units: Mapping[str, Any]

    @property
    def is_curated(self) -> bool:
        return self.curation_status == "CURATED"

    @property
    def time_unit(self) -> str:
        """The unit the reference's own `time` is in -- hours, for all three.

        Worth a named property because the numbers hide it: `t_end=24` is a
        day, `onset=2` is the second hour, and a run to 1440 is sixty days.
        """
        return str(self.units["time"])


@lru_cache(maxsize=1)
def load_manifest() -> dict[str, Any]:
    """The manifest, read once."""
    return dict(json.loads(MANIFEST_PATH.read_text(encoding="utf-8")))


@lru_cache(maxsize=1)
def _axes() -> dict[str, EndocrineAxis]:
    return {
        key: EndocrineAxis(
            key=key,
            model_id=entry["model_id"],
            title=entry["title"],
            citation=entry["citation"],
            pubmed=entry["pubmed"],
            curation_status=entry["curation_status"],
            covers=tuple(entry["covers"]),
            states=tuple(entry["states"]),
            caveats=tuple(entry["caveats"]),
            path=Path(entry["file"]),
            sha256=entry["sha256"],
            units=entry["units"],
        )
        for key, entry in load_manifest()["axes"].items()
    }


#: The pinned axis keys, in the manifest's own order.
AXES: tuple[str, ...] = tuple(_axes())


def axis(key: str) -> EndocrineAxis:
    """The named axis, or `KeyError` naming what is pinned.

    Not a default: asking for an axis that is not pinned is a question about
    thyroid hormones or catecholamines, and the answer is that EVA does not
    have them, not a silent substitute.
    """
    try:
        return _axes()[key]
    except KeyError:
        raise KeyError(
            f"{key}: not a pinned endocrine axis. Pinned: "
            f"{', '.join(AXES)}. Not pinned, and why: "
            f"{'; '.join(f'{k} ({v[:60]}...)' for k, v in not_pinned().items())}"
        ) from None


def not_pinned() -> dict[str, str]:
    """The axes WP-07 names that have no reference, and why each has none."""
    return dict(load_manifest()["not_pinned"])


def verify(key: str, *, path: Path | None = None) -> None:
    """Raise `ReferenceDrift` unless the axis's file is the pinned one."""
    from backend.simulation.standards.sbml_reference import ReferenceDrift, sha256_of

    this = axis(key)
    target = Path(path) if path is not None else this.path
    actual = sha256_of(target)
    if actual != this.sha256:
        raise ReferenceDrift(
            f"{this.key}: {target} is not the pinned reference. "
            f"Manifest records {this.sha256}, file is {actual}. "
            "Every claim citing this axis is void until it matches."
        )


def rates_of_change(key: str) -> dict[str, float]:
    """The reference's own derivatives at its own initial state.

    What a partition is checked against. Taking these from the reference
    rather than restating its equations in a test is the point: a test that
    recomputed the right-hand side would pass whenever the partition and the
    test made the same mistake.

    Names come from roadrunner's named array, never from position, because
    the order is the encoding's and not something this project chooses.
    """
    import roadrunner

    this = axis(key)
    verify(key)
    runtime = roadrunner.RoadRunner(str(this.path))
    named = runtime.getRatesOfChangeNamedArray()
    columns = [
        str(name).strip("[]'\" ").removeprefix("d").removesuffix("/dt")
        for name in named.colnames
    ]
    row = np.asarray(named).reshape(-1)
    return {name: float(value) for name, value in zip(columns, row, strict=True)}


def simulate(
    key: str,
    *,
    t_end: float,
    samples: int,
    relative_tolerance: float = 1e-9,
    absolute_tolerance: float = 1e-12,
) -> dict[str, np.ndarray]:
    """Integrate one pinned axis from its own initial state over [0, t_end].

    Returns `time` and every state the manifest names for that axis. A fresh
    runtime every call, deliberately: reusing one while reassigning
    `integrator.relative_tolerance` corrupts the comparison, the same hazard
    `backend.simulation.standards.cardiovascular_reference` records.

    roadrunner is imported inside the function so that a test which only
    reads the manifest needs neither roadrunner nor the models on disk.
    """
    import roadrunner

    this = axis(key)
    verify(key)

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
