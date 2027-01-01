"""Loading the pinned WP-09 metabolism deposits.

The fourth sibling of `sbml_reference`, `endocrine_reference` and
`control_reference`. What differs here, and why this is not a copy of the
control loader:

- **The nine are not one shape.** Three carry rate rules and no reactions,
  and their states are parameters, so `getFloatingSpeciesIds` is empty and
  the names come from the manifest -- the Guyton situation. Six are
  reaction networks whose states are species, where roadrunner reports the
  names itself. `states` reads the manifest either way, so a caller never
  has to know which, and `shape` says which it is when that matters.
- **Six of the nine are CURATED.** Unlike the Guyton set, where BioModels
  had certified nothing, most of this evidence carries the repository's own
  check that the encoding reproduces its paper. `curation_status` is kept
  per deposit, because the three that are not curated are the three EVA
  leans on hardest.
- **One deposit subsumes the reference EVA already reproduces.** Sips 2015
  carries all twelve Dalla Man 2007 states under the same symbols and adds
  six. `extends_dalla_man` states that as a checked fact rather than a
  remark, because it is what lets WP-09's adipose work attach to organs
  that already exist instead of standing up a parallel glucose model.

The derivative column shape is the same as the control set -- roadrunner
reports ``NEFA'`` and refuses ``dNEFA/dt`` -- and `rates_of_change` asserts
it recognised the form rather than assuming it.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any

import numpy as np
import roadrunner

__all__ = [
    "DEPOSITS",
    "MANIFEST_PATH",
    "MetabolicDeposit",
    "deposit",
    "extends_dalla_man",
    "initial_values",
    "load_manifest",
    "not_pinned",
    "rates_of_change",
    "rejected_after_inspection",
    "simulate",
    "verify",
]

MANIFEST_PATH = Path("models/published/metabolic/manifest.json")

#: The pinned Dalla Man 2007 meal model, which Sips 2015 extends.
DALLA_MAN_PATH = Path("models/published/BIOMD0000000379.xml")


@dataclass(frozen=True)
class MetabolicDeposit:
    """One pinned deposit and everything the manifest records about it."""

    key: str
    model_id: str
    served_as: str
    title: str
    covers: str
    citation: str
    reference: str
    curation_status: str
    sha256: str
    path: Path
    structure: dict[str, Any]

    @property
    def shape(self) -> str:
        """``rate rules`` or ``reaction network``."""
        return str(self.structure["shape"])

    @property
    def states(self) -> tuple[str, ...]:
        """The deposit's own state names, whichever shape it is."""
        targets = self.structure["rate_rule_targets"]
        names = targets if targets else self.structure["floating_species"]
        return tuple(str(name) for name in names)

    @property
    def time_unit(self) -> str:
        return str(self.structure["time_unit"])

    @property
    def is_curated(self) -> bool:
        return self.curation_status == "CURATED"


@lru_cache(maxsize=1)
def load_manifest() -> dict[str, Any]:
    """The committed manifest, read once."""
    if not MANIFEST_PATH.exists():
        raise FileNotFoundError(
            f"{MANIFEST_PATH} is missing; run scripts/fetch_metabolic_models.py --write"
        )
    payload: dict[str, Any] = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    return payload


@lru_cache(maxsize=1)
def _deposits() -> dict[str, MetabolicDeposit]:
    manifest = load_manifest()
    built: dict[str, MetabolicDeposit] = {}
    for key, record in manifest["deposits"].items():
        built[key] = MetabolicDeposit(
            key=key,
            model_id=record["model_id"],
            served_as=record["served_as"],
            title=record["title"],
            covers=record["covers"],
            citation=record["citation"],
            reference=record["reference"],
            curation_status=record["curation_status"],
            sha256=record["sha256"],
            path=MANIFEST_PATH.parent / f"{record['model_id']}.xml",
            structure=record["structure"],
        )
    return built


#: Every pinned key, sorted, so a caller can iterate the set.
DEPOSITS: tuple[str, ...] = tuple(sorted(load_manifest()["deposits"]))


def deposit(key: str) -> MetabolicDeposit:
    """One deposit by key, refusing an unknown one by name."""
    try:
        return _deposits()[key]
    except KeyError:
        raise KeyError(
            f"no pinned metabolic deposit {key!r}; known are {list(DEPOSITS)}"
        ) from None


def not_pinned() -> dict[str, str]:
    """WP-09 areas with no usable deposit, each with its search record."""
    found: dict[str, str] = dict(load_manifest()["not_pinned"])
    return found


def rejected_after_inspection() -> dict[str, str]:
    """Deposits that looked right and failed inspection, with the reason."""
    found: dict[str, str] = dict(load_manifest()["rejected_after_inspection"])
    return found


def verify(key: str, *, path: Path | None = None) -> None:
    """Raise `ReferenceDrift` unless the file on disk is the pinned one."""
    from backend.simulation.standards.sbml_reference import ReferenceDrift, sha256_of

    entry = deposit(key)
    target = path if path is not None else entry.path
    found = sha256_of(target)
    if found != entry.sha256:
        raise ReferenceDrift(
            f"{target} is not the pinned {entry.model_id}\n"
            f"   manifest {entry.sha256}\n"
            f"   on disk  {found}"
        )


def _runner(key: str) -> roadrunner.RoadRunner:
    """A fresh runtime per call, which is this project's pinned hazard."""
    entry = deposit(key)
    verify(key)
    return roadrunner.RoadRunner(str(entry.path))


def _state_name(column: str) -> str:
    """The state behind a derivative column, asserting the form is known."""
    text = str(column).strip('[]" ')
    if text.endswith("'"):
        return text[:-1]
    if text.startswith("d") and text.endswith("/dt"):
        return text[1:-3]
    raise ValueError(
        f'unrecognised derivative column {column!r}: expected "NAME\'" or "dNAME/dt"'
    )


def rates_of_change(key: str) -> dict[str, float]:
    """Every state's derivative at the deposit's own initial state.

    Two routes, because the nine are two shapes and each shape admits only
    one of them. This was established against the files, not assumed:

    - A **reaction network** answers a named ``NAME'`` selection for every
      floating species, and that column carries its own name, so there is
      nothing to line up. `getRatesOfChange` is *not* used for these: its
      order does not follow `getFloatingSpeciesIds`, and pairing the two
      silently mismatches every value.
    - A **rate-rule deposit** holds its states as boundary species, and
      roadrunner answers ``NAME'`` for them with a column literally named
      ``ERROR`` rather than raising. So these go through
      `getRatesOfChange`, paired with `getRateRuleSymbols`, which is the
      one ordering that does hold -- checked against central differences
      of the deposit's own trajectory, to 2e-08 or better on all three.
    """
    entry = deposit(key)
    runner = _runner(key)
    model = runner.model
    if model is None:
        raise ValueError(f"{key}: roadrunner loaded no model from {entry.path}")

    if entry.shape == "reaction network":
        names = list(model.getFloatingSpeciesIds())
        runner.timeCourseSelections = [f"{name}'" for name in names]
        runner.reset()
        result = runner.simulate(0.0, 1.0, 2)
        columns = list(result.colnames)
        if "ERROR" in columns:
            raise ValueError(
                f"{key}: roadrunner refused a derivative selection; "
                f"{columns.count('ERROR')} of {len(columns)} came back ERROR"
            )
        first = np.asarray(result)[0]
        return {
            _state_name(column): float(value)
            for column, value in zip(columns, first, strict=True)
        }

    names = list(model.getRateRuleSymbols())
    values = list(runner.getRatesOfChange())
    if len(names) != len(values):
        raise ValueError(
            f"{key}: {len(names)} rate-rule symbols but {len(values)} rates; "
            "the pairing this reads cannot be trusted"
        )
    return {str(name): float(value) for name, value in zip(names, values, strict=True)}


def initial_values(key: str) -> dict[str, float]:
    """Every state at the value the deposit's own file sets."""
    entry = deposit(key)
    runner = _runner(key)
    runner.timeCourseSelections = list(entry.states)
    runner.reset()
    result = runner.simulate(0.0, 1.0, 2)
    first = np.asarray(result)[0]
    return {
        str(column).strip("[] "): float(value)
        for column, value in zip(result.colnames, first, strict=True)
    }


def simulate(
    key: str,
    *,
    t_end: float,
    samples: int,
    relative_tolerance: float = 1e-9,
    absolute_tolerance: float = 1e-12,
) -> dict[str, np.ndarray]:
    """Run one deposit on its own time axis and return each state's trace."""
    entry = deposit(key)
    runner = _runner(key)
    runner.integrator.relative_tolerance = relative_tolerance
    runner.integrator.absolute_tolerance = absolute_tolerance
    runner.timeCourseSelections = ["time", *entry.states]
    runner.reset()
    result = np.asarray(runner.simulate(0.0, t_end, samples))
    names = [str(column).strip("[] ") for column in runner.timeCourseSelections]
    return {name: result[:, index] for index, name in enumerate(names)}


@lru_cache(maxsize=1)
def extends_dalla_man() -> dict[str, tuple[str, ...]]:
    """How Sips 2015 stands to the meal model EVA already reproduces.

    Read from both files rather than asserted: the twelve Dalla Man rate
    rules and the eighteen Sips rate rules, intersected. The six Sips adds
    are the lipid half -- a plasma non-esterified fatty-acid pool, its own
    delay, and the longer insulin-delay chain through which insulin
    suppresses lipolysis -- and they are why this deposit is the spine of
    WP-09 rather than a second glucose model.
    """
    import libsbml

    document = libsbml.readSBMLFromString(DALLA_MAN_PATH.read_text(encoding="utf-8"))
    model = document.getModel()
    if model is None:
        raise ValueError(f"{DALLA_MAN_PATH} does not parse as SBML")
    rules = [model.getRule(index) for index in range(model.getNumRules())]
    glucose = frozenset(rule.getVariable() for rule in rules if rule.isRate())

    sips = frozenset(deposit("glucose_nefa").states)
    return {
        "shared": tuple(sorted(glucose & sips)),
        "added_by_sips": tuple(sorted(sips - glucose)),
        "lost_by_sips": tuple(sorted(glucose - sips)),
    }


def lipid_state_names() -> dict[str, str]:
    """What Sips 2015 calls its six added states, which its ids do not say.

    The deposit gives them ids `species_1` to `species_6` and carries the
    real names only as SBML `name` attributes, so a reader of the ids alone
    would not know that `species_4` is the fatty-acid pool the whole model
    exists to carry.
    """
    import libsbml

    entry = deposit("glucose_nefa")
    verify("glucose_nefa")
    document = libsbml.readSBMLFromString(entry.path.read_text(encoding="utf-8"))
    model = document.getModel()
    if model is None:
        raise ValueError(f"{entry.path} does not parse as SBML")
    named: dict[str, str] = {}
    for index in range(model.getNumSpecies()):
        species = model.getSpecies(index)
        if species.getId().startswith("species_"):
            named[species.getId()] = species.getName()
    return named
