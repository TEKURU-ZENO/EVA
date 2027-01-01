"""Running an experiment, and running it again from its record alone.

`run_experiment` writes two files: the trajectory, and a record carrying
everything needed to judge it later. `replay` rebuilds the run from the record
and refuses if the pinned reference has changed underneath it -- the claim a
run makes is relative to the file it was validated against, so a replay against
a different file would be a different claim wearing the same name.
"""

from __future__ import annotations

import subprocess
from datetime import UTC, datetime
from importlib import metadata
from pathlib import Path
from uuid import uuid4

from backend.experiments.config import ScenarioConfig, build_baseline
from backend.experiments.record import RunRecord, save_trajectory
from backend.simulation.coupling.engine import CouplingEngine
from backend.simulation.solvers.integrator import Trajectory
from backend.simulation.standards.sbml_reference import (
    ReferenceDrift,
    sha256_of,
    verify_checksum,
)

__all__ = ["REFERENCE_MODEL_PATH", "replay", "run_experiment"]

#: The pinned reference every claim in this project rests on, and the
#: manifest recording its checksum.
REFERENCE_MODEL_PATH = Path("models/published/BIOMD0000000379.xml")
REFERENCE_MANIFEST_PATH = Path("models/published/manifest.json")

#: Packages whose versions can move a result.
_TRACKED_PACKAGES = ("numpy", "scipy", "pydantic", "libroadrunner", "python-libsbml")

#: Reported output points per run.
_OUTPUT_POINTS = 421


def _git_commit() -> tuple[str, bool]:
    """The commit this ran from, and whether it is real.

    A tarball with no git history still has to produce a record, so the
    unavailability is written into the record rather than crashing the run --
    and the run is marked as lacking source provenance, which is the honest
    description of it.
    """
    try:
        completed = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            timeout=10,
            check=True,
        )
    except (subprocess.SubprocessError, OSError) as error:
        return f"unavailable: {type(error).__name__}", False
    return completed.stdout.strip(), True


def _package_versions() -> dict[str, str]:
    versions = {}
    for package in _TRACKED_PACKAGES:
        try:
            versions[package] = metadata.version(package)
        except metadata.PackageNotFoundError:
            versions[package] = "not installed"
    return versions


def _unvalidated_components(
    config: ScenarioConfig, engine: CouplingEngine
) -> list[str]:
    """Everything in this run whose presence the output must declare.

    Three sources, because no one of them sees the whole picture:

    * the coverage registry, for modules in the assembled engine;
    * the scenario's interventions, each listed with its tier;
    * the scenario's parameter set, one component per unsourced value -- the
      type 2 diabetes scenario changes no module at all, so inspecting
      modules alone would pass it through unlabelled.

    One component per parameter, rather than one sentence listing them,
    because `compare_scenarios` unions these lists across runs. A sentence
    is not a component: two scenarios with overlapping but unequal sets
    produced two sentences that both survived the union and read as a
    duplicated caveat, while merging them would have claimed the untreated
    scenario used the drug's parameters. Named one by one, the union says
    exactly what is true of at least one run and no more.
    """
    from backend.registry.coverage import unvalidated_components

    components: list[str] = list(unvalidated_components(engine))

    for intervention in config.interventions:
        name = getattr(intervention, "name", None) or str(intervention)
        if name not in components:
            components.append(name)

    # The set the modules received, not the scenario's own: a treated run's
    # drug parameters are merged in at assembly and are all unsourced.
    from backend.experiments.config import effective_parameters

    parameters = effective_parameters(config)
    for key in sorted(parameters.unsourced):
        if key in parameters.values:
            components.append(f"unsourced parameter value: {key}")

    return components


def run_experiment(config: ScenarioConfig, out_dir: Path) -> RunRecord:
    """Run a scenario and write its trajectory and provenance record."""
    out_dir = Path(out_dir)
    verify_checksum(REFERENCE_MODEL_PATH, REFERENCE_MANIFEST_PATH)

    import numpy as np

    engine = build_baseline(config)
    trajectory = engine.run(
        t_span=(0.0, config.t_end_min),
        t_eval=np.linspace(0.0, config.t_end_min, _OUTPUT_POINTS),
        rtol=config.rtol,
        atol=config.atol,
    )

    run_id = f"{config.name}-{uuid4().hex[:12]}"
    trajectory_path = save_trajectory(trajectory, out_dir / f"{run_id}.npz")
    commit, commit_is_real = _git_commit()

    unvalidated = _unvalidated_components(config, engine)
    if not commit_is_real:
        unvalidated.append("source provenance (no git history available)")

    record = RunRecord(
        run_id=run_id,
        config=config,
        git_commit=commit,
        package_versions=_package_versions(),
        reference_sha256=sha256_of(REFERENCE_MODEL_PATH),
        created_utc=datetime.now(UTC).isoformat(timespec="seconds"),
        trajectory_path=trajectory_path,
        unvalidated_components=unvalidated,
    )
    (out_dir / f"{run_id}.json").write_text(record.model_dump_json(indent=2))
    return record


def replay(record_path: Path) -> Trajectory:
    """Re-run an experiment from its record, refusing if the reference moved."""
    record = RunRecord.model_validate_json(Path(record_path).read_text())

    # Against the record's own pin, not the manifest's: a replay must
    # reproduce the run as it was validated, so drift between the two is
    # exactly what has to stop it.
    actual = sha256_of(REFERENCE_MODEL_PATH)
    if actual != record.reference_sha256:
        raise ReferenceDrift(
            f"run {record.run_id} was validated against reference sha256 "
            f"{record.reference_sha256}, but the file on disk is {actual}. "
            f"The run's claim does not transfer to a different reference; "
            f"revalidate rather than replaying against this one."
        )

    import numpy as np

    return build_baseline(record.config).run(
        t_span=(0.0, record.config.t_end_min),
        t_eval=np.linspace(0.0, record.config.t_end_min, _OUTPUT_POINTS),
        rtol=record.config.rtol,
        atol=record.config.atol,
    )
