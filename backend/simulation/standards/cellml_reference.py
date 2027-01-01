"""Loading the pinned respiratory CellML modules.

The companion of `sbml_reference`, for a reference that is not SBML. The two
differ in more than format:

- An SBML reference is one file that runs. A CellML module here is a
  *component* with declared ports, and it does not run alone: libcellml's
  analyser reports every port variable as an unknown type and the model as
  having no states. Running one means composing several, which is what
  `composition` does with what this module loads.
- The equations and the units they are in live in two separate files. The
  module file by itself refers to 28 units no model defines, so it parses
  without complaint and then fails to validate. `load_cellml_module` merges
  the companion units file and links them; after that it validates exactly.
- These are CellML 1.1, which libcellml's strict parser rejects outright
  ("Given model is a CellML 1.1 model but strict parsing mode is on"), so
  every parse here is permissive.

Provenance, per-module sourced-parameter counts and the library's own
`reviewed: false` status are in `models/published/respiratory/manifest.json`.
Read it before citing any of this.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

import libcellml

from backend.simulation.standards.sbml_reference import ReferenceDrift

__all__ = [
    "COMPOSABLE_MODULES",
    "DEFECTIVE_MODULES",
    "MANIFEST_PATH",
    "PINNED_MODULES",
    "RESPIRATORY_ROOT",
    "load_cellml_module",
    "module_directory",
    "module_parameters",
    "module_ports",
    "parse_cellml",
    "verify_module_checksums",
]

REPO_ROOT = Path(__file__).resolve().parents[3]
RESPIRATORY_ROOT = REPO_ROOT / "models" / "published" / "respiratory"
MANIFEST_PATH = RESPIRATORY_ROOT / "manifest.json"

#: The modules pinned for WP-05, as (category, module, version). The order is
#: the loop's own: drive, mechanics, transport, exchange, tissue, return.
PINNED_MODULES: tuple[tuple[str, str, str], ...] = (
    ("control", "afferent_to_respiratory_efferent", "Albanese2016_v01"),
    ("control", "efferent_respiratory_effector", "Albanese2016_v01"),
    ("respiratory", "lung_mechanics", "ArgusUNPUBLISHED_v01"),
    ("respiratory", "thoracic_cavity", "Albanese2016_v01"),
    ("respiratory", "respiratory_gas_transport", "Albanese2016_v01"),
    ("respiratory", "pulmonary_GE", "Albanese2016_v01"),
    ("respiratory", "GE_capillary", "Albanese2016_v01"),
    ("respiratory", "GE_capillary_merge", "Albanese2016_v01"),
    ("respiratory", "gas_transport_simple", "Albanese2016_v01"),
    ("respiratory", "tissue_GE_simple", "Ursino2001_v02"),
    ("respiratory", "venous_gas_mixing", "ArgusUNPUBLISHED_v01"),
)

#: Modules pinned but not usable, with the defect that stops them. Found by
#: validating every pinned module rather than only the ones the loop needs:
#: GE_capillary_merge's equations read three variables its component never
#: declares, so libcellml cannot validate it and no simulator could run it.
#: The library marks every module `reviewed: false`; this is what that means
#: in practice. Its sibling GE_capillary is sound and carries the same
#: physics for a single capillary, so nothing is lost from the loop.
DEFECTIVE_MODULES: dict[tuple[str, str, str], tuple[str, ...]] = {
    ("respiratory", "GE_capillary_merge", "Albanese2016_v01"): (
        "saturation_cap",
        "saturation_cap",
        "C_O2_a_capped",
        "C_CO2_a_capped",
    ),
}

#: The modules EVA will compose: everything pinned that actually validates.
COMPOSABLE_MODULES: tuple[tuple[str, str, str], ...] = tuple(
    entry for entry in PINNED_MODULES if entry not in DEFECTIVE_MODULES
)


def module_directory(category: str, module: str, version: str) -> Path:
    """Where a pinned module's files live."""
    return RESPIRATORY_ROOT / category / module / version


def verify_module_checksums(*, manifest_path: Path | None = None) -> None:
    """Raise `ReferenceDrift` if any pinned file is not the file recorded.

    The gate every loader goes through. Unlike the SBML references, which are
    one file each, this reference is 66 files across 11 modules: a silent
    change to any one of them would move a trajectory, so all of them are
    checked together rather than one at a time on demand.
    """
    manifest_path = manifest_path or MANIFEST_PATH
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))

    for name, entry in sorted(manifest["files"].items()):
        path = RESPIRATORY_ROOT / name
        if not path.exists():
            raise ReferenceDrift(
                f"{name} is recorded in {manifest_path.name} but is not on disk. "
                f"Run scripts/fetch_respiratory_modules.py to restore it."
            )

        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        if digest != entry["sha256"]:
            raise ReferenceDrift(
                f"{name} does not match the pinned reference: expected "
                f"{entry['sha256']}, found {digest}. The reference is pinned at "
                f"{manifest['library_repo']}@{manifest['library_commit'][:7]}; "
                f"either the file was edited or the manifest was."
            )


def parse_cellml(path: Path) -> libcellml.Model:
    """Parse one CellML file, permissively.

    Permissive because these are CellML 1.1 and the strict parser refuses
    them outright. Parse errors are raised rather than collected: a reference
    that does not parse is not a reference.
    """
    parser = libcellml.Parser(False)
    model = parser.parseModel(path.read_text(encoding="utf-8"))

    errors = [parser.error(i).description() for i in range(parser.errorCount())]
    if errors:
        raise ReferenceDrift(f"{path.name} did not parse: {errors}")

    return model


def load_cellml_module(
    category: str, module: str, version: str, *, verify: bool = True
) -> libcellml.Model:
    """Load one pinned module as a validated model, units merged and linked.

    The merge is the whole point. Without it the returned model refers to
    units nothing defines and is unusable; with it the module validates with
    zero errors. `linkUnits` is needed as well -- a model whose units are
    present but unlinked is rejected by the analyser with "The model has
    units which are not linked together".
    """
    if verify:
        verify_module_checksums()

    directory = module_directory(category, module, version)
    stem = f"{module}_{version}"

    model = parse_cellml(directory / f"{stem}_modules.cellml")
    units = parse_cellml(directory / f"{stem}_units.cellml")

    for index in range(units.unitsCount()):
        model.addUnits(units.units(index).clone())
    model.linkUnits()

    return model


def module_ports(category: str, module: str, version: str) -> dict[str, Any]:
    """The module's own port declarations, read from its config file.

    This is the library's coupling map, written by its authors: entrance and
    exit ports with the variables each carries. EVA composes from these
    rather than guessing which variable connects to which.
    """
    directory = module_directory(category, module, version)
    path = directory / f"{module}_{version}_modules_config.json"
    entries = json.loads(path.read_text(encoding="utf-8"))

    if len(entries) != 1:
        raise ReferenceDrift(
            f"{path.name} declares {len(entries)} modules; one was expected"
        )

    return entries[0]


def module_parameters(category: str, module: str, version: str) -> dict[str, Any]:
    """The module's default parameterisation."""
    directory = module_directory(category, module, version)
    path = directory / "parameterisations" / "default" / "default_parameters.json"
    return json.loads(path.read_text(encoding="utf-8"))
