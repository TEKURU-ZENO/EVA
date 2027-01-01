"""Fetch the pinned respiratory CellML reference modules from physiome-modules.

The third reference acquisition, after `fetch_reference_model.py` (glucose,
BioModels) and `fetch_cardiovascular_model.py` (cardiovascular, BioModels).
This one is not from BioModels at all: BioModels holds no respiratory
gas-exchange model, curated or otherwise. Searches for respiratory gas
exchange, oxygen haemoglobin saturation, cardiopulmonary, respiration
control and alveolar returned macrophage metabolism, SARS-CoV-2 alveolar
epithelium and orthostatic-stress circulation -- nothing that exchanges a
gas.

The reference is instead a git-versioned CellML module library, pinned by
commit rather than by a download URL, which is a stronger pin than either
BioModels entry: the bytes are reachable at that commit for ever and the
library records, per parameter, whether it is sourced.

    uv run python scripts/fetch_respiratory_modules.py            # fetch + verify
    uv run python scripts/fetch_respiratory_modules.py --update-manifest

Read the manifest's `provenance_per_module` before citing any of it. The
Albanese2016 modules encode a published model; the lung_mechanics and
venous_gas_mixing modules are marked UNPUBLISHED by the library itself,
and every module in the library carries `reviewed: false`.
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import sys
import urllib.request
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))

#: The commit the library is pinned at. A branch name would not be a pin:
#: the library's own runner depends on `circulatory_autogen@master`, which
#: is exactly the mistake this constant exists to avoid.
LIBRARY_COMMIT = "09b965a45deed9818d7dee9d679da1bdca326f47"
LIBRARY_REPO = "physiomelinks/physiome-modules"
RAW_BASE = f"https://raw.githubusercontent.com/{LIBRARY_REPO}/{LIBRARY_COMMIT}"

#: (category, module, version). The Albanese2016 set is the published
#: cardiopulmonary model; the rest are the companions its own test harness
#: composes it with, pinned so the composition is reproducible.
MODULES = (
    ("respiratory", "pulmonary_GE", "Albanese2016_v01"),
    ("respiratory", "GE_capillary", "Albanese2016_v01"),
    ("respiratory", "GE_capillary_merge", "Albanese2016_v01"),
    ("respiratory", "gas_transport_simple", "Albanese2016_v01"),
    ("respiratory", "respiratory_gas_transport", "Albanese2016_v01"),
    ("respiratory", "thoracic_cavity", "Albanese2016_v01"),
    ("control", "afferent_to_respiratory_efferent", "Albanese2016_v01"),
    ("control", "efferent_respiratory_effector", "Albanese2016_v01"),
    ("respiratory", "tissue_GE_simple", "Ursino2001_v02"),
    ("respiratory", "venous_gas_mixing", "ArgusUNPUBLISHED_v01"),
    ("respiratory", "lung_mechanics", "ArgusUNPUBLISHED_v01"),
)

#: Suffixes fetched for every module. The CellML carries the equations, the
#: units file the units they are in (the module file alone does not validate
#: -- libcellml reports 28 missing unit references until the two are merged),
#: the config the port declarations, the tests the per-parameter provenance,
#: and the bib the citations those provenance notes name.
SUFFIXES = (
    "_modules.cellml",
    "_units.cellml",
    "_modules_config.json",
    "_tests.yaml",
    "_references.bib",
)
PARAMETER_FILE = "parameterisations/default/default_parameters.json"

#: Extra files fetched for named modules: the library's own validation data,
#: which is what a reproduction claim is measured against. Keyed by module.
EXTRA_FILES = {
    "pulmonary_GE": (
        "parameterisations/pulmonary_GE_normal_blood_gases/pulmonary_GE_normal_blood_gases.csv",
        "parameterisations/pulmonary_GE_normal_blood_gases/pulmonary_GE_normal_blood_gases_parameters.json",
        "parameterisations/pulmonary_GE_normal_blood_gases/SOURCES.md",
    ),
}

DEST = REPO_ROOT / "models" / "published" / "respiratory"
MANIFEST = DEST / "manifest.json"
VOLATILE_FIELDS = ("files", "retrieved_utc", "library_commit", "source_base_url")


def _sha256(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def _module_dir(category: str, module: str, version: str) -> str:
    return f"modules/{category}/{module}/versions/{version}"


def fetch_respiratory_modules(dest_dir: Path) -> dict[str, dict[str, object]]:
    """Download every pinned module file into `dest_dir`, keyed by local path."""
    dest_dir = Path(dest_dir)
    files: dict[str, dict[str, object]] = {}

    for category, module, version in MODULES:
        remote_dir = _module_dir(category, module, version)
        local_dir = dest_dir / category / module / version
        local_dir.mkdir(parents=True, exist_ok=True)

        wanted = [f"{module}_{version}{suffix}" for suffix in SUFFIXES]
        wanted.append(PARAMETER_FILE)
        wanted.extend(EXTRA_FILES.get(module, ()))

        for name in wanted:
            url = f"{RAW_BASE}/{remote_dir}/{name}"
            with urllib.request.urlopen(url, timeout=300) as response:
                payload = response.read()

            if not payload:
                raise RuntimeError(f"{url} returned no bytes")

            destination = local_dir / name
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_bytes(payload)

            key = str(destination.relative_to(dest_dir)).replace("\\", "/")
            files[key] = {"sha256": _sha256(payload), "size_bytes": len(payload)}

    return files


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--update-manifest",
        action="store_true",
        help="rewrite the manifest's volatile fields from what was fetched",
    )
    args = parser.parse_args(argv)

    files = fetch_respiratory_modules(DEST)
    print(f"fetched {len(files)} files from {LIBRARY_REPO}@{LIBRARY_COMMIT[:7]}")

    if not MANIFEST.exists():
        print(f"no manifest at {MANIFEST}; writing volatile fields only")
        MANIFEST.write_text(
            json.dumps(
                {
                    "library_repo": LIBRARY_REPO,
                    "library_commit": LIBRARY_COMMIT,
                    "source_base_url": RAW_BASE,
                    "retrieved_utc": dt.datetime.now(dt.UTC).strftime(
                        "%Y-%m-%dT%H:%M:%SZ"
                    ),
                    "files": files,
                },
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )
        return 0

    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    recorded = manifest.get("files", {})
    drifted = [
        name
        for name, entry in files.items()
        if name in recorded and recorded[name]["sha256"] != entry["sha256"]
    ]
    missing = sorted(set(recorded) - set(files))

    if args.update_manifest:
        manifest["files"] = files
        manifest["library_commit"] = LIBRARY_COMMIT
        manifest["source_base_url"] = RAW_BASE
        manifest["retrieved_utc"] = dt.datetime.now(dt.UTC).strftime(
            "%Y-%m-%dT%H:%M:%SZ"
        )
        MANIFEST.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        print(f"manifest updated with {len(files)} files")
        return 0

    if drifted or missing:
        for name in drifted:
            print(
                f"DRIFT {name}: {recorded[name]['sha256']} -> {files[name]['sha256']}"
            )
        for name in missing:
            print(f"MISSING {name}: in the manifest but not fetched")
        return 1

    print(f"all {len(files)} files match the manifest")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
