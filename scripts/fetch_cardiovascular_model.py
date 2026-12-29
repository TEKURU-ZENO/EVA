"""Fetch the pinned cardiovascular SBML reference from BioModels.

The companion of `fetch_reference_model.py`, for the second reference. Kept
separate rather than parameterised: that script's `--update-manifest` writes
the glucose manifest's volatile fields, and the glucose reproduction claim
rests on it. A shared script would put the validated reference one wrong
flag away from being rewritten.

    uv run python scripts/fetch_cardiovascular_model.py            # fetch + verify
    uv run python scripts/fetch_cardiovascular_model.py --update-manifest

This reference is NON_CURATED in BioModels: nobody has certified that the
encoding reproduces the paper. See the manifest's `curation_status` and
`solver_sensitivity` before citing it for anything.
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import sys
import urllib.parse
import urllib.request
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))

from backend.simulation.standards.sbml_reference import (  # noqa: E402
    ReferenceDrift,
    sha256_of,
    verify_checksum,
)

BIOMODELS_ID = "MODEL2202160001"
REMOTE_FILENAME = "CVS model flat.xml"
LOCAL_FILENAME = "MODEL2202160001_flat.xml"
SOURCE_URL = (
    f"https://www.ebi.ac.uk/biomodels/model/download/{BIOMODELS_ID}?"
    + urllib.parse.urlencode({"filename": REMOTE_FILENAME})
)
VOLATILE_FIELDS = ("sha256", "size_bytes", "retrieved_utc", "source_url")


def fetch_cardiovascular_model(dest_dir: Path) -> Path:
    """Download the flattened reference SBML into `dest_dir`."""
    dest_dir = Path(dest_dir)
    dest_dir.mkdir(parents=True, exist_ok=True)
    destination = dest_dir / LOCAL_FILENAME

    with urllib.request.urlopen(SOURCE_URL, timeout=300) as response:
        payload = response.read()

    if not payload.lstrip().startswith(b"<?xml"):
        raise RuntimeError(
            f"{SOURCE_URL} did not return XML; refusing to write "
            f"{destination.name}. First bytes: {payload[:80]!r}"
        )

    destination.write_bytes(payload)
    return destination


def _update_manifest(manifest_path: Path, model_path: Path) -> None:
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["sha256"] = sha256_of(model_path)
    manifest["size_bytes"] = model_path.stat().st_size
    manifest["retrieved_utc"] = (
        dt.datetime.now(dt.UTC).replace(microsecond=0).isoformat()
    ).replace("+00:00", "Z")
    manifest["source_url"] = SOURCE_URL
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--dest",
        type=Path,
        default=REPO_ROOT / "models" / "published" / "cardiovascular",
        help="directory to write the model into",
    )
    parser.add_argument(
        "--update-manifest",
        action="store_true",
        help=f"rewrite the manifest's volatile fields {VOLATILE_FIELDS}",
    )
    args = parser.parse_args()

    model_path = fetch_cardiovascular_model(args.dest)
    manifest_path = args.dest / "manifest.json"
    print(f"wrote {model_path} ({model_path.stat().st_size} bytes)")

    if not manifest_path.exists():
        print(f"no manifest at {manifest_path}; write one before using the model")
        print(f"sha256: {sha256_of(model_path)}")
        return 0

    if args.update_manifest:
        _update_manifest(manifest_path, model_path)
        print(f"updated {manifest_path} volatile fields")
        print("REVALIDATE: any claim citing this reference is void until it reruns")
        return 0

    try:
        verify_checksum(model_path, manifest_path)
    except ReferenceDrift as drift:
        print(f"DRIFT: {drift}", file=sys.stderr)
        return 1

    print("checksum matches the pinned manifest")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
