"""Fetch the pinned SBML reference model from BioModels.

Run once to populate `models/published/`. On a repository that already has the
model, the default behaviour is to verify, not to replace: the manifest carries
hand-authored provenance (unit sourcing, organ attribution, recorded
discrepancies) that a blind regeneration would destroy.

    uv run python scripts/fetch_reference_model.py            # fetch + verify
    uv run python scripts/fetch_reference_model.py --update-manifest

`--update-manifest` rewrites only the volatile fields (sha256, size, retrieval
time). Use it when the reference genuinely changed, and revalidate the
equivalence test before trusting the result.
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import sys
import urllib.request
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))

from backend.simulation.standards.sbml_reference import (  # noqa: E402
    ReferenceDrift,
    sha256_of,
    verify_checksum,
)

BIOMODELS_ID = "BIOMD0000000379"
SOURCE_URL = (
    "https://www.ebi.ac.uk/biomodels/model/download/"
    f"{BIOMODELS_ID}?filename={BIOMODELS_ID}_url.xml"
)
VOLATILE_FIELDS = ("sha256", "size_bytes", "retrieved_utc", "source_url")


def fetch_reference_model(dest_dir: Path) -> Path:
    """Download the reference SBML into `dest_dir`; return the written path."""
    dest_dir = Path(dest_dir)
    dest_dir.mkdir(parents=True, exist_ok=True)
    destination = dest_dir / f"{BIOMODELS_ID}.xml"

    with urllib.request.urlopen(SOURCE_URL, timeout=120) as response:  # noqa: S310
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
        dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat()
    ).replace("+00:00", "Z")
    manifest["source_url"] = SOURCE_URL
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--dest",
        type=Path,
        default=REPO_ROOT / "models" / "published",
        help="directory to write the model into",
    )
    parser.add_argument(
        "--update-manifest",
        action="store_true",
        help=f"rewrite the manifest's volatile fields {VOLATILE_FIELDS}",
    )
    args = parser.parse_args()

    model_path = fetch_reference_model(args.dest)
    manifest_path = args.dest / "manifest.json"
    print(f"wrote {model_path} ({model_path.stat().st_size} bytes)")

    if not manifest_path.exists():
        print(f"no manifest at {manifest_path}; write one before using the model")
        print(f"sha256: {sha256_of(model_path)}")
        return 0

    if args.update_manifest:
        _update_manifest(manifest_path, model_path)
        print(f"updated {manifest_path} volatile fields")
        print("REVALIDATE: the equivalence test's claim is void until it reruns")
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
