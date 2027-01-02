"""What was fetched, from where, when, and under which licence.

The same discipline `models/published/*/manifest.json` applies to the pinned
SBML deposits, applied to fetched data: every file carries a SHA-256 digest,
the exact request that produced it, the release of the source it came from,
and the licence under which it may be redistributed. A digest that no longer
matches is refused rather than warned about.

**Why the licence is a field and not a README line.** Both sources here may
be redistributed and neither may be redistributed silently. UniProt is
CC BY 4.0 and asks that the copyright statement travel with each copy. The
GTEx Portal's open-access data may be used with acknowledgement, and its
redistribution terms ask that a redistributor either carry the current
release or say conspicuously that it does not. Recording the release in the
manifest is how the second condition is met, and it is why `dataset` is
required rather than optional.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import asdict, dataclass
from functools import lru_cache
from pathlib import Path

__all__ = [
    "MANIFEST_PATH",
    "REFERENCE_ROOT",
    "ProvenanceDrift",
    "SourceRecord",
    "digest_of",
    "load_manifest",
    "records",
    "source",
    "verify",
    "write_manifest",
]

REFERENCE_ROOT = Path("data/reference")
MANIFEST_PATH = REFERENCE_ROOT / "manifest.json"


class ProvenanceDrift(RuntimeError):
    """A committed file no longer matches the digest recorded for it."""


@dataclass(frozen=True)
class SourceRecord:
    """One fetched file and everything needed to account for it."""

    key: str
    modality: str
    source: str
    dataset: str
    path: str
    endpoint: str
    query: str
    retrieved_at: str
    sha256: str
    records: int
    licence: str
    citation: str

    @property
    def file(self) -> Path:
        return Path(self.path)


def digest_of(path: Path) -> str:
    """The SHA-256 of a file, as hex."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


@lru_cache(maxsize=1)
def load_manifest() -> dict[str, object]:
    """The committed manifest."""
    if not MANIFEST_PATH.exists():
        raise FileNotFoundError(
            f"{MANIFEST_PATH} is missing; run "
            "`python scripts/fetch_biological_data.py --write`"
        )
    parsed: dict[str, object] = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    return parsed


@lru_cache(maxsize=1)
def records() -> dict[str, SourceRecord]:
    """Every recorded source, keyed as the manifest keys it."""
    stored = load_manifest()["sources"]
    assert isinstance(stored, dict)
    return {key: SourceRecord(**value) for key, value in stored.items()}


def source(key: str) -> SourceRecord:
    """One source, refused by name if it was never recorded."""
    every = records()
    if key not in every:
        raise KeyError(f"{key!r} is not a recorded source; have {sorted(every)}")
    return every[key]


def verify(key: str) -> str:
    """Re-digest one recorded file, refusing any difference."""
    record = source(key)
    if not record.file.exists():
        raise ProvenanceDrift(f"{key}: {record.path} is recorded and missing")
    found = digest_of(record.file)
    if found != record.sha256:
        raise ProvenanceDrift(
            f"{key}: {record.path} digests {found[:12]}, "
            f"the manifest records {record.sha256[:12]}"
        )
    return found


def write_manifest(entries: list[SourceRecord], *, note: str) -> None:
    """Write the manifest, merging these sources into whatever is recorded.

    Each fetch script owns its own keys and knows nothing about the others:
    WP-11 writes the two data modalities, WP-12 writes the Reactome files.
    A write that replaced the whole sources map would therefore delete
    whichever modality was fetched least recently, silently, and the loss
    would surface only as a digest check for a file the manifest no longer
    mentioned. So sources this call does not name are carried forward, and
    sources it does name replace their previous entry.
    """
    MANIFEST_PATH.parent.mkdir(parents=True, exist_ok=True)
    merged: dict[str, dict[str, object]] = {}
    if MANIFEST_PATH.exists():
        stored = json.loads(MANIFEST_PATH.read_text(encoding="utf-8")).get("sources")
        if isinstance(stored, dict):
            merged.update(stored)
    merged.update({record.key: asdict(record) for record in entries})
    payload = {
        "note": note,
        "sources": dict(sorted(merged.items())),
    }
    MANIFEST_PATH.write_text(
        json.dumps(payload, indent=1, sort_keys=True) + "\n", encoding="utf-8"
    )
