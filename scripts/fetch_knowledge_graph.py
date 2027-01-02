"""Fetch the Reactome layer of the knowledge graph, or verify it.

The same discipline as `fetch_biological_data.py`: fetch once, normalise,
sort, digest, record the provenance, and let everything downstream read
committed files so that tests touch no network.

Four files. Three map each curated protein onto the complexes, reactions
and pathways Reactome places it in. The fourth holds one record per
distinct pathway: its GO biological process and its literature references,
which is where a path's ultimate source comes from -- a PubMed identifier,
not merely the name of a database.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from backend.data.provenance.manifest import (
    REFERENCE_ROOT,
    SourceRecord,
    digest_of,
    source,
    verify,
    write_manifest,
)
from backend.data.registry.collection import symbols
from backend.data.store import protein
from backend.knowledge.sources import reactome

REACTOME_ROOT = REFERENCE_ROOT / "reactome"
PATHS = {
    "reactome_protein_pathways": REACTOME_ROOT / "protein_pathways.json",
    "reactome_protein_reactions": REACTOME_ROOT / "protein_reactions.json",
    "reactome_protein_complexes": REACTOME_ROOT / "protein_complexes.json",
    "reactome_pathway_detail": REACTOME_ROOT / "pathway_detail.json",
}

NOTE = (
    "The curated biological reference collection for EVA (WP-11) and the "
    "Reactome layer of its knowledge graph (WP-12). Open-access summary "
    "data only. Each entry records the release it came from, because the "
    "sources ask a redistributor to say which data it carries."
)


def _write(path: Path, payload: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(payload, indent=1, sort_keys=True) + "\n", encoding="utf-8"
    )


def _event(entry: dict[str, Any]) -> dict[str, Any]:
    """Keep only what the graph needs, so the files stay readable."""
    return {
        "stId": str(entry["stId"]),
        "displayName": str(entry.get("displayName", "")),
        "isInferred": bool(entry.get("isInferred", False)),
        "isInDisease": bool(entry.get("isInDisease", False)),
        "schemaClass": str(entry.get("schemaClass", "")),
    }


def _complex(entry: dict[str, Any]) -> dict[str, Any]:
    return {
        "stId": str(entry.get("stId") or f"dbId:{entry['dbId']}"),
        "displayName": str(entry.get("displayName", "")),
        "inDisease": bool(entry.get("inDisease", False)),
        "schemaClass": str(entry.get("schemaClass", "")),
    }


def _fetch_all() -> dict[str, Any]:
    pathways: dict[str, list[dict[str, Any]]] = {}
    reactions: dict[str, list[dict[str, Any]]] = {}
    complexes: dict[str, list[dict[str, Any]]] = {}
    for symbol in symbols():
        accession = str(protein(symbol)["accession"])
        pathways[accession] = sorted(
            (_event(one) for one in reactome.fetch_pathways(accession)),
            key=lambda one: one["stId"],
        )
        reactions[accession] = sorted(
            (_event(one) for one in reactome.fetch_reactions(accession)),
            key=lambda one: one["stId"],
        )
        complexes[accession] = sorted(
            (_complex(one) for one in reactome.fetch_complexes(accession)),
            key=lambda one: one["stId"],
        )
        print(
            f"  {symbol:8s} {accession:8s} "
            f"{len(pathways[accession]):3d} pathways "
            f"{len(reactions[accession]):3d} reactions "
            f"{len(complexes[accession]):3d} complexes",
            flush=True,
        )
        time.sleep(0.2)

    distinct = sorted({one["stId"] for rows in pathways.values() for one in rows})
    print(f"  fetching detail for {len(distinct)} distinct pathways", flush=True)
    detail: dict[str, dict[str, Any]] = {}
    for index, stable_id in enumerate(distinct, start=1):
        record = reactome.fetch_detail(stable_id)
        process = record.get("goBiologicalProcess") or {}
        literature = record.get("literatureReference") or []
        detail[stable_id] = {
            "displayName": str(record.get("displayName", "")),
            "isInferred": bool(record.get("isInferred", False)),
            "go_accession": str(process.get("accession", "")) or None,
            "go_name": str(process.get("displayName", "")) or None,
            "pubmed": sorted(
                {
                    str(one["pubMedIdentifier"])
                    for one in literature
                    if one.get("pubMedIdentifier")
                }
            ),
        }
        if index % 25 == 0:
            print(f"    {index}/{len(distinct)}", flush=True)
        time.sleep(0.15)
    return {
        "reactome_protein_pathways": dict(sorted(pathways.items())),
        "reactome_protein_reactions": dict(sorted(reactions.items())),
        "reactome_protein_complexes": dict(sorted(complexes.items())),
        "reactome_pathway_detail": dict(sorted(detail.items())),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="fetch and write")
    parser.add_argument("--verify", action="store_true", help="re-digest, offline")
    arguments = parser.parse_args()

    if arguments.verify:
        for key in PATHS:
            print(f"{key}: matches {verify(key)[:12]}")
        return 0
    if not arguments.write:
        parser.print_help()
        return 2

    fetched = _fetch_all()
    for key, path in PATHS.items():
        _write(path, fetched[key])
    retrieved = datetime.now(UTC).isoformat(timespec="seconds")
    records = [
        SourceRecord(
            key=key,
            modality="molecular interactions",
            source="Reactome (ContentService)",
            dataset="Reactome current release",
            path=str(path).replace("\\", "/"),
            endpoint=reactome.SERVICE,
            query=(
                f"data/mapping/UniProt/<accession>/... and data/query/<stId>, "
                f"species={reactome.SPECIES}"
            ),
            retrieved_at=retrieved,
            sha256=digest_of(path),
            records=len(fetched[key]),
            licence=reactome.LICENCE,
            citation=reactome.CITATION,
        )
        for key, path in PATHS.items()
    ]
    # Carry WP-11's own sources forward untouched.
    write_manifest(
        [*records, source("uniprot_proteins"), source("gtex_median_expression")],
        note=NOTE,
    )
    for key, path in PATHS.items():
        print(f"wrote {path} ({len(fetched[key])} records)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
