"""Fetch the gene-by-tissue expression matrix WP-13's benchmark runs on.

**Why a second, larger transcriptomic file.** WP-11's curated collection is
twenty-nine molecules, chosen because each is the correlate of something EVA
models. That is the right shape for a reference collection and the wrong
shape for a benchmark: twenty-nine rows cannot support a held-out split
whose result means anything. So the benchmark gets its own matrix, and the
curated collection stays what it was built to be.

The gene set is derived rather than chosen: **every human gene participating
in any Reactome pathway that any of the twenty-nine curated molecules takes
part in.** That keeps it reproducible and tied to WP-12's graph -- no
arbitrary cutoff, no hand-picking -- while staying within the curation
principle WP-11 states, because the molecules still determine which
pathways, and the pathways determine which genes.

Both identifier hazards appear here at once. Reactome gives participants as
unversioned Ensembl accessions; GTEx's expression endpoint needs versioned
ones and answers a mismatch with an empty result and an HTTP 200. The
resolution step exists for exactly that, and a gene the release has retired
is reported rather than silently dropped.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from backend.data.ingestion import gtex
from backend.data.provenance.manifest import (
    REFERENCE_ROOT,
    SourceRecord,
    digest_of,
    records,
    source,
    verify,
    write_manifest,
)
from backend.knowledge.sources.reactome import fetch_participants

MATRIX_PATH = REFERENCE_ROOT / "gtex" / "pathway_gene_matrix.json"
MEMBERSHIP_PATH = REFERENCE_ROOT / "reactome" / "pathway_genes.json"

#: Genes per request. Each contributes one row per tissue and a page holds
#: 2000 rows, so this fills a page without overflowing it.
GENES_PER_EXPRESSION_REQUEST = 35
IDS_PER_RESOLVE_REQUEST = 200

NOTE = (
    "The curated biological reference collection for EVA (WP-11), the "
    "Reactome layer of its knowledge graph (WP-12), and the gene-by-tissue "
    "expression matrix its multi-omics benchmark runs on (WP-13). "
    "Open-access summary data only. Each entry records the release it came "
    "from, because the sources ask a redistributor to say which data it "
    "carries."
)


def _write(path: Path, payload: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(payload, indent=1, sort_keys=True) + "\n", encoding="utf-8"
    )


def _chunks(items: list[str], size: int) -> list[list[str]]:
    return [items[at : at + size] for at in range(0, len(items), size)]


def _fetch() -> tuple[dict[str, Any], dict[str, list[str]]]:
    detail = json.loads(
        source("reactome_pathway_detail").file.read_text(encoding="utf-8")
    )
    pathways = sorted(detail)
    print(f"pathways: {len(pathways)}", flush=True)

    membership: dict[str, list[str]] = {}
    for index, stable_id in enumerate(pathways, start=1):
        for gene in fetch_participants(stable_id):
            membership.setdefault(gene, []).append(stable_id)
        if index % 25 == 0:
            print(f"  {index}/{len(pathways)} -> {len(membership)} genes", flush=True)
        time.sleep(0.12)
    membership = {gene: sorted(set(at)) for gene, at in sorted(membership.items())}
    print(f"distinct Ensembl genes: {len(membership)}", flush=True)

    resolved: dict[str, str] = {}
    for chunk in _chunks(sorted(membership), IDS_PER_RESOLVE_REQUEST):
        resolved.update(gtex.resolve_many(chunk))
        time.sleep(0.2)
    unresolved = sorted(set(membership) - set(resolved))
    print(
        f"resolved {len(resolved)}; {len(unresolved)} not in {gtex.DATASET}", flush=True
    )

    medians: dict[str, dict[str, float]] = {}
    units: set[str] = set()
    versioned = sorted(resolved.values())
    for index, chunk in enumerate(
        _chunks(versioned, GENES_PER_EXPRESSION_REQUEST), start=1
    ):
        for row in gtex.fetch_medians_many(chunk):
            medians.setdefault(str(row["gencodeId"]), {})[
                str(row["tissueSiteDetailId"])
            ] = float(row["median"])
            units.add(str(row.get("unit", "TPM")))
        print(f"  expression batch {index}: {len(medians)} genes", flush=True)
        time.sleep(0.2)

    tissues = sorted({one for rows in medians.values() for one in rows})
    genes = sorted(gene for gene in membership if resolved.get(gene) in medians)
    matrix = {
        "unit": sorted(units)[0] if units else "TPM",
        "dataset": gtex.DATASET,
        "gencode_version": gtex.GENCODE_VERSION,
        "tissues": tissues,
        "genes": genes,
        "gencode_ids": {gene: resolved[gene] for gene in genes},
        "unresolved": unresolved,
        "median_tpm": [
            [medians[resolved[gene]].get(tissue) for tissue in tissues]
            for gene in genes
        ],
    }
    return matrix, membership


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="fetch and write")
    parser.add_argument("--verify", action="store_true", help="re-digest, offline")
    arguments = parser.parse_args()

    keys = ("gtex_pathway_gene_matrix", "reactome_pathway_genes")
    if arguments.verify:
        for key in keys:
            print(f"{key}: matches {verify(key)[:12]}")
        return 0
    if not arguments.write:
        parser.print_help()
        return 2

    matrix, membership = _fetch()
    _write(MATRIX_PATH, matrix)
    _write(MEMBERSHIP_PATH, membership)
    retrieved = datetime.now(UTC).isoformat(timespec="seconds")
    written = [
        SourceRecord(
            key="gtex_pathway_gene_matrix",
            modality="transcriptomics",
            source="GTEx Portal (open access)",
            dataset=gtex.DATASET,
            path=str(MATRIX_PATH).replace("\\", "/"),
            endpoint=gtex.EXPRESSION_ENDPOINT,
            query=(
                f"gencodeId=<resolved from GENCODE {gtex.GENCODE_VERSION}>, "
                f"datasetId={gtex.DATASET}, batched"
            ),
            retrieved_at=retrieved,
            sha256=digest_of(MATRIX_PATH),
            records=len(matrix["genes"]),
            licence=gtex.LICENCE,
            citation=gtex.CITATION,
        ),
        SourceRecord(
            key="reactome_pathway_genes",
            modality="molecular interactions",
            source="Reactome (ContentService)",
            dataset="Reactome current release",
            path=str(MEMBERSHIP_PATH).replace("\\", "/"),
            endpoint="https://reactome.org/ContentService/data/participants",
            query="data/participants/<stId>, Ensembl gene references only",
            retrieved_at=retrieved,
            sha256=digest_of(MEMBERSHIP_PATH),
            records=len(membership),
            licence=source("reactome_pathway_detail").licence,
            citation=source("reactome_pathway_detail").citation,
        ),
    ]
    carried = [one for key, one in records().items() if key not in keys]
    write_manifest([*written, *carried], note=NOTE)
    genes = matrix["genes"]
    tissues = matrix["tissues"]
    assert isinstance(genes, list) and isinstance(tissues, list)
    print(f"wrote {MATRIX_PATH} ({len(genes)} genes x {len(tissues)} tissues)")
    print(f"wrote {MEMBERSHIP_PATH} ({len(membership)} genes)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
