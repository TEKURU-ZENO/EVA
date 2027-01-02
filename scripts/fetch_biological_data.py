"""Fetch the curated biological reference collection, or verify it.

`--write` fetches both modalities for every curated molecule and writes
them with a provenance manifest. `--verify` re-digests what is committed and
refuses any difference, without touching the network. `--refetch` fetches
again and reports whether the sources still return what was committed,
which is the check that catches a source revising its data under a stable
release name.

Only open-access summary data is taken. No individual-level genotype, no
donor metadata: those are protected, they live in dbGaP behind an access
request, and nothing here asks for them.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from datetime import UTC, datetime
from pathlib import Path

from backend.data.ingestion import gtex, uniprot
from backend.data.preprocessing.records import expression_records, protein_record
from backend.data.provenance.manifest import (
    REFERENCE_ROOT,
    SourceRecord,
    digest_of,
    source,
    verify,
    write_manifest,
)
from backend.data.registry.collection import symbols

PROTEIN_PATH = REFERENCE_ROOT / "uniprot" / "proteins.json"
EXPRESSION_PATH = REFERENCE_ROOT / "gtex" / "median_expression.json"

NOTE = (
    "The curated biological reference collection for EVA (WP-11). Two "
    "modalities, proteomics and transcriptomics, over the molecules EVA "
    "already models mechanistically. Open-access summary data only: no "
    "individual-level genotypes and no donor metadata. Each entry records "
    "the release it came from, because both sources ask a redistributor to "
    "say which data it carries."
)


def _write(path: Path, payload: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(payload, indent=1, sort_keys=True) + "\n", encoding="utf-8"
    )


def _fetch_all() -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    proteins: list[dict[str, object]] = []
    expression: list[dict[str, object]] = []
    for symbol in symbols():
        proteins.append(protein_record(symbol, uniprot.fetch_protein(symbol)))
        gencode_id = gtex.resolve_gencode_id(symbol)
        expression.extend(
            expression_records(
                symbol, gencode_id, gtex.fetch_median_expression(gencode_id)
            )
        )
        print(f"  {symbol:8s} {gencode_id}", flush=True)
        time.sleep(0.3)
    proteins.sort(key=lambda record: str(record["symbol"]))
    expression.sort(key=lambda record: (str(record["symbol"]), str(record["tissue"])))
    return proteins, expression


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="fetch and write")
    parser.add_argument("--verify", action="store_true", help="re-digest, offline")
    parser.add_argument("--refetch", action="store_true", help="fetch and compare")
    arguments = parser.parse_args()

    if arguments.verify:
        for key in ("uniprot_proteins", "gtex_median_expression"):
            print(f"{key}: matches {verify(key)[:12]}")
        return 0

    if arguments.refetch:
        proteins, expression = _fetch_all()
        for key, path, payload in (
            ("uniprot_proteins", PROTEIN_PATH, proteins),
            ("gtex_median_expression", EXPRESSION_PATH, expression),
        ):
            fresh = REFERENCE_ROOT / f".refetch_{path.name}"
            _write(fresh, payload)
            same = digest_of(fresh) == source(key).sha256
            fresh.unlink()
            print(f"{key}: {'unchanged' if same else 'CHANGED AT THE SOURCE'}")
        return 0

    if not arguments.write:
        parser.print_help()
        return 2

    proteins, expression = _fetch_all()
    _write(PROTEIN_PATH, proteins)
    _write(EXPRESSION_PATH, expression)
    retrieved = datetime.now(UTC).isoformat(timespec="seconds")
    write_manifest(
        [
            SourceRecord(
                key="uniprot_proteins",
                modality="proteomics",
                source="UniProtKB (reviewed, Swiss-Prot)",
                dataset="UniProtKB reviewed human entries",
                path=str(PROTEIN_PATH).replace("\\", "/"),
                endpoint=uniprot.ENDPOINT,
                query=(
                    "gene_exact:<symbol> AND organism_id:9606 AND "
                    f"reviewed:true; fields={uniprot.FIELDS}"
                ),
                retrieved_at=retrieved,
                sha256=digest_of(PROTEIN_PATH),
                records=len(proteins),
                licence=uniprot.LICENCE,
                citation=uniprot.CITATION,
            ),
            SourceRecord(
                key="gtex_median_expression",
                modality="transcriptomics",
                source="GTEx Portal (open access)",
                dataset=gtex.DATASET,
                path=str(EXPRESSION_PATH).replace("\\", "/"),
                endpoint=gtex.EXPRESSION_ENDPOINT,
                query=(
                    f"gencodeId=<resolved from GENCODE {gtex.GENCODE_VERSION}>, "
                    f"datasetId={gtex.DATASET}"
                ),
                retrieved_at=retrieved,
                sha256=digest_of(EXPRESSION_PATH),
                records=len(expression),
                licence=gtex.LICENCE,
                citation=gtex.CITATION,
            ),
        ],
        note=NOTE,
    )
    print(f"wrote {PROTEIN_PATH} ({len(proteins)} records)")
    print(f"wrote {EXPRESSION_PATH} ({len(expression)} records)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
