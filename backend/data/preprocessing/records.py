"""Source payloads turned into flat, sorted records.

Each source has its own nesting -- UniProt puts the Ensembl gene inside a
property list inside a cross-reference, GTEx returns one row per tissue --
and nothing downstream should have to know either shape. These functions
are the only place that knowledge lives.

**Sorted, because the output is digested.** The manifest records a SHA-256
per file, so a file whose row order or key order varied between two equal
fetches would drift on every run and the digest would stop meaning
anything. Every record here sorts its keys and every collection sorts its
rows.
"""

from __future__ import annotations

from typing import Any

__all__ = ["ExpressionRecord", "ProteinRecord", "expression_records", "protein_record"]

ProteinRecord = dict[str, Any]
ExpressionRecord = dict[str, Any]


def protein_record(symbol: str, payload: dict[str, Any]) -> ProteinRecord:
    """One UniProt entry, flattened.

    The Ensembl genes come from the cross-reference properties, where a
    single entry can name more than one: one protein mapping to two gene
    identifiers is a real case in this collection, not a parsing error, so
    the field is a sorted list rather than a single value.
    """
    ensembl = sorted(
        {
            str(prop["value"])
            for reference in payload.get("uniProtKBCrossReferences", [])
            if reference.get("database") == "Ensembl"
            for prop in reference.get("properties", [])
            if prop.get("key") == "GeneId"
        }
    )
    described = payload.get("proteinDescription", {}).get("recommendedName", {})
    return {
        "accession": payload["primaryAccession"],
        "ensembl_genes": ensembl,
        "entry_name": payload.get("uniProtkbId"),
        "length": payload.get("sequence", {}).get("length"),
        "mass": payload.get("sequence", {}).get("molWeight"),
        "protein_name": described.get("fullName", {}).get("value"),
        "symbol": symbol,
    }


def expression_records(
    symbol: str, gencode_id: str, rows: list[dict[str, Any]]
) -> list[ExpressionRecord]:
    """One GTEx gene's medians, one record per tissue, sorted by tissue."""
    flattened = [
        {
            "gencode_id": gencode_id,
            "median": float(row["median"]),
            "symbol": symbol,
            "tissue": str(row["tissueSiteDetailId"]),
            "unit": str(row.get("unit", "TPM")),
        }
        for row in rows
    ]
    return sorted(flattened, key=lambda record: record["tissue"])
