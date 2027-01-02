"""The queryable surface over the committed collection.

Every read goes through here, and every read verifies the digest of the file
it reads before returning anything. That is the point of the provenance
manifest: a query that silently answered from a file which had been edited
would make the manifest decorative.
"""

from __future__ import annotations

import json
from functools import lru_cache
from typing import Any

from backend.data.provenance.manifest import source, verify
from backend.data.registry.collection import by_symbol

__all__ = [
    "expression",
    "expression_in",
    "protein",
    "provenance_of",
    "tissues",
    "top_tissue",
]


@lru_cache(maxsize=4)
def _load(key: str) -> list[dict[str, Any]]:
    """One recorded file, after its digest has been checked."""
    verify(key)
    parsed: list[dict[str, Any]] = json.loads(
        source(key).file.read_text(encoding="utf-8")
    )
    return parsed


def protein(symbol: str) -> dict[str, Any]:
    """The reviewed protein record for one curated symbol."""
    by_symbol(symbol)
    for record in _load("uniprot_proteins"):
        if record["symbol"] == symbol:
            return dict(record)
    raise KeyError(f"no protein record for {symbol!r}")


def expression(symbol: str) -> list[dict[str, Any]]:
    """Median expression across every sampled tissue, for one symbol."""
    by_symbol(symbol)
    found = [
        dict(record)
        for record in _load("gtex_median_expression")
        if record["symbol"] == symbol
    ]
    if not found:
        raise KeyError(f"no expression records for {symbol!r}")
    return found


def expression_in(symbol: str, tissue: str) -> float:
    """The median in one tissue, refused by name if that tissue is unsampled."""
    for record in expression(symbol):
        if record["tissue"] == tissue:
            return float(record["median"])
    raise KeyError(f"{symbol!r} has no record for tissue {tissue!r}")


def top_tissue(symbol: str) -> tuple[str, float]:
    """The tissue with the highest median, and that median.

    Ties are broken by tissue name so the answer is stable; a tie at the top
    would itself be reported by `tissue_specificity`, whose fold-change
    would be one.
    """
    ranked = sorted(
        expression(symbol), key=lambda r: (-float(r["median"]), r["tissue"])
    )
    return str(ranked[0]["tissue"]), float(ranked[0]["median"])


@lru_cache(maxsize=1)
def tissues() -> tuple[str, ...]:
    """Every tissue the transcriptomic release samples."""
    return tuple(
        sorted({str(record["tissue"]) for record in _load("gtex_median_expression")})
    )


def provenance_of(key: str) -> dict[str, str]:
    """Where one modality came from: the complete record, for a reader.

    This is what "queryable with complete sample provenance" means here: no
    value can be read out of this package without its source, release,
    query, retrieval time, digest, licence and citation being available
    beside it.
    """
    record = source(key)
    return {
        "citation": record.citation,
        "dataset": record.dataset,
        "endpoint": record.endpoint,
        "licence": record.licence,
        "modality": record.modality,
        "query": record.query,
        "retrieved_at": record.retrieved_at,
        "sha256": record.sha256,
        "source": record.source,
    }
