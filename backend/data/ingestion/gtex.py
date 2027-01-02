"""GTEx: median gene expression per tissue, for the curated collection.

Two requests per gene, and the first one matters more than it looks.

**The expression endpoint needs a versioned GENCODE identifier, and answers a
wrong version with zero rows and an HTTP 200.** Not an error -- an empty
result. So the identifier has to be resolved from GTEx's own gene endpoint
for the release being queried, and never assumed, carried over from another
source, or pasted from a previous release. A pipeline that joins on a
version suffix from elsewhere silently loses most of its data; see
`backend.data.harmonization`, where that loss is measured.

`gtex_v10` is the current release. Pinning the current one is also how the
Portal's redistribution condition is met: a redistributor carries the
current data or says conspicuously that it does not.
"""

from __future__ import annotations

from typing import Any

from backend.data.ingestion.client import fetch_json

__all__ = [
    "CITATION",
    "DATASET",
    "EXPRESSION_ENDPOINT",
    "GENCODE_VERSION",
    "GENE_ENDPOINT",
    "GENOME_BUILD",
    "LICENCE",
    "fetch_median_expression",
    "fetch_medians_many",
    "resolve_gencode_id",
    "resolve_many",
]

GENE_ENDPOINT = "https://gtexportal.org/api/v2/reference/gene"
EXPRESSION_ENDPOINT = "https://gtexportal.org/api/v2/expression/medianGeneExpression"

DATASET = "gtex_v10"
GENCODE_VERSION = "v39"
GENOME_BUILD = "GRCh38/hg38"

LICENCE = (
    "GTEx Portal open-access data, used with acknowledgement. Only "
    "open-access summary data is taken: median expression per tissue, never "
    "individual-level genotypes or donor metadata, which are protected and "
    "held in dbGaP. The release is recorded so that a redistributor carries "
    "either the current data or a conspicuous statement of which release it "
    "carries."
)

CITATION = (
    "GTEx Consortium. The GTEx Consortium atlas of genetic regulatory "
    "effects across human tissues. Science 2020;369(6509):1318-1330, "
    "doi:10.1126/science.aaz1776. dbGaP accession phs000424. "
    "https://gtexportal.org/"
)


def resolve_gencode_id(symbol: str) -> str:
    """The versioned GENCODE identifier GTEx knows this symbol by.

    Matched on the symbol exactly: the endpoint also returns genes that
    merely mention it.
    """
    payload = fetch_json(
        GENE_ENDPOINT,
        {
            "geneId": symbol,
            "gencodeVersion": GENCODE_VERSION,
            "genomeBuild": GENOME_BUILD,
        },
    )
    for hit in payload.get("data", []):
        if str(hit.get("geneSymbol", "")).upper() == symbol.upper():
            return str(hit["gencodeId"])
    raise LookupError(f"GTEx has no gene named {symbol!r} in GENCODE {GENCODE_VERSION}")


def fetch_median_expression(gencode_id: str) -> list[dict[str, Any]]:
    """Median TPM per tissue for one versioned identifier.

    An empty result means the identifier does not match the release, not
    that the gene is unexpressed, so it is refused rather than returned as
    an absence of expression.
    """
    payload = fetch_json(
        EXPRESSION_ENDPOINT,
        {"gencodeId": gencode_id, "datasetId": DATASET, "itemsPerPage": 100},
    )
    rows = payload.get("data", [])
    if not rows:
        raise LookupError(
            f"{DATASET} returned no rows for {gencode_id!r}. The endpoint "
            "answers a version mismatch with an empty result and an HTTP "
            "200, so this is most likely a GENCODE version that the release "
            "does not carry, not a gene that is silent in every tissue."
        )
    return [dict(row) for row in rows]


#: Rows per request. The endpoint caps a page at 2000, and each gene
#: contributes one row per tissue, so this many genes fill a page.
ROWS_PER_PAGE = 2000


def resolve_many(identifiers: list[str]) -> dict[str, str]:
    """Unversioned Ensembl identifiers to the versioned ones GTEx knows.

    Batched: the endpoint accepts a repeated `geneId`, so a few hundred
    genes cost one request rather than one each. An identifier the release
    does not carry is simply absent from the result, which is a fact about
    the gene and is reported by the caller rather than raised here -- a
    batch of several hundred should not fail because one gene was retired.
    """
    if not identifiers:
        return {}
    payload = fetch_json(
        GENE_ENDPOINT,
        {
            "geneId": sorted(set(identifiers)),
            "gencodeVersion": GENCODE_VERSION,
            "genomeBuild": GENOME_BUILD,
            "itemsPerPage": ROWS_PER_PAGE,
        },
    )
    found: dict[str, str] = {}
    for row in payload.get("data", []):
        versioned = str(row.get("gencodeId", ""))
        if versioned:
            found[versioned.split(".", 1)[0]] = versioned
    return found


def fetch_medians_many(gencode_ids: list[str]) -> list[dict[str, Any]]:
    """Median TPM per tissue for several versioned identifiers at once.

    As with one gene, an empty result means the identifiers do not match
    the release rather than that the genes are silent, so it is refused.
    """
    if not gencode_ids:
        return []
    payload = fetch_json(
        EXPRESSION_ENDPOINT,
        {
            "gencodeId": sorted(set(gencode_ids)),
            "datasetId": DATASET,
            "itemsPerPage": ROWS_PER_PAGE,
        },
    )
    rows = payload.get("data", [])
    if not rows:
        raise LookupError(
            f"{DATASET} returned no rows for {len(gencode_ids)} identifiers. "
            "The endpoint answers a version mismatch with an empty result "
            "and an HTTP 200, so this is most likely a GENCODE version the "
            "release does not carry."
        )
    return [dict(row) for row in rows]
