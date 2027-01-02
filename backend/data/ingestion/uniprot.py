"""UniProt: reviewed human protein entries for the curated collection.

One request per symbol, restricted to reviewed (Swiss-Prot) human entries,
asking only for the fields the collection needs. The search is
`gene_exact`, not `gene`, because `gene` matches synonyms and would return
an entry for a different protein that happens to list the symbol as an
alias.

UniProt answers a query that matches nothing with an empty result set and an
HTTP 200, so every caller here checks the result and none treats a
successful request as a successful lookup.
"""

from __future__ import annotations

from typing import Any

from backend.data.ingestion.client import fetch_json

__all__ = ["CITATION", "ENDPOINT", "FIELDS", "LICENCE", "fetch_protein"]

ENDPOINT = "https://rest.uniprot.org/uniprotkb/search"

FIELDS = "accession,id,gene_primary,protein_name,length,mass,xref_ensembl"

LICENCE = (
    "CC BY 4.0 (UniProt terms of use). The databases may be copied and "
    "redistributed provided the copyright statement travels with each copy, "
    "which is what this manifest entry is for."
)

CITATION = (
    "The UniProt Consortium. UniProt: the Universal Protein Knowledgebase in "
    "2025. Nucleic Acids Research. https://www.uniprot.org/"
)


def fetch_protein(symbol: str) -> dict[str, Any]:
    """The reviewed human entry whose primary gene name is exactly `symbol`.

    Refuses rather than guesses when nothing matches, because an absent
    reviewed entry is a fact about the collection and not a transient
    failure to paper over.
    """
    payload = fetch_json(
        ENDPOINT,
        {
            "query": f"gene_exact:{symbol} AND organism_id:9606 AND reviewed:true",
            "fields": FIELDS,
            "format": "json",
            "size": 5,
        },
    )
    for hit in payload.get("results", []):
        names = {gene.get("geneName", {}).get("value") for gene in hit.get("genes", [])}
        if symbol in names:
            return dict(hit)
    raise LookupError(f"UniProt has no reviewed human entry named {symbol!r}")
