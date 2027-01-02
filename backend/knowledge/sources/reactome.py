"""Reactome: complexes, reactions, pathways, processes and the literature.

Reuses WP-11's HTTP client, so retries, the https refusal and the generic
user agent are the same here as there.

**Every Reactome mapping endpoint answers "nothing found" with an HTTP
404**, not with an empty list -- pathways, reactions and complexes alike.
MYH7 is the real case in this collection: beta myosin heavy chain is in no
curated Reactome pathway, and both of its mapping endpoints 404.

That is the exact opposite of GTEx's convention, and the contrast is worth
stating because between them they cover both ways a lookup can go wrong.
GTEx answers "nothing" with a 200 and an empty body, which is silent and
quietly corrupts a naive pipeline's data. Reactome answers the same
condition with a 404, which is loud and breaks a naive pipeline's run. Two
databases, one condition, opposite conventions; neither is guessable from
the other, and a protein genuinely absent from every curated pathway is an
ordinary fact about the protein rather than a failed request.

`isInferred` is the field that matters for confidence. Reactome marks an
event as inferred when it was projected electronically from another
species, as against curated by a human against the literature. The two are
not the same warrant and the graph does not record them as the same.
"""

from __future__ import annotations

import urllib.error
from typing import Any

from backend.data.ingestion.client import fetch_json
from backend.knowledge.ontology import Confidence

__all__ = [
    "CITATION",
    "LICENCE",
    "NOT_FOUND",
    "SERVICE",
    "SPECIES",
    "confidence_of",
    "fetch_complexes",
    "fetch_detail",
    "fetch_participants",
    "fetch_pathways",
    "fetch_reactions",
]

SERVICE = "https://reactome.org/ContentService"
SPECIES = "9606"

#: How the complexes endpoint says "none", unlike its siblings.
NOT_FOUND = 404

LICENCE = (
    "CC0 1.0 Universal (public domain dedication) for the data, per "
    "Reactome's licence agreement; its illustrations and branding are CC BY "
    "4.0 and its software is Apache 2.0, neither of which is redistributed "
    "here. Reactome's download page still carries an older CC BY 3.0 "
    "reference, which the licence agreement supersedes. CC0 asks for no "
    "attribution; the citation below is recorded as courtesy, not as a "
    "condition."
)

CITATION = (
    "Milacic M, et al. The Reactome Pathway Knowledgebase. Nucleic Acids "
    "Research. https://reactome.org/ -- licence agreement at "
    "https://reactome.org/pages/about/license-agreement/"
)


def confidence_of(entry: dict[str, Any]) -> Confidence:
    """Curated or inferred, as Reactome itself marks it."""
    return Confidence.INFERRED if entry.get("isInferred") else Confidence.CURATED


def _mapping(accession: str, kind: str) -> list[dict[str, Any]]:
    """One mapping endpoint, with its 404 read as "none" rather than raised."""
    try:
        payload = fetch_json(
            f"{SERVICE}/data/mapping/UniProt/{accession}/{kind}", {"species": SPECIES}
        )
    except urllib.error.HTTPError as problem:
        if problem.code == NOT_FOUND:
            return []
        raise
    return [dict(one) for one in payload] if isinstance(payload, list) else []


def fetch_pathways(accession: str) -> list[dict[str, Any]]:
    """Every human pathway this protein takes part in."""
    return _mapping(accession, "pathways")


def fetch_reactions(accession: str) -> list[dict[str, Any]]:
    """Every human reaction this protein takes part in."""
    return _mapping(accession, "reactions")


def fetch_complexes(accession: str) -> list[dict[str, Any]]:
    """Every human complex this protein is a subunit of.

    A 404 here means "in no complex", as on every Reactome mapping
    endpoint; see this module's note.
    """
    try:
        payload = fetch_json(f"{SERVICE}/data/complexes/UniProt/{accession}", {})
    except urllib.error.HTTPError as problem:
        if problem.code == NOT_FOUND:
            return []
        raise
    if not isinstance(payload, list):
        return []
    return [
        dict(one)
        for one in payload
        if str(one.get("speciesName", "Homo sapiens")) == "Homo sapiens"
    ]


def fetch_detail(stable_id: str) -> dict[str, Any]:
    """One event in full: its GO process, its literature, its children."""
    payload = fetch_json(f"{SERVICE}/data/query/{stable_id}", {})
    if not isinstance(payload, dict):
        raise LookupError(f"Reactome returned no record for {stable_id!r}")
    return dict(payload)


def fetch_participants(stable_id: str) -> list[str]:
    """The Ensembl gene identifiers participating in one pathway.

    Reactome's participants carry reference entities, and for a protein the
    reference includes its Ensembl gene directly -- so a pathway's gene
    membership needs no round trip through UniProt.

    The identifiers come back **unversioned** (`ENSG00000106633`), which is
    the form GTEx's expression endpoint silently rejects. They have to be
    resolved to a versioned identifier for the release being queried; see
    `backend.data.ingestion.gtex.resolve_many`.
    """
    try:
        payload = fetch_json(f"{SERVICE}/data/participants/{stable_id}", {})
    except urllib.error.HTTPError as problem:
        if problem.code == NOT_FOUND:
            return []
        raise
    if not isinstance(payload, list):
        return []
    found: set[str] = set()
    for entry in payload:
        for reference in entry.get("refEntities") or []:
            identifier = str(reference.get("identifier") or "")
            if identifier.startswith("ENSG"):
                found.add(identifier)
    return sorted(found)
