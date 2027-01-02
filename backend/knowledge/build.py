"""Assemble the graph from committed files and EVA's own partition.

No network. Every external fact comes from a file whose digest is checked
before it is read, exactly as WP-11's store does, so the graph a test builds
is the graph the fetch produced.

The edges, and what each one rests on:

| edge | source | confidence |
|---|---|---|
| gene encodes protein | UniProt cross-reference | curated |
| gene expressed in tissue | GTEx median, the value carried | measured |
| protein part of complex | Reactome | curated |
| protein participates in reaction | Reactome | curated or inferred |
| protein participates in pathway | Reactome | curated or inferred |
| pathway annotated with process | Reactome onto GO | curated |
| pathway supported by evidence | Reactome onto PubMed | curated |
| tissue part of organ | this project's curation | asserted |
| organ performs function | EVA's module contract | declared |

**Only one of those nine is this project's own assertion**, and it is
marked: the step from a GTEx tissue to an EVA organ. Everything below it
comes from a database and everything above it from EVA's own declarations.
That is deliberate -- the join between the data and the simulation is the
claim most worth being able to find and argue with.

An expression edge is written only where the median is above zero. A
measurement of zero is not expression, and an `expressed_in` edge asserting
it would be false; the count of such absences is reported by
`build_report` rather than dropped quietly.
"""

from __future__ import annotations

import json
from functools import lru_cache
from typing import Any

from backend.data import store
from backend.data.provenance.manifest import source, verify
from backend.data.registry.collection import COLLECTION
from backend.knowledge.graph import Edge, KnowledgeGraph, Node
from backend.knowledge.ontology import (
    BiologicalLevel,
    Confidence,
    RelationshipType,
)
from backend.knowledge.sources import reactome
from backend.knowledge.sources.eva import (
    CANONICAL_MODULE,
    function_nodes,
    organ_key,
    organ_nodes,
    performs_edges,
    regulates_edges,
)

__all__ = ["build_graph", "build_report", "levels_crossed"]

_GTEX = "GTEx v10 median gene expression"
_UNIPROT = "UniProtKB reviewed entry"
_REACTOME = "Reactome ContentService"


@lru_cache(maxsize=8)
def _committed(key: str) -> dict[str, Any]:
    """One Reactome file, after its digest has been checked."""
    verify(key)
    parsed: dict[str, Any] = json.loads(source(key).file.read_text(encoding="utf-8"))
    return parsed


def _confidence(entry: dict[str, Any]) -> Confidence:
    return reactome.confidence_of(entry)


@lru_cache(maxsize=1)
def build_graph() -> KnowledgeGraph:
    """The whole graph, built once."""
    graph = KnowledgeGraph()
    pathways = _committed("reactome_protein_pathways")
    reactions = _committed("reactome_protein_reactions")
    complexes = _committed("reactome_protein_complexes")
    detail = _committed("reactome_pathway_detail")

    # -- EVA's own levels, first: organ and function ---------------------
    for node in (*organ_nodes(), *function_nodes()):
        graph.add_node(node)
    for edge in (*performs_edges(), *regulates_edges()):
        graph.add_edge(edge)

    # -- tissues, from the release itself --------------------------------
    for tissue in store.tissues():
        graph.add_node(
            Node(
                key=f"tissue:{tissue}",
                level=BiologicalLevel.TISSUE,
                label=tissue,
                source=_GTEX,
                identifiers={"gtex_tissue": tissue},
            )
        )

    # -- tissue to organ: this project's curation, and marked as such -----
    for molecule in COLLECTION:
        expected = molecule.expected_tissue
        module = CANONICAL_MODULE.get(molecule.eva_organ)
        if expected is None or module is None:
            continue
        edge = Edge(
            source=f"tissue:{expected}",
            target=organ_key(module),
            relationship=RelationshipType.PART_OF,
            confidence=Confidence.ASSERTED,
            provenance=(
                f"EVA curation: the GTEx tissue {expected} stands for the "
                f"organ {molecule.eva_organ}, modelled canonically by "
                f"{module}"
            ),
        )
        if edge not in set(graph.edges_from(edge.source)):
            graph.add_edge(edge)

    # -- genes and proteins ------------------------------------------------
    for molecule in COLLECTION:
        entry = store.protein(molecule.symbol)
        accession = str(entry["accession"])
        gene = f"gene:{molecule.symbol}"
        graph.add_node(
            Node(
                key=gene,
                level=BiologicalLevel.GENE,
                label=molecule.symbol,
                source=_GTEX,
                identifiers={
                    "symbol": molecule.symbol,
                    "ensembl": str(store.expression(molecule.symbol)[0]["gencode_id"]),
                },
            )
        )
        graph.add_node(
            Node(
                key=f"protein:{accession}",
                level=BiologicalLevel.PROTEIN,
                label=str(entry["protein_name"] or molecule.symbol),
                source=_UNIPROT,
                identifiers={
                    "uniprot": accession,
                    "entry_name": str(entry["entry_name"]),
                },
            )
        )
        graph.add_edge(
            Edge(
                source=gene,
                target=f"protein:{accession}",
                relationship=RelationshipType.ENCODES,
                confidence=Confidence.CURATED,
                provenance=(
                    f"{_UNIPROT} {accession} cross-references Ensembl "
                    f"{', '.join(entry['ensembl_genes'])}"
                ),
            )
        )

    # -- expression, where there is any ------------------------------------
    for molecule in COLLECTION:
        for row in store.expression(molecule.symbol):
            if float(row["median"]) <= 0.0:
                continue
            graph.add_edge(
                Edge(
                    source=f"gene:{molecule.symbol}",
                    target=f"tissue:{row['tissue']}",
                    relationship=RelationshipType.EXPRESSED_IN,
                    confidence=Confidence.MEASURED,
                    provenance=(
                        f"{_GTEX}: {row['median']} {row['unit']} in {row['tissue']}"
                    ),
                )
            )

    # -- Reactome: complexes, reactions, pathways ---------------------------
    for accession, rows in sorted(complexes.items()):
        for one in rows:
            key = f"complex:{one['stId']}"
            if key not in {node.key for node in graph.nodes()}:
                graph.add_node(
                    Node(
                        key=key,
                        level=BiologicalLevel.COMPLEX,
                        label=str(one["displayName"]),
                        source=_REACTOME,
                        identifiers={"reactome": str(one["stId"])},
                    )
                )
            graph.add_edge(
                Edge(
                    source=f"protein:{accession}",
                    target=key,
                    relationship=RelationshipType.PART_OF,
                    confidence=Confidence.CURATED,
                    provenance=(
                        f"{_REACTOME}: {accession} is a subunit of {one['stId']}"
                    ),
                )
            )

    for level, store_of, relation in (
        (BiologicalLevel.REACTION, reactions, RelationshipType.PARTICIPATES_IN),
        (BiologicalLevel.PATHWAY, pathways, RelationshipType.PARTICIPATES_IN),
    ):
        prefix = "reaction" if level is BiologicalLevel.REACTION else "pathway"
        for accession, rows in sorted(store_of.items()):
            for one in rows:
                key = f"{prefix}:{one['stId']}"
                if key not in {node.key for node in graph.nodes()}:
                    graph.add_node(
                        Node(
                            key=key,
                            level=level,
                            label=str(one["displayName"]),
                            source=_REACTOME,
                            identifiers={"reactome": str(one["stId"])},
                        )
                    )
                graph.add_edge(
                    Edge(
                        source=f"protein:{accession}",
                        target=key,
                        relationship=relation,
                        confidence=_confidence(one),
                        provenance=(
                            f"{_REACTOME}: {accession} participates in "
                            f"{one['stId']}"
                            + (", electronically inferred" if one["isInferred"] else "")
                        ),
                    )
                )

    # -- pathway to GO process and to the literature -------------------------
    for stable_id, record in sorted(detail.items()):
        pathway = f"pathway:{stable_id}"
        try:
            graph.node(pathway)
        except KeyError:
            continue
        accession = record.get("go_accession")
        if accession:
            process = f"process:GO:{accession}"
            if process not in {node.key for node in graph.nodes()}:
                graph.add_node(
                    Node(
                        key=process,
                        level=BiologicalLevel.PROCESS,
                        label=str(record.get("go_name") or accession),
                        source="Gene Ontology, via Reactome",
                        identifiers={"go": f"GO:{accession}"},
                    )
                )
            graph.add_edge(
                Edge(
                    source=pathway,
                    target=process,
                    relationship=RelationshipType.ANNOTATED_WITH,
                    confidence=Confidence.CURATED,
                    provenance=f"{_REACTOME}: {stable_id} is annotated GO:{accession}",
                )
            )
        for pubmed in record.get("pubmed", []):
            evidence = f"evidence:pubmed:{pubmed}"
            if evidence not in {node.key for node in graph.nodes()}:
                graph.add_node(
                    Node(
                        key=evidence,
                        level=BiologicalLevel.EVIDENCE,
                        label=f"PubMed {pubmed}",
                        source="PubMed, via Reactome",
                        identifiers={"pubmed": str(pubmed)},
                    )
                )
            graph.add_edge(
                Edge(
                    source=pathway,
                    target=evidence,
                    relationship=RelationshipType.SUPPORTED_BY,
                    confidence=Confidence.CURATED,
                    provenance=(f"{_REACTOME}: {stable_id} cites PubMed {pubmed}"),
                )
            )

    return graph


def levels_crossed(path: list[Edge]) -> tuple[BiologicalLevel, ...]:
    """The levels a path passes through, in order.

    WP-12's acceptance asks that a query follow relationships "across
    multiple biological levels"; this is how a caller checks that it did.
    """
    graph = build_graph()
    if not path:
        return ()
    levels = [graph.node(path[0].source).level]
    for edge in path:
        levels.append(graph.node(edge.target).level)
    return tuple(levels)


def build_report() -> dict[str, object]:
    """What the built graph contains, for the registry and the docs."""
    graph = build_graph()
    silent = sum(
        1
        for molecule in COLLECTION
        for row in store.expression(molecule.symbol)
        if float(row["median"]) <= 0.0
    )
    confidences: dict[str, int] = {}
    relationships: dict[str, int] = {}
    for edge in graph.edges():
        confidences[edge.confidence.value] = (
            confidences.get(edge.confidence.value, 0) + 1
        )
        relationships[edge.relationship.value] = (
            relationships.get(edge.relationship.value, 0) + 1
        )
    return {
        "nodes": len(graph),
        "edges": sum(1 for _ in graph.edges()),
        "levels": {level.value: count for level, count in graph.level_counts().items()},
        "confidence": dict(sorted(confidences.items())),
        "relationships": dict(sorted(relationships.items())),
        "expression_measurements_at_zero": silent,
    }
