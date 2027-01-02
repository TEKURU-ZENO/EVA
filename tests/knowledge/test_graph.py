"""The graph core: evidence-aware edges, entity resolution, traversal."""

from __future__ import annotations

import pytest

from backend.knowledge.graph import Edge, KnowledgeGraph, Node
from backend.knowledge.ontology import BiologicalLevel, Confidence, RelationshipType


def _small() -> KnowledgeGraph:
    graph = KnowledgeGraph()
    graph.add_node(
        Node(
            key="gene:ENSG00000254647",
            level=BiologicalLevel.GENE,
            label="INS",
            source="GTEx v10 / Ensembl",
            identifiers={"ensembl": "ENSG00000254647", "symbol": "INS"},
        )
    )
    graph.add_node(
        Node(
            key="protein:P01308",
            level=BiologicalLevel.PROTEIN,
            label="Insulin",
            source="UniProtKB",
            identifiers={"uniprot": "P01308"},
        )
    )
    graph.add_edge(
        Edge(
            source="gene:ENSG00000254647",
            target="protein:P01308",
            relationship=RelationshipType.ENCODES,
            confidence=Confidence.CURATED,
            provenance="UniProtKB cross-reference to Ensembl",
        )
    )
    return graph


def test_a_node_is_retrievable_by_key() -> None:
    found = _small().node("protein:P01308")
    assert found.label == "Insulin"
    assert found.level is BiologicalLevel.PROTEIN


def test_an_edge_to_a_node_that_does_not_exist_is_refused() -> None:
    graph = _small()
    with pytest.raises(KeyError, match="no node"):
        graph.add_edge(
            Edge(
                source="protein:P01308",
                target="pathway:NOTHING",
                relationship=RelationshipType.PARTICIPATES_IN,
                confidence=Confidence.CURATED,
                provenance="invented",
            )
        )


def test_a_duplicate_node_key_is_refused() -> None:
    graph = _small()
    with pytest.raises(ValueError, match="already"):
        graph.add_node(
            Node(
                key="protein:P01308",
                level=BiologicalLevel.PROTEIN,
                label="Something else",
                source="elsewhere",
                identifiers={},
            )
        )


def test_every_edge_carries_a_source_and_a_confidence() -> None:
    # The acceptance criterion: a query returns the source and confidence of
    # each relationship. An edge without either cannot be built.
    for edge in _small().edges():
        assert edge.provenance
        assert isinstance(edge.confidence, Confidence)


def test_an_edge_without_provenance_is_refused() -> None:
    with pytest.raises(ValueError, match="provenance"):
        Edge(
            source="gene:ENSG00000254647",
            target="protein:P01308",
            relationship=RelationshipType.ENCODES,
            confidence=Confidence.CURATED,
            provenance="   ",
        )


def test_a_path_reports_each_edge_with_its_warrant() -> None:
    found = _small().path("gene:ENSG00000254647", "protein:P01308")
    assert found is not None
    assert [edge.relationship for edge in found] == [RelationshipType.ENCODES]
    assert found[0].confidence is Confidence.CURATED
    assert "UniProtKB" in found[0].provenance


def test_no_path_is_none_rather_than_an_exception() -> None:
    graph = _small()
    graph.add_node(
        Node(
            key="tissue:Pancreas",
            level=BiologicalLevel.TISSUE,
            label="Pancreas",
            source="GTEx v10",
            identifiers={},
        )
    )
    assert graph.path("tissue:Pancreas", "protein:P01308") is None


def test_resolution_finds_one_node_from_any_of_its_identifiers() -> None:
    # Entity resolution: the same protein is named P01308 by UniProt and
    # INS_HUMAN by its entry name, and a caller should not need to know
    # which key the graph happened to use.
    graph = _small()
    assert graph.resolve("P01308").key == "protein:P01308"
    assert graph.resolve("INS").key == "gene:ENSG00000254647"
    assert graph.resolve("ENSG00000254647").key == "gene:ENSG00000254647"


def test_resolution_refuses_an_identifier_two_nodes_share() -> None:
    graph = _small()
    graph.add_node(
        Node(
            key="receptor:P06213",
            level=BiologicalLevel.RECEPTOR,
            label="Insulin receptor",
            source="UniProtKB",
            identifiers={"symbol": "INS"},  # deliberately colliding
        )
    )
    with pytest.raises(ValueError, match="ambiguous"):
        graph.resolve("INS")


def test_a_path_from_a_node_to_itself_is_empty_not_absent() -> None:
    # Zero relationships separate a thing from itself. None would mean "not
    # connected", which is a different and wrong answer.
    assert _small().path("protein:P01308", "protein:P01308") == []


def test_resolution_refuses_an_identifier_nothing_carries() -> None:
    with pytest.raises(KeyError, match="known as"):
        _small().resolve("not-an-identifier")


def test_a_cycle_does_not_trap_the_traversal() -> None:
    # The graph permits cycles -- organ regulation is full of them -- so the
    # search must not revisit a node it has already queued.
    graph = _small()
    graph.add_edge(
        Edge(
            source="protein:P01308",
            target="gene:ENSG00000254647",
            relationship=RelationshipType.REGULATES,
            confidence=Confidence.ASSERTED,
            provenance="a deliberate cycle, to prove the search terminates",
        )
    )
    assert graph.path("gene:ENSG00000254647", "protein:P01308") is not None
    assert graph.reachable("gene:ENSG00000254647", level=BiologicalLevel.PROTEIN)


def test_edges_from_an_unknown_node_is_refused() -> None:
    with pytest.raises(KeyError, match="no node"):
        _small().edges_from("organ:nothing")


def test_the_level_distance_of_an_entity_outside_the_hierarchy_is_refused() -> None:
    # Evidence and processes hang off WP-12's nine levels rather than
    # sitting in them, so a distance would be a made-up number.
    from backend.knowledge.ontology import level_distance

    with pytest.raises(ValueError, match="hangs off it"):
        level_distance(BiologicalLevel.GENE, BiologicalLevel.EVIDENCE)
    assert level_distance(BiologicalLevel.GENE, BiologicalLevel.ORGAN) == 7
