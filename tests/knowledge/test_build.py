"""WP-12's acceptance, and what the built graph does and does not contain.

The criterion, verbatim: "a query can follow documented molecular
relationships across multiple biological levels and return the source and
confidence of each relationship."
"""

from __future__ import annotations

import json

import pytest

from backend.knowledge.build import build_graph, build_report, levels_crossed
from backend.knowledge.export import (
    graph_digest,
    take_snapshot,
    to_cypher,
    to_portable,
    write_snapshot,
)
from backend.knowledge.graph import Edge
from backend.knowledge.ontology import (
    POPULATED_LEVELS,
    UNPOPULATED_LEVELS,
    BiologicalLevel,
    Confidence,
    RelationshipType,
)
from backend.knowledge.sources.eva import CANONICAL_MODULE

# -- the acceptance criterion ------------------------------------------


def test_a_query_crosses_from_a_gene_to_something_eva_computes() -> None:
    # The whole point. Insulin the transcript, measured in pancreas by an
    # atlas, to a quantity EVA's pancreas module actually computes.
    graph = build_graph()
    path = graph.path("gene:INS", f"organ:{CANONICAL_MODULE['pancreas']}")
    assert path is not None
    crossed = levels_crossed(path)
    assert crossed[0] is BiologicalLevel.GENE
    assert crossed[-1] is BiologicalLevel.ORGAN
    assert BiologicalLevel.TISSUE in crossed
    assert len(set(crossed)) >= 3, "a path across multiple levels, not within one"


def test_a_gene_reaches_a_physiological_function() -> None:
    graph = build_graph()
    reached = graph.reachable("gene:INS", level=BiologicalLevel.FUNCTION)
    assert reached, "insulin should reach something EVA computes"
    assert all(node.level is BiologicalLevel.FUNCTION for node in reached)


def test_every_edge_on_a_path_reports_its_source_and_confidence() -> None:
    # "return the source and confidence of each relationship"
    graph = build_graph()
    path = graph.path("gene:INS", f"organ:{CANONICAL_MODULE['pancreas']}")
    assert path is not None
    for edge in path:
        assert edge.provenance.strip()
        assert isinstance(edge.confidence, Confidence)
    # And the warrants differ along the path, which is the reason for
    # recording them one edge at a time rather than once per query.
    assert len({edge.confidence for edge in path}) > 1


def test_a_gene_reaches_the_literature_through_its_protein() -> None:
    # The deepest provenance the graph offers: not "Reactome says so" but a
    # PubMed identifier for the pathway the protein takes part in.
    graph = build_graph()
    cited = graph.reachable("gene:INS", level=BiologicalLevel.EVIDENCE)
    assert cited
    assert all(node.identifiers["pubmed"].isdigit() for node in cited)


# -- what is in it -------------------------------------------------------


def test_eight_of_the_nine_hierarchy_levels_are_populated() -> None:
    present = set(build_graph().level_counts())
    hierarchy = {
        BiologicalLevel.GENE,
        BiologicalLevel.PROTEIN,
        BiologicalLevel.COMPLEX,
        BiologicalLevel.REACTION,
        BiologicalLevel.PATHWAY,
        BiologicalLevel.TISSUE,
        BiologicalLevel.ORGAN,
        BiologicalLevel.FUNCTION,
    }
    assert hierarchy <= present
    assert BiologicalLevel.CELL_TYPE not in present


def test_the_cell_type_gap_is_declared_with_its_reason() -> None:
    # The one level in WP-12's hierarchy with no source, and WP-11 predicted
    # it: resolving which cell expresses a transcript needs single-cell
    # data, which WP-11 declared absent.
    assert BiologicalLevel.CELL_TYPE in UNPOPULATED_LEVELS
    assert BiologicalLevel.CELL_TYPE not in POPULATED_LEVELS
    reason = UNPOPULATED_LEVELS[BiologicalLevel.CELL_TYPE]
    assert "single-cell" in reason
    assert "WP-11" in reason


def test_every_unpopulated_level_is_absent_from_the_graph() -> None:
    # A declared absence that turned out to be populated would mean the
    # declaration had gone stale, which is worse than either state.
    present = set(build_graph().level_counts())
    for level in UNPOPULATED_LEVELS:
        assert level not in present, f"{level.value} is declared absent but present"


def test_regulation_comes_from_eva_s_own_coupling() -> None:
    graph = build_graph()
    regulatory = [
        edge
        for edge in graph.edges()
        if edge.relationship is RelationshipType.REGULATES
    ]
    assert regulatory
    for edge in regulatory:
        assert edge.confidence is Confidence.DECLARED
        assert "publishes" in edge.provenance
        assert edge.source != edge.target


def test_only_the_tissue_to_organ_step_is_this_project_s_own_assertion() -> None:
    # Everything below that step comes from a database and everything above
    # it from EVA's declarations. The join between them is the one claim
    # this project makes itself, and it should be findable.
    graph = build_graph()
    asserted = [
        edge for edge in graph.edges() if edge.confidence is Confidence.ASSERTED
    ]
    assert asserted
    for edge in asserted:
        assert edge.source.startswith("tissue:")
        assert edge.target.startswith("organ:")
        assert "EVA curation" in edge.provenance


def test_an_expression_edge_is_never_written_for_a_zero_median() -> None:
    # A measurement of zero is not expression.
    graph = build_graph()
    for edge in graph.edges():
        if edge.relationship is RelationshipType.EXPRESSED_IN:
            value = float(edge.provenance.split(": ")[1].split(" ")[0])
            assert value > 0.0


def test_the_report_counts_the_silences_rather_than_hiding_them() -> None:
    found = build_report()
    assert int(found["expression_measurements_at_zero"]) > 0  # type: ignore[call-overload]
    assert int(found["nodes"]) > 0  # type: ignore[call-overload]
    assert set(found["confidence"]) <= {c.value for c in Confidence}  # type: ignore[operator]


def test_reactome_confidence_is_not_uniform() -> None:
    # If every Reactome edge came back curated, the inferred/curated
    # distinction would be decorative. It is not: Reactome marks a real
    # fraction of these events as electronically inferred.
    counts = build_report()["confidence"]
    assert isinstance(counts, dict)
    assert counts.get("curated", 0) > 0
    assert counts.get("inferred", 0) > 0


# -- export and snapshots -------------------------------------------------


def test_the_portable_export_carries_every_node_and_edge() -> None:
    graph = build_graph()
    portable = to_portable(graph)
    assert len(portable["nodes"]) == len(graph)
    assert len(portable["edges"]) == sum(1 for _ in graph.edges())
    assert json.dumps(portable)  # plain data, no custom types


def test_the_portable_export_keeps_source_and_confidence_on_every_edge() -> None:
    for edge in to_portable(build_graph())["edges"]:
        assert edge["provenance"]
        assert edge["confidence"]


def test_the_cypher_export_labels_nodes_by_level() -> None:
    cypher = to_cypher(build_graph())
    assert "CREATE (:Gene {" in cypher
    assert "CREATE (:PhysiologicalFunction {" in cypher
    assert "]->(b);" in cypher
    # Generated, never executed: the file says so itself.
    assert "no Neo4j instance was involved" in cypher


def test_the_graph_digest_is_stable_across_equal_builds() -> None:
    assert graph_digest(build_graph()) == graph_digest(build_graph())


def test_a_snapshot_records_the_digest_of_every_input() -> None:
    snapshot = take_snapshot(build_graph())
    assert snapshot.graph_sha256
    assert "gtex_median_expression" in snapshot.inputs
    assert "reactome_pathway_detail" in snapshot.inputs
    assert all(len(digest) == 64 for digest in snapshot.inputs.values())


def test_two_snapshots_of_one_graph_agree() -> None:
    graph = build_graph()
    assert take_snapshot(graph).agrees_with(take_snapshot(graph))


def test_a_snapshot_of_a_changed_graph_disagrees() -> None:
    import dataclasses

    graph = build_graph()
    one = take_snapshot(graph)
    other = dataclasses.replace(one, graph_sha256="0" * 64)
    assert not one.agrees_with(other)


def test_writing_a_snapshot_produces_all_three_files(tmp_path: object) -> None:
    from pathlib import Path

    assert isinstance(tmp_path, Path)
    snapshot = write_snapshot(build_graph(), root=tmp_path)
    assert (tmp_path / "graph.json").exists()
    assert (tmp_path / "graph.cypher").exists()
    assert (tmp_path / "snapshot.json").exists()
    stored = json.loads((tmp_path / "snapshot.json").read_text(encoding="utf-8"))
    assert stored["graph_sha256"] == snapshot.graph_sha256
    assert stored["nodes"] == len(build_graph())


# -- refusals -------------------------------------------------------------


def test_an_edge_reaching_outside_the_graph_is_still_refused() -> None:
    graph = build_graph()
    with pytest.raises(KeyError, match="no node"):
        graph.add_edge(
            Edge(
                source="gene:INS",
                target="cell_type:beta_cell",
                relationship=RelationshipType.PART_OF,
                confidence=Confidence.ASSERTED,
                provenance="the level this graph does not populate",
            )
        )


def test_the_committed_snapshot_matches_a_fresh_build() -> None:
    # What makes the snapshot a version rather than a dump. The export is
    # derived from the committed inputs and from this code, so a change to
    # either can move it; this is the check that notices. A mismatch means
    # rerun `python scripts/export_knowledge_graph.py --write` and commit
    # the result, having first understood why it moved.
    from pathlib import Path

    stored = json.loads(
        Path("data/knowledge/snapshot.json").read_text(encoding="utf-8")
    )
    graph = build_graph()
    assert stored["nodes"] == len(graph)
    assert stored["edges"] == sum(1 for _ in graph.edges())
    assert stored["graph_sha256"] == graph_digest(graph), (
        "the committed graph export no longer matches what this code builds"
    )


def test_the_committed_snapshot_pins_the_inputs_it_was_built_from() -> None:
    from pathlib import Path

    from backend.data.provenance.manifest import records

    stored = json.loads(
        Path("data/knowledge/snapshot.json").read_text(encoding="utf-8")
    )
    live = records()
    for key, digest in stored["inputs"].items():
        assert key in live, f"{key} was snapshotted and is no longer recorded"
        assert live[key].sha256 == digest, f"{key} has changed since the snapshot"


def test_the_levels_of_an_empty_path_are_empty() -> None:
    assert levels_crossed([]) == ()


def test_detail_for_a_pathway_outside_the_graph_is_skipped() -> None:
    # `pathway_detail.json` is keyed by every distinct pathway the fetch
    # saw. If a later build narrows the collection, the detail file may
    # mention pathways no protein now reaches; those are skipped rather
    # than added as orphans.
    import json
    from pathlib import Path

    detail = json.loads(
        Path("data/reference/reactome/pathway_detail.json").read_text(encoding="utf-8")
    )
    graph = build_graph()
    present = {node.key for node in graph.nodes()}
    for stable_id in detail:
        key = f"pathway:{stable_id}"
        if key in present:
            assert graph.node(key).level is BiologicalLevel.PATHWAY
    # Every pathway node in the graph does have detail behind it.
    for node in graph.nodes():
        if node.level is BiologicalLevel.PATHWAY:
            assert node.identifiers["reactome"] in detail
