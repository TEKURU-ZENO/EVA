"""Exportable representations, and versioned snapshots.

WP-12 names Neo4j as one practical implementation "while keeping an
exportable representation for interoperability". Both are here, and the
exportable one is primary:

* `to_portable` -- nodes and edges as plain JSON-serialisable data, sorted,
  with every identifier, source and confidence intact. Nothing needs to be
  installed to read it.
* `to_cypher` -- the same graph as Neo4j `CREATE` statements, so an
  instance can ingest it.

**No Neo4j instance is involved.** Nothing here connects to a database, and
the Cypher is generated and digested rather than executed, so a reader
should not take a successful export as evidence that the graph was loaded
anywhere. Reactome itself runs on Neo4j, which is a decent argument that
the shape suits the data; it is not an argument that this project has
tested it.

A snapshot records the graph's own digest together with the digest of every
source file it was built from. That is what makes it a version rather than
a dump: two snapshots agree only if the graph and all its inputs agree.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import asdict, dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from backend.data.provenance.manifest import records
from backend.knowledge.graph import KnowledgeGraph

__all__ = [
    "SNAPSHOT_ROOT",
    "Snapshot",
    "graph_digest",
    "to_cypher",
    "to_portable",
    "write_snapshot",
]

SNAPSHOT_ROOT = Path("data/knowledge")

#: The source keys a snapshot is built from.
_INPUTS = (
    "uniprot_proteins",
    "gtex_median_expression",
    "reactome_protein_pathways",
    "reactome_protein_reactions",
    "reactome_protein_complexes",
    "reactome_pathway_detail",
)


def to_portable(graph: KnowledgeGraph) -> dict[str, Any]:
    """The graph as plain data, sorted so two equal graphs export equal."""
    return {
        "nodes": sorted(
            (
                {
                    "key": node.key,
                    "level": node.level.value,
                    "label": node.label,
                    "source": node.source,
                    "identifiers": dict(sorted(node.identifiers.items())),
                }
                for node in graph.nodes()
            ),
            key=lambda one: str(one["key"]),
        ),
        "edges": sorted(
            (
                {
                    "source": edge.source,
                    "target": edge.target,
                    "relationship": edge.relationship.value,
                    "confidence": edge.confidence.value,
                    "provenance": edge.provenance,
                }
                for edge in graph.edges()
            ),
            key=lambda one: (
                str(one["source"]),
                str(one["target"]),
                str(one["relationship"]),
                str(one["provenance"]),
            ),
        ),
    }


def _escape(value: str) -> str:
    return value.replace("\\", "\\\\").replace("'", "\\'")


def to_cypher(graph: KnowledgeGraph) -> str:
    """The graph as Neo4j CREATE statements.

    Generated, never executed. A node's level becomes its label, which is
    what makes a Cypher query over levels read naturally.
    """
    lines: list[str] = [
        "// EVA biological knowledge graph (WP-12).",
        "// Generated, not executed: no Neo4j instance was involved.",
        "// Every relationship carries `provenance` and `confidence`.",
    ]
    for node in sorted(graph.nodes(), key=lambda one: one.key):
        label = "".join(part.title() for part in node.level.value.split("_"))
        props = ", ".join(
            f"{name}: '{_escape(value)}'"
            for name, value in sorted(node.identifiers.items())
        )
        lines.append(
            f"CREATE (:{label} {{key: '{_escape(node.key)}', "
            f"label: '{_escape(node.label)}', "
            f"source: '{_escape(node.source)}'"
            + (f", {props}" if props else "")
            + "});"
        )
    for edge in sorted(
        graph.edges(), key=lambda one: (one.source, one.target, one.provenance)
    ):
        lines.append(
            f"MATCH (a {{key: '{_escape(edge.source)}'}}), "
            f"(b {{key: '{_escape(edge.target)}'}}) "
            f"CREATE (a)-[:{edge.relationship.value.upper()} "
            f"{{confidence: '{edge.confidence.value}', "
            f"provenance: '{_escape(edge.provenance)}'}}]->(b);"
        )
    return "\n".join(lines) + "\n"


def graph_digest(graph: KnowledgeGraph) -> str:
    """A digest of the graph's content, stable across equal builds."""
    payload = json.dumps(to_portable(graph), sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


@dataclass(frozen=True)
class Snapshot:
    """One version of the graph, and everything it was built from."""

    taken_at: str
    nodes: int
    edges: int
    graph_sha256: str
    inputs: dict[str, str]

    def agrees_with(self, other: Snapshot) -> bool:
        """Whether two snapshots are the same graph from the same inputs."""
        return self.graph_sha256 == other.graph_sha256 and self.inputs == other.inputs


def take_snapshot(graph: KnowledgeGraph) -> Snapshot:
    """Describe the graph as it stands, with its inputs' digests."""
    every = records()
    return Snapshot(
        taken_at=datetime.now(UTC).isoformat(timespec="seconds"),
        nodes=len(graph),
        edges=sum(1 for _ in graph.edges()),
        graph_sha256=graph_digest(graph),
        inputs={key: every[key].sha256 for key in _INPUTS if key in every},
    )


def write_snapshot(graph: KnowledgeGraph, *, root: Path | None = None) -> Snapshot:
    """Write the portable graph, the Cypher, and the snapshot record."""
    where = root or SNAPSHOT_ROOT
    where.mkdir(parents=True, exist_ok=True)
    (where / "graph.json").write_text(
        json.dumps(to_portable(graph), indent=1, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    (where / "graph.cypher").write_text(to_cypher(graph), encoding="utf-8")
    snapshot = take_snapshot(graph)
    (where / "snapshot.json").write_text(
        json.dumps(asdict(snapshot), indent=1, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return snapshot
