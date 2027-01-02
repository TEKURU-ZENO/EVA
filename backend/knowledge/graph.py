"""The graph itself: nodes, evidence-aware edges, resolution and traversal.

Deliberately dependency-free. A graph of this size -- thousands of edges --
needs a breadth-first search and an adjacency map, not a graph library, and
WP-12 asks for "an exportable representation for interoperability", which
is easier to guarantee when nothing else owns the in-memory form.

**Every edge must carry provenance and a confidence.** That is enforced in
`Edge.__post_init__` rather than checked later, because WP-12's acceptance
criterion is that a query returns the source and confidence of each
relationship, and an edge that could exist without them would make the
criterion unmeetable one edge at a time.
"""

from __future__ import annotations

from collections import deque
from collections.abc import Iterator
from dataclasses import dataclass, field

from backend.knowledge.ontology import (
    BiologicalLevel,
    Confidence,
    RelationshipType,
)

__all__ = ["Edge", "KnowledgeGraph", "Node"]


@dataclass(frozen=True)
class Node:
    """One entity, at one level, with the identifiers it is known by."""

    key: str
    level: BiologicalLevel
    label: str
    source: str
    identifiers: dict[str, str] = field(default_factory=dict)


@dataclass(frozen=True)
class Edge:
    """One documented relationship, with where it came from and its warrant."""

    source: str
    target: str
    relationship: RelationshipType
    confidence: Confidence
    provenance: str

    def __post_init__(self) -> None:
        if not self.provenance.strip():
            raise ValueError(
                f"{self.source} -> {self.target}: an edge needs provenance. "
                "WP-12 asks that a query return the source of each "
                "relationship, so an edge without one cannot be built."
            )


class KnowledgeGraph:
    """Nodes, edges, and the traversal over them."""

    def __init__(self) -> None:
        self._nodes: dict[str, Node] = {}
        self._edges: list[Edge] = []
        self._out: dict[str, list[Edge]] = {}

    # -- building ---------------------------------------------------------

    def add_node(self, node: Node) -> None:
        """Add one node, refusing a key that is already taken."""
        if node.key in self._nodes:
            raise ValueError(
                f"{node.key} is already in the graph as "
                f"{self._nodes[node.key].label!r}; two entities sharing a key "
                "would silently merge"
            )
        self._nodes[node.key] = node
        self._out.setdefault(node.key, [])

    def add_edge(self, edge: Edge) -> None:
        """Add one edge, refusing an endpoint the graph does not hold."""
        for end in (edge.source, edge.target):
            if end not in self._nodes:
                raise KeyError(
                    f"no node {end!r}: an edge cannot reach outside the graph"
                )
        self._edges.append(edge)
        self._out[edge.source].append(edge)

    # -- reading ----------------------------------------------------------

    def node(self, key: str) -> Node:
        """One node, refused by name if absent."""
        if key not in self._nodes:
            raise KeyError(f"no node {key!r}")
        return self._nodes[key]

    def nodes(self) -> Iterator[Node]:
        """Every node."""
        return iter(self._nodes.values())

    def edges(self) -> Iterator[Edge]:
        """Every edge."""
        return iter(self._edges)

    def edges_from(self, key: str) -> tuple[Edge, ...]:
        """The edges leaving one node."""
        self.node(key)
        return tuple(self._out[key])

    def level_counts(self) -> dict[BiologicalLevel, int]:
        """How many nodes sit at each level."""
        counted: dict[BiologicalLevel, int] = {}
        for node in self._nodes.values():
            counted[node.level] = counted.get(node.level, 0) + 1
        return counted

    def __len__(self) -> int:
        return len(self._nodes)

    # -- entity resolution -------------------------------------------------

    def resolve(self, identifier: str) -> Node:
        """The node known by this identifier, under any of its names.

        A caller asking about insulin should not need to know whether the
        graph keyed it by symbol, accession or Ensembl gene. Matching is
        over every identifier a node carries and its label.

        Refuses an identifier two nodes share rather than picking one: a
        silent pick is how a graph ends up asserting that a receptor does
        what its ligand does.
        """
        found = [
            node
            for node in self._nodes.values()
            if identifier == node.label or identifier in node.identifiers.values()
        ]
        if not found:
            raise KeyError(f"nothing in the graph is known as {identifier!r}")
        if len(found) > 1:
            raise ValueError(
                f"{identifier!r} is ambiguous: it names "
                f"{sorted(node.key for node in found)}. Resolve it by key."
            )
        return found[0]

    # -- traversal ---------------------------------------------------------

    def path(self, start: str, end: str) -> list[Edge] | None:
        """The shortest documented path between two nodes, or None.

        Breadth-first, so the path returned is the one crossing the fewest
        relationships. Returns the edges rather than the nodes, because the
        edges are what carry the source and the confidence the caller came
        for.

        None, not an exception, when no path exists: "these two things are
        not connected by anything this graph documents" is an answer, and
        frequently the true one.
        """
        self.node(start)
        self.node(end)
        if start == end:
            return []
        seen = {start}
        queue: deque[tuple[str, list[Edge]]] = deque([(start, [])])
        while queue:
            at, sofar = queue.popleft()
            for edge in self._out.get(at, []):
                if edge.target in seen:
                    continue
                route = [*sofar, edge]
                if edge.target == end:
                    return route
                seen.add(edge.target)
                queue.append((edge.target, route))
        return None

    def reachable(self, start: str, *, level: BiologicalLevel) -> tuple[Node, ...]:
        """Every node at one level that can be reached from here."""
        self.node(start)
        seen = {start}
        queue: deque[str] = deque([start])
        out: list[Node] = []
        while queue:
            at = queue.popleft()
            for edge in self._out.get(at, []):
                if edge.target in seen:
                    continue
                seen.add(edge.target)
                queue.append(edge.target)
                if self._nodes[edge.target].level is level:
                    out.append(self._nodes[edge.target])
        return tuple(sorted(out, key=lambda node: node.key))
