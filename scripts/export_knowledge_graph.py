"""Export the knowledge graph, or check the committed export still matches.

`--write` rebuilds the graph from the committed sources and writes the
portable JSON, the Cypher and the snapshot record. `--verify` rebuilds and
compares, without writing, which is what the test suite does too.

Neither touches the network, and neither touches a database: the Cypher is
generated so that a Neo4j instance could ingest the graph, and no instance
is involved in producing it.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from backend.knowledge.build import build_graph, build_report
from backend.knowledge.export import (
    SNAPSHOT_ROOT,
    graph_digest,
    write_snapshot,
)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="rebuild and write")
    parser.add_argument("--verify", action="store_true", help="rebuild and compare")
    arguments = parser.parse_args()

    graph = build_graph()

    if arguments.verify:
        stored = json.loads(
            (SNAPSHOT_ROOT / "snapshot.json").read_text(encoding="utf-8")
        )
        found = graph_digest(graph)
        if stored["graph_sha256"] != found:
            print(f"DRIFT: committed {stored['graph_sha256'][:12]}, built {found[:12]}")
            return 1
        print(
            f"graph: matches {found[:12]} ({stored['nodes']} nodes, "
            f"{stored['edges']} edges)"
        )
        return 0

    if not arguments.write:
        parser.print_help()
        return 2

    snapshot = write_snapshot(graph)
    report = build_report()
    print(f"wrote {SNAPSHOT_ROOT}/ ({snapshot.nodes} nodes, {snapshot.edges} edges)")
    for name in ("graph.json", "graph.cypher", "snapshot.json"):
        print(f"  {name}: {(Path(SNAPSHOT_ROOT) / name).stat().st_size} bytes")
    print(f"  confidence: {report['confidence']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
