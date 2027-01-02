"""Run WP-13's multi-omics benchmark and commit its result.

The benchmark is deterministic: the matrix is a digest-checked committed
file, every split comes from a named seed, and no estimator touches a
random source the seed does not control. So the result can be committed
and re-derived, and `--verify` does exactly that -- re-running the whole
benchmark and refusing any disagreement with what is on disk.

That is the point of committing a number rather than a claim. A benchmark
whose result lives only in a README is a sentence; one that is recomputed
and compared is a test.
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import asdict
from pathlib import Path

from backend.data.provenance.manifest import digest_of, source
from backend.omics.benchmark import compare, run_benchmark
from backend.omics.encoders import ENCODERS
from backend.omics.matrix import load_matrix, pathway_graph

RESULT_PATH = Path("data/omics/benchmark.json")

#: The comparisons the acceptance criterion turns on.
COMPARISONS = (
    ("low_rank", "additive"),
    ("low_rank", "gene_mean"),
    ("low_rank_graph", "additive"),
    ("low_rank_graph", "low_rank"),
)

#: The inputs whose digests the result is pinned to.
INPUTS = ("gtex_pathway_gene_matrix", "reactome_pathway_genes")


def build_result() -> dict[str, object]:
    """Run the benchmark and assemble the committed record."""
    matrix = load_matrix()
    graph = pathway_graph()
    result = run_benchmark()
    summary = result.summary()
    comparisons = []
    for one, other in COMPARISONS:
        made = compare(result, one, other)
        # `convincing` is a property, so asdict leaves it out; the verdict
        # is the part of this record a reader acts on, so it is written.
        comparisons.append({**asdict(made), "convincing": made.convincing})
    return {
        "matrix": {
            "dataset": matrix.dataset,
            "genes": len(matrix.genes),
            "tissues": len(matrix.tissues),
            "unit": f"log2({matrix.unit} + 1)",
            "graph_edges": int(graph.sum() // 2),
        },
        "inputs": {key: source(key).sha256 for key in INPUTS},
        "seeds": list(result.seeds),
        "chosen_rank": result.chosen_rank,
        "chosen_graph_weight": result.chosen_graph_weight,
        "test_rmse": {
            name: {"mean": mean, "sd": deviation, "per_seed": result.test_rmse[name]}
            for name, (mean, deviation) in sorted(summary.items())
        },
        "comparisons": comparisons,
        "context_preservation": result.context,
        "encoders": {
            one.modality: ("built" if one.implemented else "absent") for one in ENCODERS
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="run and write")
    parser.add_argument("--verify", action="store_true", help="re-run and compare")
    arguments = parser.parse_args()
    if not (arguments.write or arguments.verify):
        parser.print_help()
        return 2

    # Through a JSON round trip before anything compares it: a tuple in
    # memory is a list on disk, and comparing the two forms directly
    # reports drift on every run forever. What is being checked is whether
    # the committed file equals the file this run would write.
    found = json.loads(json.dumps(build_result(), sort_keys=True))
    if arguments.write:
        RESULT_PATH.parent.mkdir(parents=True, exist_ok=True)
        RESULT_PATH.write_text(
            json.dumps(found, indent=1, sort_keys=True) + "\n", encoding="utf-8"
        )
        print(f"wrote {RESULT_PATH} (digest {digest_of(RESULT_PATH)[:12]})")
    else:
        stored = json.loads(RESULT_PATH.read_text(encoding="utf-8"))
        if stored != found:
            print("the benchmark no longer reproduces the committed result")
            for key in sorted(set(stored) | set(found)):
                if stored.get(key) != found.get(key):
                    print(f"  {key} differs")
            return 1
        print(f"matches {digest_of(RESULT_PATH)[:12]}")

    rmse = found["test_rmse"]
    assert isinstance(rmse, dict)
    print()
    print(f"{'method':<18}{'RMSE':>9}{'sd':>8}")
    for name, scores in sorted(rmse.items(), key=lambda kv: -kv[1]["mean"]):
        print(f"{name:<18}{scores['mean']:>9.4f}{scores['sd']:>8.4f}")
    print()
    for entry in found["comparisons"]:
        verdict = "convincing" if entry["convincing"] else "NOT convincing"
        print(
            f"{entry['better']} over {entry['worse']}: "
            f"{entry['mean_gain']:+.4f} RMSE, p={entry['p_value']:.4f}, "
            f"{entry['seeds_favouring']}/{len(entry['per_seed'])} seeds "
            f"-- {verdict}"
        )
    context = found["context_preservation"]
    assert isinstance(context, dict)
    print()
    print(
        f"tissue context: nearest neighbour shares a family for "
        f"{context['nearest_neighbour_same_family']:.1%} of the "
        f"{int(context['tissues_in_a_family'])} tissues in one, against "
        f"{context['expected_by_chance']:.1%} expected by chance"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
