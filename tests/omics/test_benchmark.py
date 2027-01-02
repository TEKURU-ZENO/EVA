"""The benchmark protocol, the data it runs on, and what it concluded."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from backend.omics.benchmark import (
    BenchmarkResult,
    Comparison,
    compare,
    context_preservation,
    run_benchmark,
    split,
)
from backend.omics.encoders import ENCODERS, built, missing
from backend.omics.matrix import load_matrix, pathway_graph, tissue_families

RESULT_PATH = Path("data/omics/benchmark.json")


# -- the data ---------------------------------------------------------


def test_the_matrix_is_complete_and_on_the_log_scale() -> None:
    matrix = load_matrix()
    assert matrix.shape == (230, 54)
    assert np.isfinite(matrix.log_expression).all()
    # log2(TPM + 1): non-negative, and nothing like the raw 29858 ceiling.
    assert matrix.log_expression.min() >= 0.0
    assert matrix.log_expression.max() < 20.0


def test_the_pathway_graph_is_symmetric_without_self_edges() -> None:
    graph = pathway_graph()
    genes = len(load_matrix().genes)
    assert graph.shape == (genes, genes)
    assert (graph == graph.T).all()
    assert np.diag(graph).sum() == 0.0
    assert graph.sum() > 0


def test_the_brain_regions_form_one_family() -> None:
    families = tissue_families()
    assert sum(1 for one in families if one == "Brain") == 13


# -- the protocol -----------------------------------------------------


def test_the_three_splits_are_disjoint_and_cover_everything() -> None:
    # If the splits overlapped, a model would be scored on entries it
    # trained on, and every number in this package would be inflated.
    train, validate, test = split((40, 20), seed=3)
    assert not (train & validate).any()
    assert not (train & test).any()
    assert not (validate & test).any()
    assert (train | validate | test).all()


def test_a_seed_fixes_the_split() -> None:
    assert (split((30, 10), seed=7)[2] == split((30, 10), seed=7)[2]).all()


def test_different_seeds_give_different_splits() -> None:
    assert not (split((30, 10), seed=1)[2] == split((30, 10), seed=2)[2]).all()


def test_the_test_fraction_is_about_what_was_asked_for() -> None:
    _, _, test = split((200, 200), seed=0, test=0.2, validation=0.1)
    assert 0.18 < test.mean() < 0.22


# -- what counts as convincing ----------------------------------------


def _comparison(per_seed: tuple[float, ...], p_value: float) -> Comparison:
    return Comparison(
        better="a",
        worse="b",
        mean_gain=float(np.mean(per_seed)),
        per_seed=per_seed,
        p_value=p_value,
        seeds_favouring=int(sum(1 for one in per_seed if one > 0)),
    )


def test_a_gain_on_every_seed_with_a_small_p_value_is_convincing() -> None:
    assert _comparison((0.2, 0.18, 0.21, 0.13, 0.22), 0.0004).convincing


def test_a_gain_on_most_seeds_is_not_convincing() -> None:
    # The finding this guards. A method that wins on three seeds and loses
    # on two has not been shown to be better, whatever the means look like
    # printed next to each other.
    assert not _comparison((0.0004, -0.004, -0.058, 0.049, 0.062), 0.67).convincing


def test_a_small_p_value_alone_is_not_convincing() -> None:
    assert not _comparison((0.3, -0.1, 0.2, 0.2, 0.2), 0.01).convincing


def test_a_clean_sweep_with_a_large_p_value_is_not_convincing() -> None:
    assert not _comparison((0.01, 0.02, 0.01, 0.03, 0.01), 0.4).convincing


def test_the_comparison_is_paired_across_the_same_seeds() -> None:
    result = BenchmarkResult(
        seeds=(0, 1, 2),
        test_rmse={"good": [1.0, 2.0, 3.0], "bad": [1.5, 2.5, 3.5]},
        chosen_rank=[2, 2, 2],
        chosen_graph_weight=[0.0, 0.0, 0.0],
        context={},
    )
    made = compare(result, "good", "bad")
    assert made.per_seed == pytest.approx((0.5, 0.5, 0.5))
    assert made.seeds_favouring == 3


# -- context preservation ---------------------------------------------


def test_context_preservation_reports_its_own_chance_rate() -> None:
    rng = np.random.default_rng(0)
    found = context_preservation(rng.normal(0.0, 1.0, (54, 4)))
    assert found["tissues_in_a_family"] == 33.0
    assert 0.0 <= found["nearest_neighbour_same_family"] <= 1.0
    assert 0.0 < found["expected_by_chance"] < 1.0


def test_identical_factors_within_a_family_are_perfectly_preserved() -> None:
    # The measure must actually detect grouping when it is there.
    families = np.array(tissue_families())
    names = sorted(set(families))
    factors = np.array(
        [np.eye(len(names))[names.index(one)] for one in families], dtype=float
    )
    found = context_preservation(factors)
    assert found["nearest_neighbour_same_family"] == pytest.approx(1.0)


def test_context_preservation_refuses_a_space_of_the_wrong_size() -> None:
    with pytest.raises((ValueError, IndexError)):
        context_preservation(np.zeros((3, 2)))


# -- the encoders ------------------------------------------------------


def test_exactly_one_of_the_six_modalities_is_built() -> None:
    # WP-13 names six encoders. This records how many have data behind
    # them, which is the number a reader of the registry needs.
    assert len(ENCODERS) == 6
    assert [one.modality for one in built()] == ["transcriptomic"]
    assert len(missing()) == 5


def test_every_absent_modality_says_what_is_missing() -> None:
    for one in missing():
        assert len(one.standing) > 80, one.modality
        assert one.purpose


def test_the_proteomic_absence_is_about_abundance_not_proteins() -> None:
    # The distinction worth keeping: twenty-nine proteins are held; what
    # is missing is how much of each a tissue contains.
    proteomic = next(one for one in ENCODERS if one.modality == "proteomic")
    assert "abundance" in proteomic.standing


# -- the committed result ----------------------------------------------


def test_the_committed_result_reproduces() -> None:
    # The substantive claim of this work package. Slow by the standards of
    # this file and worth it: it re-runs every fit and refuses any
    # disagreement with the number on disk.
    stored = json.loads(RESULT_PATH.read_text(encoding="utf-8"))
    result = run_benchmark(seeds=tuple(stored["seeds"]))
    for name, scores in stored["test_rmse"].items():
        assert result.test_rmse[name] == pytest.approx(scores["per_seed"])


def test_the_interaction_model_beats_the_additive_baseline() -> None:
    # WP-13's acceptance criterion, read off the committed result.
    stored = json.loads(RESULT_PATH.read_text(encoding="utf-8"))
    entry = next(
        one
        for one in stored["comparisons"]
        if one["better"] == "low_rank" and one["worse"] == "additive"
    )
    assert entry["convincing"]
    assert entry["seeds_favouring"] == len(entry["per_seed"])
    assert entry["p_value"] < 0.05


def test_the_graph_fusion_is_recorded_as_not_convincing() -> None:
    # The negative result, pinned so it cannot quietly become a claim.
    # If a later change makes the graph genuinely help, this test fails
    # and the finding gets rewritten deliberately rather than by drift.
    stored = json.loads(RESULT_PATH.read_text(encoding="utf-8"))
    entry = next(
        one
        for one in stored["comparisons"]
        if one["better"] == "low_rank_graph" and one["worse"] == "low_rank"
    )
    assert not entry["convincing"]
    assert entry["seeds_favouring"] < len(entry["per_seed"])


def test_the_result_is_pinned_to_the_data_it_ran_on() -> None:
    from backend.data.provenance.manifest import source

    stored = json.loads(RESULT_PATH.read_text(encoding="utf-8"))
    for key, digest in stored["inputs"].items():
        assert source(key).sha256 == digest


def test_an_identical_gain_on_every_seed_is_not_thrown_away() -> None:
    # Differences with no variance are a degenerate paired t-test. The
    # two degenerate cases get opposite answers and both are right: a
    # constant non-zero gain is infinitely strong evidence (p = 0), while
    # no difference at all is undefined (nan, which fails the p < 0.05
    # test and so is not convincing). Pinned because the two look alike
    # and a future change to this comparison could easily conflate them.
    result = BenchmarkResult(
        seeds=(0, 1, 2, 3, 4),
        test_rmse={
            "good": [1.0, 1.0, 1.0, 1.0, 1.0],
            "bad": [1.5, 1.5, 1.5, 1.5, 1.5],
        },
        chosen_rank=[2] * 5,
        chosen_graph_weight=[0.0] * 5,
        context={},
    )
    made = compare(result, "good", "bad")
    assert made.mean_gain == pytest.approx(0.5)
    assert made.seeds_favouring == 5
    assert np.isfinite(made.p_value)
    assert made.convincing


def test_two_methods_that_never_differ_are_not_convincing() -> None:
    # The mirror case: identical scores are zero variance too, and must
    # not be promoted to a convincing win by the same handling.
    result = BenchmarkResult(
        seeds=(0, 1, 2),
        test_rmse={"one": [1.0, 1.0, 1.0], "other": [1.0, 1.0, 1.0]},
        chosen_rank=[2] * 3,
        chosen_graph_weight=[0.0] * 3,
        context={},
    )
    made = compare(result, "one", "other")
    assert made.mean_gain == pytest.approx(0.0)
    assert not made.convincing


def test_a_matrix_with_holes_in_it_is_refused(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # The benchmark punches its own holes and assumes a complete matrix
    # underneath. A committed file with a genuine gap would silently make
    # the held-out scores measure fewer entries than they claim to.
    import backend.omics.matrix as matrix_module

    stored = json.loads(RESULT_PATH.read_text(encoding="utf-8"))
    assert stored["matrix"]["genes"] == 230

    class Stub:
        def read_text(self, **kwargs: object) -> str:
            return json.dumps(
                {
                    "genes": ["A", "B"],
                    "tissues": ["Liver", "Lung"],
                    "median_tpm": [[1.0, None], [2.0, 3.0]],
                    "dataset": "gtex_v10",
                    "unit": "TPM",
                }
            )

    monkeypatch.setattr(matrix_module, "verify", lambda key: "x")
    monkeypatch.setattr(
        matrix_module, "source", lambda key: type("S", (), {"file": Stub()})()
    )
    matrix_module.load_matrix.cache_clear()
    try:
        with pytest.raises(ValueError, match="1 entries are missing"):
            matrix_module.load_matrix()
    finally:
        matrix_module.load_matrix.cache_clear()


def test_the_summary_reports_a_mean_and_a_spread() -> None:
    result = BenchmarkResult(
        seeds=(0, 1),
        test_rmse={"one": [1.0, 3.0]},
        chosen_rank=[2, 2],
        chosen_graph_weight=[0.0, 0.0],
        context={},
    )
    assert result.summary()["one"] == pytest.approx((2.0, 1.0))
    assert result.beats("one", "one") is False
