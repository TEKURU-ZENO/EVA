"""The held-out benchmark, and the protocol that keeps it honest.

WP-13's acceptance has two halves: a model must **outperform relevant simple
baselines on held-out biological data**, and it must **preserve
tissue/context information**. Both are measured here.

The protocol, which matters more than the estimators:

* Entries are split into train, validation and test. Test is touched once,
  at the end, by a model that never saw it.
* Rank and graph weight are chosen on **validation only**. Choosing them on
  test is the standard way to report a result that will not replicate, and
  it is invisible in the final number.
* Everything is repeated over several seeds, and the spread is reported
  alongside the mean. One split of one matrix is an anecdote.
* The baselines are fitted on exactly the data the models are.

The result this produces is whatever it is. A model that fails to beat the
additive baseline is a finding about the model, and reporting it as one is
the only thing that makes reporting a success meaningful.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from scipy import stats

from backend.omics.baselines import (
    additive_model,
    gene_mean,
    global_mean,
    rmse,
    tissue_mean,
)
from backend.omics.factorization import fit_low_rank
from backend.omics.matrix import load_matrix, pathway_graph, tissue_families

__all__ = [
    "GRAPH_WEIGHTS",
    "RANKS",
    "BenchmarkResult",
    "compare",
    "context_preservation",
    "run_benchmark",
    "split",
]

Matrix = NDArray[np.float64]
Mask = NDArray[np.bool_]

#: Searched on validation, never on test.
RANKS: tuple[int, ...] = (2, 4, 8, 16)
GRAPH_WEIGHTS: tuple[float, ...] = (0.0, 0.1, 1.0, 10.0)


def split(
    shape: tuple[int, int], *, seed: int, test: float = 0.2, validation: float = 0.1
) -> tuple[Mask, Mask, Mask]:
    """Partition the entries into train, validation and test masks."""
    rng = np.random.default_rng(seed)
    draw = rng.random(shape)
    test_mask = draw < test
    validation_mask = (draw >= test) & (draw < test + validation)
    train_mask = draw >= test + validation
    return train_mask, validation_mask, test_mask


@dataclass(frozen=True)
class Comparison:
    """One method against another, paired across the shared seeds.

    Paired because both methods ran on the same splits: the seed-to-seed
    variation is large compared with the differences being measured, and an
    unpaired comparison would drown a real effect in it -- or, worse,
    dress an accidental one up as real.
    """

    better: str
    worse: str
    mean_gain: float
    per_seed: tuple[float, ...]
    p_value: float
    seeds_favouring: int

    @property
    def convincing(self) -> bool:
        """A gain in the same direction on every seed, and p < 0.05.

        Deliberately strict. With five seeds, a method that wins on three
        and loses on two has not been shown to be better, whatever the
        means look like side by side.
        """
        return (
            self.p_value < 0.05
            and self.seeds_favouring == len(self.per_seed)
            and self.mean_gain > 0
        )


def compare(result: BenchmarkResult, better: str, worse: str) -> Comparison:
    """Whether `better` really beats `worse`, paired across seeds."""
    first = np.asarray(result.test_rmse[better], dtype=float)
    second = np.asarray(result.test_rmse[worse], dtype=float)
    gain = second - first
    with warnings.catch_warnings():
        # Differences with no variance are degenerate, and both degenerate
        # cases already get the right answer: a constant non-zero gain
        # gives p = 0, no difference at all gives nan, which fails the
        # p < 0.05 test. scipy warns about the cancellation either way;
        # the warning is expected here, not a problem to surface.
        warnings.simplefilter("ignore", RuntimeWarning)
        statistic = stats.ttest_rel(second, first)
    return Comparison(
        better=better,
        worse=worse,
        mean_gain=float(gain.mean()),
        per_seed=tuple(float(one) for one in gain),
        p_value=float(statistic.pvalue),
        seeds_favouring=int((gain > 0).sum()),
    )


@dataclass(frozen=True)
class BenchmarkResult:
    """Held-out error per method, per seed, and the chosen settings."""

    seeds: tuple[int, ...]
    test_rmse: dict[str, list[float]]
    chosen_rank: list[int]
    chosen_graph_weight: list[float]
    context: dict[str, float]

    def summary(self) -> dict[str, tuple[float, float]]:
        """Mean and standard deviation of test RMSE, per method."""
        return {
            name: (float(np.mean(scores)), float(np.std(scores)))
            for name, scores in self.test_rmse.items()
        }

    def beats(self, method: str, baseline: str) -> bool:
        """Whether one method's mean error is below another's."""
        summary = self.summary()
        return summary[method][0] < summary[baseline][0]


def context_preservation(tissue_factors: Matrix) -> dict[str, float]:
    """Whether related tissues stay near each other in the latent space.

    For every tissue in a family with more than one member, is its nearest
    neighbour by cosine similarity from the same family? Reported against
    the rate expected by chance on the same families, so that a number
    above chance means something and a number at chance is not dressed up.
    """
    families = np.array(tissue_families())
    sizes = {name: int((families == name).sum()) for name in set(families)}
    in_family = np.array([sizes[name] > 1 for name in families])
    if not in_family.any():
        raise ValueError("no tissue family has more than one member")

    normalised = tissue_factors / (
        np.linalg.norm(tissue_factors, axis=1, keepdims=True) + 1e-12
    )
    similarity = normalised @ normalised.T
    np.fill_diagonal(similarity, -np.inf)
    nearest = np.argmax(similarity, axis=1)

    hits = sum(
        1
        for at in range(len(families))
        if in_family[at] and families[nearest[at]] == families[at]
    )
    total = int(in_family.sum())
    # Chance: for a tissue in a family of size s, the probability that a
    # uniformly drawn other tissue shares its family.
    others = len(families) - 1
    chance = float(
        np.mean([(sizes[name] - 1) / others for name in families[in_family]])
    )
    return {
        "tissues_in_a_family": float(total),
        "nearest_neighbour_same_family": float(hits / total),
        "expected_by_chance": chance,
    }


def run_benchmark(
    *, seeds: tuple[int, ...] = (0, 1, 2, 3, 4), sweeps: int = 30
) -> BenchmarkResult:
    """Fit every method on each split and score it on held-out entries."""
    matrix = load_matrix()
    values = matrix.log_expression
    graph = pathway_graph()

    scores: dict[str, list[float]] = {
        "global_mean": [],
        "gene_mean": [],
        "tissue_mean": [],
        "additive": [],
        "low_rank": [],
        "low_rank_graph": [],
    }
    chosen_rank: list[int] = []
    chosen_weight: list[float] = []
    last_factors: Matrix | None = None

    for seed in seeds:
        train, validate, test = split(values.shape, seed=seed)

        for name, estimator in (
            ("global_mean", global_mean),
            ("gene_mean", gene_mean),
            ("tissue_mean", tissue_mean),
            ("additive", additive_model),
        ):
            fitted = estimator(values, train | validate)
            scores[name].append(rmse(values, fitted, test))

        # -- rank chosen on validation ------------------------------------
        best_rank, best_error = RANKS[0], float("inf")
        for rank in RANKS:
            trial = fit_low_rank(
                values, train, rank=rank, ridge=1.0, sweeps=sweeps, seed=seed
            )
            error = rmse(values, trial.predictions, validate)
            if error < best_error:
                best_rank, best_error = rank, error
        chosen_rank.append(best_rank)

        # -- graph weight chosen on validation, at that rank ---------------
        best_weight, best_error = GRAPH_WEIGHTS[0], float("inf")
        for weight in GRAPH_WEIGHTS:
            trial = fit_low_rank(
                values,
                train,
                rank=best_rank,
                ridge=1.0,
                sweeps=sweeps,
                graph=graph,
                graph_weight=weight,
                seed=seed,
            )
            error = rmse(values, trial.predictions, validate)
            if error < best_error:
                best_weight, best_error = weight, error
        chosen_weight.append(best_weight)

        # -- refit on train and validation, score once on test -------------
        plain = fit_low_rank(
            values,
            train | validate,
            rank=best_rank,
            ridge=1.0,
            sweeps=sweeps,
            seed=seed,
        )
        scores["low_rank"].append(rmse(values, plain.predictions, test))

        fused = fit_low_rank(
            values,
            train | validate,
            rank=best_rank,
            ridge=1.0,
            sweeps=sweeps,
            graph=graph,
            graph_weight=best_weight,
            seed=seed,
        )
        scores["low_rank_graph"].append(rmse(values, fused.predictions, test))
        last_factors = fused.tissue_factors

    assert last_factors is not None
    return BenchmarkResult(
        seeds=seeds,
        test_rmse=scores,
        chosen_rank=chosen_rank,
        chosen_graph_weight=chosen_weight,
        context=context_preservation(last_factors),
    )
