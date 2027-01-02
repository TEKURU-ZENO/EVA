"""The estimators, on data whose answer is known in advance.

Synthetic first, deliberately. A model evaluated only on real data can look
right while being wrong, because nobody knows the true answer; a model given
a matrix built from a known low-rank signal either recovers it or does not.
"""

from __future__ import annotations

import numpy as np
import pytest

from backend.omics.baselines import (
    additive_model,
    gene_mean,
    global_mean,
    rmse,
    tissue_mean,
)
from backend.omics.factorization import fit_low_rank


def _known(seed: int = 0, genes: int = 60, tissues: int = 20, rank: int = 3):
    """A matrix with a known additive part and a known interaction."""
    rng = np.random.default_rng(seed)
    row = rng.normal(0.0, 1.0, genes)[:, None]
    column = rng.normal(0.0, 1.0, tissues)[None, :]
    left = rng.normal(0.0, 0.5, (genes, rank))
    right = rng.normal(0.0, 0.5, (rank, tissues))
    signal = 5.0 + row + column + left @ right
    observed = rng.random((genes, tissues)) > 0.2
    return signal, observed


def test_rmse_is_zero_for_a_perfect_prediction() -> None:
    truth = np.array([[1.0, 2.0], [3.0, 4.0]])
    mask = np.ones_like(truth, dtype=bool)
    assert rmse(truth, truth, mask) == pytest.approx(0.0)


def test_rmse_only_counts_the_masked_entries() -> None:
    truth = np.array([[1.0, 2.0], [3.0, 4.0]])
    guess = np.array([[1.0, 99.0], [3.0, 99.0]])
    mask = np.array([[True, False], [True, False]])
    assert rmse(truth, guess, mask) == pytest.approx(0.0)


def test_rmse_refuses_an_empty_mask() -> None:
    truth = np.zeros((2, 2))
    with pytest.raises(ValueError, match="no entries"):
        rmse(truth, truth, np.zeros((2, 2), dtype=bool))


def test_the_global_mean_is_the_mean_of_what_was_seen() -> None:
    values = np.array([[1.0, 100.0], [3.0, 100.0]])
    train = np.array([[True, False], [True, False]])
    assert global_mean(values, train)[0, 0] == pytest.approx(2.0)


def test_the_gene_mean_falls_back_when_a_gene_was_never_seen() -> None:
    # A row with no training entry has no mean of its own; it must fall
    # back to the global mean rather than produce a nan that silently
    # poisons the error.
    values = np.array([[1.0, 3.0], [50.0, 70.0]])
    train = np.array([[True, True], [False, False]])
    found = gene_mean(values, train)
    assert found[0, 0] == pytest.approx(2.0)
    assert found[1, 0] == pytest.approx(2.0)
    assert np.isfinite(found).all()


def test_the_tissue_mean_falls_back_the_same_way() -> None:
    values = np.array([[1.0, 50.0], [3.0, 70.0]])
    train = np.array([[True, False], [True, False]])
    found = tissue_mean(values, train)
    assert found[0, 0] == pytest.approx(2.0)
    assert np.isfinite(found).all()


def test_the_additive_model_recovers_a_purely_additive_matrix() -> None:
    # No interaction to find: the additive baseline should be essentially
    # exact, which is what makes it the baseline worth beating.
    rng = np.random.default_rng(1)
    row = rng.normal(0.0, 1.0, 40)[:, None]
    column = rng.normal(0.0, 1.0, 15)[None, :]
    truth = 2.0 + row + column
    observed = rng.random((40, 15)) > 0.2
    predicted = additive_model(truth, observed)
    assert rmse(truth, predicted, ~observed) < 1e-6


def test_the_additive_model_cannot_explain_an_interaction() -> None:
    # The other half of the same claim: if the additive baseline could fit
    # an interaction, beating it would prove nothing.
    truth, observed = _known()
    predicted = additive_model(truth, observed)
    assert rmse(truth, predicted, ~observed) > 0.1


def test_the_low_rank_model_recovers_a_known_interaction() -> None:
    # The substantive numerical claim. The matrix has a rank-3 interaction
    # on top of its additive part; a rank-3 fit should find it, and beat
    # the additive baseline by a wide margin.
    truth, observed = _known()
    additive = rmse(truth, additive_model(truth, observed), ~observed)
    fitted = fit_low_rank(truth, observed, rank=3, ridge=1e-3, sweeps=60)
    low_rank = rmse(truth, fitted.predictions, ~observed)
    assert low_rank < additive / 3.0, (additive, low_rank)


def test_the_fit_does_not_look_at_held_out_entries() -> None:
    # The one mistake that would invalidate every number downstream.
    # Corrupting the held-out entries beyond recognition must not change
    # the fit at all.
    #
    # Mutation-tested, with an instructive result: the fit guards this
    # twice over -- it zeroes held-out entries when it reads them, and it
    # indexes only observed ones when it fits. Removing either guard alone
    # leaves this test passing, because the other still holds. Removing
    # both makes it fail. So neither line is individually load-bearing,
    # and anyone tempted to delete one as redundant should know that the
    # redundancy is the only reason a single slip here is survivable.
    truth, observed = _known()
    honest = fit_low_rank(truth, observed, rank=3, ridge=1e-3, sweeps=20)
    poisoned = truth.copy()
    poisoned[~observed] = 1e6
    cheating = fit_low_rank(poisoned, observed, rank=3, ridge=1e-3, sweeps=20)
    assert np.allclose(honest.predictions, cheating.predictions)


def test_the_objective_decreases_monotonically() -> None:
    # Alternating least squares on this objective is a descent method; a
    # rising loss means the update is wrong.
    truth, observed = _known()
    fitted = fit_low_rank(truth, observed, rank=4, ridge=1e-2, sweeps=25)
    losses = np.array(fitted.losses)
    assert len(losses) > 5
    assert np.all(np.diff(losses) <= 1e-8), losses


def _ring(genes: int) -> np.ndarray:
    """A ring graph: every gene adjacent to its two neighbours."""
    adjacency = np.zeros((genes, genes))
    for at in range(genes):
        adjacency[at, (at + 1) % genes] = 1.0
        adjacency[(at + 1) % genes, at] = 1.0
    return adjacency


def test_a_graph_weight_of_zero_is_the_same_as_no_graph() -> None:
    # The fused model must reduce exactly to the plain one, or the
    # comparison between them measures an implementation difference rather
    # than the value of the graph.
    truth, observed = _known()
    plain = fit_low_rank(truth, observed, rank=3, ridge=1.0, sweeps=15)
    zero = fit_low_rank(
        truth,
        observed,
        rank=3,
        ridge=1.0,
        sweeps=15,
        graph=_ring(truth.shape[0]),
        graph_weight=0.0,
    )
    assert np.allclose(plain.predictions, zero.predictions)


def test_the_objective_still_decreases_with_a_graph() -> None:
    # The graph term makes the gene updates interdependent, so the loss is
    # the only check that the coupled update is still an exact block
    # minimisation and not merely a plausible-looking one.
    truth, observed = _known()
    fitted = fit_low_rank(
        truth,
        observed,
        rank=4,
        ridge=1.0,
        sweeps=20,
        graph=_ring(truth.shape[0]),
        graph_weight=1.0,
    )
    losses = np.array(fitted.losses)
    assert np.all(np.diff(losses) <= 1e-8), losses


def test_the_converged_fit_solves_the_objective_it_claims_to() -> None:
    # The gene update keeps a running sum of each gene's neighbours'
    # factors, updated by the change rather than recomputed, because
    # recomputing it per gene is the difference between seconds and hours.
    # If that running sum drifted, every fit with a graph would quietly be
    # solving a different problem. So check the answer, not the bookkeeping:
    # at convergence the factors must satisfy the exact normal equations of
    # the stated objective, with the neighbour sums recomputed from scratch.
    truth, observed = _known(genes=30, tissues=12)
    graph = _ring(30)
    weight, ridge, rank = 1.0, 1.0, 3
    fitted = fit_low_rank(
        truth,
        observed,
        rank=rank,
        ridge=ridge,
        sweeps=200,
        graph=graph,
        graph_weight=weight,
    )
    target = truth - fitted.mu - fitted.gene_effect - fitted.tissue_effect
    neighbours = graph @ fitted.gene_factors
    degree = graph.sum(axis=1)
    worst = 0.0
    for g in range(30):
        seen = observed[g]
        basis = fitted.tissue_factors[seen]
        left = basis.T @ basis + (ridge + weight * degree[g]) * np.eye(rank)
        right = basis.T @ target[g, seen] + weight * neighbours[g]
        worst = max(
            worst,
            float(np.abs(left @ fitted.gene_factors[g] - right).max()),
        )
    assert worst < 1e-6, worst


def test_a_strong_graph_weight_pulls_neighbours_together() -> None:
    # What the term is for. As the weight rises, genes joined by an edge
    # must end up with more similar latent vectors than they do without it.
    truth, observed = _known(genes=40, tissues=15)
    graph = _ring(40)
    edges = [(at, (at + 1) % 40) for at in range(40)]

    def spread(weight: float) -> float:
        fitted = fit_low_rank(
            truth,
            observed,
            rank=3,
            ridge=1.0,
            sweeps=20,
            graph=graph,
            graph_weight=weight,
        )
        factors = fitted.gene_factors
        return float(
            np.mean([np.linalg.norm(factors[a] - factors[b]) for a, b in edges])
        )

    assert spread(50.0) < spread(0.0)


def test_a_graph_of_the_wrong_size_is_refused() -> None:
    truth, observed = _known(genes=20, tissues=10)
    with pytest.raises(ValueError, match="there are 20 genes"):
        fit_low_rank(truth, observed, rank=2, graph=_ring(19), graph_weight=1.0)


def test_a_rank_below_one_is_refused() -> None:
    truth, observed = _known(genes=10, tissues=6)
    with pytest.raises(ValueError, match="at least 1"):
        fit_low_rank(truth, observed, rank=0)


def test_a_gene_never_observed_gets_no_factors_rather_than_a_crash() -> None:
    # A row with no training entry has nothing to fit. It must fall out as
    # zero rather than hand a singular system to the solver.
    truth, observed = _known(genes=20, tissues=10)
    observed[3] = False
    fitted = fit_low_rank(truth, observed, rank=2, ridge=1.0, sweeps=5)
    assert np.allclose(fitted.gene_factors[3], 0.0)
    assert np.isfinite(fitted.predictions).all()


def test_a_tissue_never_observed_gets_no_factors_either() -> None:
    truth, observed = _known(genes=20, tissues=10)
    observed[:, 4] = False
    fitted = fit_low_rank(truth, observed, rank=2, ridge=1.0, sweeps=5)
    assert np.allclose(fitted.tissue_factors[4], 0.0)
    assert np.isfinite(fitted.predictions).all()
