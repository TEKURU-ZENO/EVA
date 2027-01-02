"""Low-rank interaction, fitted by alternating least squares.

The model is

    y[g, t] ~ mu + a[g] + b[t] + <u[g], v[t]>

so that everything the additive baseline can explain is explained the same
way, and the only thing the latent factors can earn their keep on is the
**interaction** -- which gene is specifically expressed in which tissue.

Optionally the gene factors are tied together by a graph: genes that share
a Reactome pathway are pulled toward similar latent vectors. That is the
cross-modal fusion, and the term is

    graph_weight * sum over edges (g, h) of || u[g] - u[h] ||^2

Every block update below is the exact minimiser of the objective in that
block, holding the others fixed, which is what makes the loss monotone --
asserted by the tests, since a rising loss is the signature of a wrong
update and is otherwise easy to miss.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from numpy.typing import NDArray

from backend.omics.baselines import additive_effects

__all__ = ["LowRankFit", "fit_low_rank"]

Matrix = NDArray[np.float64]
Mask = NDArray[np.bool_]


@dataclass
class LowRankFit:
    """A fitted model, its predictions, and the loss at every sweep."""

    mu: float
    gene_effect: Matrix
    tissue_effect: Matrix
    gene_factors: Matrix
    tissue_factors: Matrix
    losses: list[float] = field(default_factory=list)

    @property
    def predictions(self) -> Matrix:
        """The full predicted matrix, held-out entries included."""
        interaction = self.gene_factors @ self.tissue_factors.T
        return np.asarray(
            self.mu + self.gene_effect + self.tissue_effect + interaction,
            dtype=float,
        )


def fit_low_rank(
    values: Matrix,
    train: Mask,
    *,
    rank: int = 8,
    ridge: float = 1.0,
    sweeps: int = 40,
    graph: Matrix | None = None,
    graph_weight: float = 0.0,
    seed: int = 0,
) -> LowRankFit:
    """Fit the model on the observed entries and nothing else.

    `values` outside `train` is never read: the held-out entries are not
    touched, which the tests check by poisoning them and requiring the fit
    to be identical.
    """
    if rank < 1:
        raise ValueError(f"rank must be at least 1, got {rank}")
    if graph is not None and graph.shape != (values.shape[0], values.shape[0]):
        raise ValueError(
            f"the graph is {graph.shape} and there are {values.shape[0]} genes"
        )

    genes, tissues = values.shape
    mu, gene_effect, tissue_effect = additive_effects(values, train)
    rng = np.random.default_rng(seed)
    gene_factors = rng.normal(0.0, 0.01, (genes, rank))
    tissue_factors = rng.normal(0.0, 0.01, (tissues, rank))

    # Read the observed entries once, as zeros elsewhere, so no later step
    # can reach a held-out value even by accident.
    seen = np.where(train, values, 0.0)
    degree = np.asarray(graph.sum(axis=1), dtype=float) if graph is not None else None
    identity = np.eye(rank)
    losses: list[float] = []

    for _ in range(sweeps):
        # -- additive effects, exactly --------------------------------
        interaction = gene_factors @ tissue_factors.T
        residual = np.where(train, seen - mu - tissue_effect - interaction, 0.0)
        counts = train.sum(axis=1, keepdims=True)
        gene_effect = np.divide(
            residual.sum(axis=1, keepdims=True),
            counts,
            out=np.zeros_like(gene_effect),
            where=counts > 0,
        )
        residual = np.where(train, seen - mu - gene_effect - interaction, 0.0)
        counts = train.sum(axis=0, keepdims=True)
        tissue_effect = np.divide(
            residual.sum(axis=0, keepdims=True),
            counts,
            out=np.zeros_like(tissue_effect),
            where=counts > 0,
        )

        target = seen - mu - gene_effect - tissue_effect

        # -- gene factors, one exact block each -------------------------
        neighbour_sum = graph @ gene_factors if graph is not None else None
        for g in range(genes):
            observed = train[g]
            if not observed.any() and graph is None:
                gene_factors[g] = 0.0
                continue
            basis = tissue_factors[observed]
            left = basis.T @ basis + ridge * identity
            right = basis.T @ target[g, observed]
            if graph is not None and degree is not None:
                left = left + graph_weight * float(degree[g]) * identity
                assert neighbour_sum is not None
                right = right + graph_weight * neighbour_sum[g]
            updated = np.linalg.solve(left, right)
            if graph is not None and neighbour_sum is not None:
                # Keep the neighbour sums current within the sweep, so each
                # update really is exact given the others. Updating by the
                # change costs O(genes * rank); recomputing the whole
                # product costs O(genes^2 * rank) per gene, which on this
                # matrix is the difference between seconds and hours.
                neighbour_sum += np.outer(graph[:, g], updated - gene_factors[g])
            gene_factors[g] = updated

        # -- tissue factors, one exact block each -----------------------
        for t in range(tissues):
            observed = train[:, t]
            if not observed.any():
                tissue_factors[t] = 0.0
                continue
            basis = gene_factors[observed]
            left = basis.T @ basis + ridge * identity
            right = basis.T @ target[observed, t]
            tissue_factors[t] = np.linalg.solve(left, right)

        losses.append(
            _loss(
                seen,
                train,
                mu,
                gene_effect,
                tissue_effect,
                gene_factors,
                tissue_factors,
                ridge,
                graph,
                graph_weight,
            )
        )

    return LowRankFit(
        mu=mu,
        gene_effect=gene_effect,
        tissue_effect=tissue_effect,
        gene_factors=gene_factors,
        tissue_factors=tissue_factors,
        losses=losses,
    )


def _loss(
    seen: Matrix,
    train: Mask,
    mu: float,
    gene_effect: Matrix,
    tissue_effect: Matrix,
    gene_factors: Matrix,
    tissue_factors: Matrix,
    ridge: float,
    graph: Matrix | None,
    graph_weight: float,
) -> float:
    """The objective being minimised, regularisers included."""
    prediction = mu + gene_effect + tissue_effect + gene_factors @ tissue_factors.T
    error = float(np.sum(((seen - prediction) * train) ** 2))
    penalty = ridge * (
        float(np.sum(gene_factors**2)) + float(np.sum(tissue_factors**2))
    )
    if graph is not None and graph_weight:
        degree = np.asarray(graph.sum(axis=1), dtype=float)
        laplacian = np.diag(degree) - graph
        penalty += graph_weight * float(
            np.trace(gene_factors.T @ laplacian @ gene_factors)
        )
    return error + penalty
