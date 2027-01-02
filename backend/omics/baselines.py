"""The simple baselines WP-13's acceptance requires a model to beat.

These are not strawmen. The additive model -- a gene effect plus a tissue
effect -- explains most of what an expression matrix looks like: some genes
are highly expressed everywhere, some tissues are transcriptionally busy.
Beating it means finding real **gene-by-tissue interaction**, which is
another name for tissue specificity, and which is the only thing in this
matrix that a model could claim to have learned.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

__all__ = [
    "additive_model",
    "gene_mean",
    "global_mean",
    "rmse",
    "tissue_mean",
]

Matrix = NDArray[np.float64]
Mask = NDArray[np.bool_]


def rmse(truth: Matrix, prediction: Matrix, mask: Mask) -> float:
    """Root mean squared error over the masked entries only."""
    if not mask.any():
        raise ValueError("no entries to score: the mask selects nothing")
    difference = (truth - prediction)[mask]
    return float(np.sqrt(np.mean(difference**2)))


def global_mean(values: Matrix, train: Mask) -> Matrix:
    """Predict the mean of everything that was seen."""
    return np.full_like(values, float(values[train].mean()))


def _axis_mean(values: Matrix, train: Mask, *, axis: int) -> Matrix:
    """Row or column means over observed entries, falling back globally.

    A gene never seen in training has no mean of its own. The fallback is
    the global mean rather than a nan, which would otherwise propagate into
    the error and make a baseline look better than it is by scoring fewer
    entries.
    """
    overall = float(values[train].mean())
    counts = train.sum(axis=axis, keepdims=True)
    totals = np.where(train, values, 0.0).sum(axis=axis, keepdims=True)
    means = np.divide(
        totals,
        counts,
        out=np.full_like(totals, overall, dtype=float),
        where=counts > 0,
    )
    return np.broadcast_to(means, values.shape).astype(float).copy()


def gene_mean(values: Matrix, train: Mask) -> Matrix:
    """Predict each gene's own observed mean."""
    return _axis_mean(values, train, axis=1)


def tissue_mean(values: Matrix, train: Mask) -> Matrix:
    """Predict each tissue's own observed mean."""
    return _axis_mean(values, train, axis=0)


def additive_effects(
    values: Matrix, train: Mask, *, sweeps: int = 500, tolerance: float = 1e-13
) -> tuple[float, Matrix, Matrix]:
    """Fit mu + gene effect + tissue effect on the observed entries.

    Alternating exact means. With entries missing, the row and column
    effects are coupled and have no closed form, so they are alternated
    until they stop moving.
    """
    overall = float(values[train].mean())
    gene = np.zeros((values.shape[0], 1))
    tissue = np.zeros((1, values.shape[1]))
    gene_counts = train.sum(axis=1, keepdims=True)
    tissue_counts = train.sum(axis=0, keepdims=True)
    for _ in range(sweeps):
        before = (gene.copy(), tissue.copy())
        residual = np.where(train, values - overall - tissue, 0.0)
        gene = np.divide(
            residual.sum(axis=1, keepdims=True),
            gene_counts,
            out=np.zeros_like(gene),
            where=gene_counts > 0,
        )
        residual = np.where(train, values - overall - gene, 0.0)
        tissue = np.divide(
            residual.sum(axis=0, keepdims=True),
            tissue_counts,
            out=np.zeros_like(tissue),
            where=tissue_counts > 0,
        )
        moved = max(
            float(np.abs(gene - before[0]).max()),
            float(np.abs(tissue - before[1]).max()),
        )
        if moved < tolerance:
            break
    return overall, gene, tissue


def additive_model(values: Matrix, train: Mask) -> Matrix:
    """Predict mu + gene effect + tissue effect. The baseline to beat."""
    overall, gene, tissue = additive_effects(values, train)
    return np.asarray(overall + gene + tissue, dtype=float)
